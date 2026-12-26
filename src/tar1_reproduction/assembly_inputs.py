"""Prepare assembly endpoints and replay the chromosome grouping in Notebook 1."""

import argparse
import csv
import gzip
import hashlib
import os
import re
import tempfile
from collections import defaultdict
from contextlib import ExitStack
from pathlib import Path

from Bio import SeqIO

from .extraction import write_fasta


END_BP = 500_000
LEGACY_ASSEMBLIES = {"chm13v2.0", "hg002_maternal", "hg002_paternal", "H9_hap1", "H9_hap2"}
CHROMOSOME = re.compile(r"chr(?:2[0-2]|1[0-9]|[1-9]|X|Y)")
ENDPOINT = re.compile(r"(chr(?:2[0-2]|1[0-9]|[1-9]|X|Y))__end(\d+)")
MAPPING_FIELDS = (
    "source_dataset", "dataset", "original_end_id", "output_id",
    "source_side", "chromosome", "sequence_sha256",
)


def _dataset_name(name):
    if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", name):
        raise ValueError(f"Invalid dataset name: {name!r}")
    return name


def _sha(sequence):
    return hashlib.sha256(str(sequence).encode("ascii")).hexdigest()


def _endpoint_order(row):
    match = ENDPOINT.fullmatch(row["output_id"])
    if not match:
        raise ValueError(f"Invalid grouped endpoint ID: {row['output_id']}")
    chromosome, number = match.groups()
    suffix = chromosome[3:]
    chromosome_order = {"X": 23, "Y": 24}.get(suffix)
    return (int(suffix) if chromosome_order is None else chromosome_order, int(number))


def _report_chromosomes(report):
    aliases = {}
    with report.open(encoding="utf-8") as handle:
        for number, line in enumerate(handle, 1):
            if line.startswith("#") or not line.strip():
                continue
            values = line.rstrip("\r\n").split("\t")
            if len(values) < 7:
                raise ValueError(f"Invalid assembly report row {number} in {report}")
            chromosome = values[2]
            if not chromosome.startswith("chr"):
                chromosome = "chr" + chromosome
            if values[1] == "assembled-molecule" and CHROMOSOME.fullmatch(chromosome):
                for alias in (values[0], values[4], values[6]):
                    if alias.lower() != "na":
                        aliases[alias] = chromosome
    return aliases


def extract_ends(source, dataset, output_dir, *, end_bp=END_BP, assembly_report=None):
    """Write both ends of each eligible record in original reference orientation.

    Legacy CHM13, HG002 and H9 inputs use normalized chrN record IDs or
    assembled-molecule labels from an explicit NCBI assembly report.
    Other inputs preserve assembly accession and contig IDs, including anonymous
    endpoints of the combined HG008 normal assembly.
    """
    _dataset_name(dataset)
    if end_bp < 1:
        raise ValueError("end_bp must be positive")
    legacy = dataset in LEGACY_ASSEMBLIES
    if assembly_report is not None and not legacy:
        raise ValueError("Assembly reports are only used to normalize legacy CHM13, HG002 and H9 FASTA IDs")
    aliases = _report_chromosomes(assembly_report) if assembly_report is not None else {}
    fasta_path = output_dir / f"{dataset}_500kb.fa"
    table_path = output_dir / f"{dataset}_end_manifest.tsv"
    for path in (fasta_path, table_path):
        if path.exists():
            raise FileExistsError(path)
    output_dir.mkdir(parents=True, exist_ok=True)
    columns = [
        "dataset", "source_id", "output_id", "source_side", "source_length_bp",
        "start0", "end0", "length_bp", "sequence_sha256",
    ]
    opener = gzip.open if source.suffix.lower() == ".gz" else open
    seen = set()
    total = 0
    with tempfile.TemporaryDirectory(prefix="assembly-ends-", dir=output_dir) as temp:
        fasta_stage, table_stage = Path(temp) / "ends.fa", Path(temp) / "ends.tsv"
        with opener(source, "rt", encoding="ascii") as input_handle, fasta_stage.open(
            "w", encoding="ascii"
        ) as output_handle, table_stage.open("w", encoding="utf-8", newline="") as table:
            records = SeqIO.parse(input_handle, "fasta")
            writer = csv.DictWriter(table, delimiter="\t", fieldnames=columns)
            writer.writeheader()
            for record in records:
                identifier = aliases.get(record.id, record.id)
                if legacy and not CHROMOSOME.fullmatch(identifier):
                    continue
                if identifier in seen:
                    raise ValueError(f"Duplicate input FASTA ID: {identifier}")
                seen.add(identifier)
                length = len(record.seq)
                if length < 2 * end_bp:
                    if legacy:
                        raise ValueError(f"Legacy chromosome {identifier} is shorter than {2 * end_bp} bp")
                    continue
                regions = (("left", "p", 0, end_bp), ("right", "q", length - end_bp, length))
                for side, arm, start, end in regions:
                    output_id = f"{identifier}{arm}" if legacy else f"{identifier}__{side}500kb"
                    sequence = record.seq[start:end].upper()
                    write_fasta(output_handle, output_id, sequence)
                    writer.writerow(dict(zip(
                        columns, (dataset, record.id, output_id, side, length,
                                  start, end, end_bp, _sha(sequence)),
                    )))
                    total += 1
        if total == 0:
            raise ValueError(f"No qualifying assembly endpoints in {source}")
        os.link(fasta_stage, fasta_path)
        os.link(table_stage, table_path)
    return fasta_path, table_path, total


def group_ends(ends_dir, mapping, output_dir):
    """Rebuild grouped FASTA files using accepted notebook endpoint assignments.

    The successful notebook mapping provides HG008 composite-name minimap2
    decisions as well as assembly-report assignments. The recorded sequence
    SHA-256 values, if supplied, must match the input endpoint FASTA.
    """
    if output_dir.exists():
        raise FileExistsError(output_dir)
    output_dir.parent.mkdir(parents=True, exist_ok=True)
    groups = defaultdict(list)
    with mapping.open(encoding="utf-8-sig", newline="") as table:
        reader = csv.DictReader(table, delimiter="\t")
        required = {"source_dataset", "dataset", "original_end_id", "output_id"}
        if not required <= set(reader.fieldnames or []):
            raise ValueError(f"Expected mapping columns: {', '.join(sorted(required))}")
        for row in reader:
            if row.get("status", "ACCEPTED") == "ACCEPTED":
                groups[_dataset_name(row["dataset"])].append(row)
    if not groups:
        raise ValueError(f"No accepted endpoints in {mapping}")

    with tempfile.TemporaryDirectory(prefix="assembly-grouping-", dir=output_dir.parent) as temp:
        staged = Path(temp) / "assemblies"
        staged.mkdir()
        with ExitStack() as stack:
            source_indices = {}
            manifest = stack.enter_context(
                (staged / "record_mapping.tsv").open("w", encoding="utf-8", newline="")
            )
            writer = csv.DictWriter(manifest, delimiter="\t", fieldnames=MAPPING_FIELDS)
            writer.writeheader()
            for dataset, rows in sorted(groups.items()):
                output = staged / f"{dataset}_chromosome_500kb.fa"
                seen = set()
                with output.open("w", encoding="ascii") as handle:
                    for row in sorted(rows, key=_endpoint_order):
                        output_id = row["output_id"]
                        source_dataset = _dataset_name(row["source_dataset"])
                        target = row["original_end_id"]
                        if output_id in seen:
                            raise ValueError(f"Duplicate grouped endpoint {dataset}/{output_id}")
                        seen.add(output_id)
                        if source_dataset not in source_indices:
                            source = ends_dir / f"{source_dataset}_500kb.fa"
                            index = SeqIO.index(str(source), "fasta")
                            stack.callback(index.close)
                            source_indices[source_dataset] = index
                        sequence = source_indices[source_dataset][target].seq.upper()
                        digest = _sha(sequence)
                        if row.get("sequence_sha256") and row["sequence_sha256"] != digest:
                            raise ValueError(f"Source sequence differs from the mapping: {source_dataset}/{target}")
                        write_fasta(handle, output_id, sequence)
                        side = row.get("source_side")
                        if not side:
                            legacy_end = CHROMOSOME.fullmatch(target[:-1]) and target[-1] in {"p", "q"}
                            suffix = re.search(r"__(left|right)500kb$", target)
                            if legacy_end:
                                side = "left" if target.endswith("p") else "right"
                            elif suffix:
                                side = suffix.group(1)
                            else:
                                raise ValueError(f"Missing source side for {source_dataset}/{target}")
                        normalized = {field: row.get(field, "") for field in MAPPING_FIELDS}
                        normalized.update(source_side=side, sequence_sha256=digest)
                        writer.writerow(normalized)
        staged.rename(output_dir)
    return len(groups)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    ends = commands.add_parser("ends", help="extract 500-kb left and right endpoints")
    ends.add_argument("input", type=Path, help="full assembly FASTA, optionally gzipped")
    ends.add_argument("--dataset", required=True, help="assembly name used in output files")
    ends.add_argument("--output-dir", required=True, type=Path)
    ends.add_argument("--assembly-report", type=Path, help="normalize legacy assembly accession IDs to chrN")
    group = commands.add_parser("group", help="replay accepted chromosome assignments")
    group.add_argument("--ends-dir", required=True, type=Path, help="directory of raw *_500kb.fa files")
    group.add_argument("--mapping", required=True, type=Path, help="successful notebook endpoint mapping TSV")
    group.add_argument("--output-dir", required=True, type=Path, help="new grouped FASTA directory")
    args = parser.parse_args()
    if args.command == "ends":
        fasta, table, count = extract_ends(
            args.input, args.dataset, args.output_dir, assembly_report=args.assembly_report
        )
        print(f"{count} ends written to {fasta} and {table}")
    else:
        count = group_ends(args.ends_dir, args.mapping, args.output_dir)
        print(f"{count} grouped assembly FASTA files written to {args.output_dir}")


if __name__ == "__main__":
    main()
