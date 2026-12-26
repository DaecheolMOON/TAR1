"""Extract strand-adjusted TAR1 hit envelopes using Methods S2."""

import argparse
import csv
import gzip
import math
import re
import shutil
import subprocess
import sys
import tempfile
from dataclasses import asdict, dataclass, fields
from pathlib import Path

from Bio import SeqIO


MIN_READ_LENGTH = 1_000
MIN_TELOMERE_LENGTH = 5
TAR1_EVALUE = 1e-5
TAR1_MODEL = {"NAME": "TAR1", "ACC": "DF000001137.4", "LENG": "2110", "CKSUM": "2730093366"}
BUNDLED_HMM = Path(__file__).with_name("data") / "TAR1_DF000001137.4.hmm"


@dataclass(frozen=True)
class Hit:
    target_name: str
    query_name: str
    hmm_from: int
    hmm_to: int
    ali_from: int
    ali_to: int
    env_from: int
    env_to: int
    source_read_length: int
    strand: str
    evalue: float
    score: float
    bias: float


def write_fasta(handle, identifier, sequence):
    text = str(sequence)
    handle.write(f">{identifier}\n")
    for start in range(0, len(text), 80):
        handle.write(text[start : start + 80] + "\n")


def _column(columns, names, *, required=False):
    for name in names:
        if name in columns:
            return columns[name]
    if required:
        raise ValueError(f"Missing column with one of these names: {', '.join(names)}")
    return None


def _number(value):
    try:
        result = float(value)
    except (ValueError, TypeError):
        return None
    return result if math.isfinite(result) else None


def filter_telomeric_reads(source, destination):
    """Write eligible rows of a sequence-containing TelSize TSV as FASTA."""
    csv.field_size_limit(sys.maxsize)
    seen = set()
    duplicates = {}
    with source.open(encoding="utf-8-sig", newline="") as input_handle, destination.open(
        "w", encoding="utf-8"
    ) as output_handle:
        rows = csv.DictReader(input_handle, delimiter="\t")
        columns = {field.strip().lower(): field for field in rows.fieldnames or []}
        name_col = _column(columns, ("readname", "read_name", "readid", "read_id", "name"), required=True)
        sequence_col = _column(columns, ("sequence", "seq"), required=True)
        class_col = _column(columns, ("classification", "class"))
        telomere_col = _column(columns, ("telomerelength", "telomere_length"))
        length_col = _column(columns, ("stringlength", "string_length", "readlength", "read_length"))

        for row in rows:
            sequence = re.sub(r"\s+", "", row.get(sequence_col) or "").upper()
            if not sequence or (row.get(class_col) or "").strip().lower() == "non_telomeric":
                continue
            telomere_length = _number(row.get(telomere_col))
            if telomere_col and (telomere_length is None or telomere_length < MIN_TELOMERE_LENGTH):
                continue
            read_length = _number(row.get(length_col))
            if (len(sequence) if read_length is None else read_length) < MIN_READ_LENGTH:
                continue

            name = re.sub(r"\s+", "_", (row.get(name_col) or "").strip())
            name = re.sub(r"[^A-Za-z0-9_.:\-|]", "_", name) or "unnamed_read"
            identifier = name
            while identifier in seen:
                duplicates[name] = duplicates.get(name, 0) + 1
                identifier = f"{name}__dup{duplicates[name]}"
            seen.add(identifier)
            write_fasta(output_handle, identifier, sequence)
    return len(seen)


def validate_model(hmm):
    """Check the Dfam accession, model length and HMMER header checksum."""
    observed = {}
    with hmm.open(encoding="ascii") as handle:
        for line in handle:
            values = line.split()
            if values and values[0] == "HMM":
                break
            if len(values) > 1 and values[0] in TAR1_MODEL:
                observed[values[0]] = values[1]
    if observed != TAR1_MODEL:
        raise ValueError(f"Expected TAR1 model metadata {TAR1_MODEL}, found {observed} in {hmm}")


def read_hits(tblout):
    """Yield nhmmer --tblout records in their original order."""
    with tblout.open(encoding="utf-8") as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            values = line.split(maxsplit=15)
            try:
                if values[11] not in {"+", "-"}:
                    raise ValueError("unexpected strand")
                hit = Hit(
                    values[0], values[2], *(int(value) for value in values[4:11]),
                    values[11], *(float(values[i]) for i in (12, 13, 14)),
                )
            except (IndexError, ValueError) as exc:
                raise ValueError(f"Invalid nhmmer --tblout record at {tblout}:{number}") from exc
            yield hit


def write_blocks(source_fasta, tblout, fasta, hit_table):
    """Apply one-based inclusive envelope coordinates and reverse complement negative hits."""
    hit_fields = [
        "sample_hit_id", *(field.name for field in fields(Hit)),
        "extract_start_1based", "extract_end_1based", "extracted_length",
    ]
    records = SeqIO.index(str(source_fasta), "fasta")
    count = 0
    try:
        with fasta.open("w", encoding="utf-8") as output, hit_table.open(
            "w", encoding="utf-8", newline=""
        ) as table:
            writer = csv.DictWriter(table, fieldnames=hit_fields, delimiter="\t")
            writer.writeheader()
            for number, hit in enumerate(read_hits(tblout), 1):
                if hit.evalue > TAR1_EVALUE:
                    continue
                if hit.target_name not in records:
                    raise ValueError(f"nhmmer target is missing from the input FASTA: {hit.target_name}")
                sequence = records[hit.target_name].seq
                if len(sequence) != hit.source_read_length:
                    raise ValueError(f"nhmmer target length has changed: {hit.target_name}")
                low, high = sorted((hit.env_from, hit.env_to))
                start, end = max(1, low), min(len(sequence), high)
                if end < start:
                    raise ValueError(f"Envelope does not overlap its target: {hit.target_name}")
                block = sequence[start - 1 : end]
                if hit.strand == "-":
                    block = block.reverse_complement()
                identifier = (
                    f"{hit.target_name}|TAR1_hit_{number}|strand={hit.strand}"
                    f"|source={start}-{end}|evalue={hit.evalue:.3e}|score={hit.score:.2f}"
                )
                write_fasta(output, identifier, block)
                writer.writerow({
                    "sample_hit_id": number, **asdict(hit), "extract_start_1based": start,
                    "extract_end_1based": end, "extracted_length": len(block),
                })
                count += 1
    finally:
        records.close()
    return count


def extract_sample(source, output, *, telomeric_tsv, hmm=None, existing_tblout=None, threads=6):
    """Run nhmmer or reuse an existing table, then save one sample's TAR1 outputs."""
    if hmm is not None and existing_tblout is not None:
        raise ValueError("Specify at most one of hmm or existing_tblout")
    if hmm is None and existing_tblout is None:
        hmm = BUNDLED_HMM
    if not source.is_file():
        raise FileNotFoundError(source)
    if output.exists():
        raise FileExistsError(output)
    if threads < 1:
        raise ValueError("threads must be positive")
    if hmm is not None:
        validate_model(hmm)
        nhmmer = shutil.which("nhmmer")
        if nhmmer is None:
            raise FileNotFoundError("nhmmer (HMMER 3.4) was not found on PATH")

    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="tar1-extraction-", dir=output.parent) as temp:
        scratch = Path(temp)
        staged = scratch / "sample"
        staged.mkdir()
        filtered = scratch / "eligible.fa"
        if telomeric_tsv:
            filter_telomeric_reads(source, filtered)
        elif source.suffix.lower() == ".gz":
            with gzip.open(source, "rb") as original, filtered.open("wb") as target:
                shutil.copyfileobj(original, target)
        else:
            filtered = source

        tblout = staged / "tar1_nhmmer.tblout"
        if existing_tblout is not None:
            shutil.copyfile(existing_tblout, tblout)
        elif filtered.stat().st_size == 0:
            tblout.write_text("# No targets passed filtering\n", encoding="utf-8")
        else:
            command = [
                nhmmer, "--dna", "--cpu", str(threads), "--noali", "--tblout", str(tblout),
                "-E", str(TAR1_EVALUE), "--incE", str(TAR1_EVALUE), str(hmm), str(filtered),
            ]
            result = subprocess.run(command, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
            if result.returncode:
                raise RuntimeError(f"nhmmer returned exit {result.returncode}: {result.stderr[-4000:]}")

        count = write_blocks(filtered, tblout, staged / "tar1_blocks.fa", staged / "tar1_hits.tsv")
        staged.rename(output)
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--telomeric-tsv", type=Path, help="TelSize TSV with sequences")
    inputs.add_argument("--eligible-fasta", type=Path, help="FASTA with only eligible targets")
    models = parser.add_mutually_exclusive_group()
    models.add_argument("--hmm", type=Path, help="override the bundled Dfam DF000001137.4 profile")
    models.add_argument("--tblout", type=Path, help="existing nhmmer table against the same targets")
    parser.add_argument("--output", required=True, type=Path, help="new sample directory")
    parser.add_argument("--threads", type=int, default=6)
    args = parser.parse_args()
    count = extract_sample(
        args.telomeric_tsv or args.eligible_fasta, args.output, telomeric_tsv=args.telomeric_tsv is not None,
        hmm=args.hmm, existing_tblout=args.tblout, threads=args.threads,
    )
    print(f"{count} TAR1 blocks written to {args.output / 'tar1_blocks.fa'}")


if __name__ == "__main__":
    main()
