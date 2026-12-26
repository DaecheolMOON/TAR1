"""Chromosome-end TAR1 analysis for Figure 1 and Supplementary Figure S1."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

from Bio.Align import PairwiseAligner
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import pywt

from .core import DATA_DIR, fasta_records, merge_intervals, scan_orientation
from .extraction import validate_model

WINDOW = 30_000
KMER_LENGTH = 20
SCALES = np.arange(200, 501)
ASSEMBLIES = (
    "chm13v2.0", "hg002_maternal", "hg002_paternal", "H9_hap1", "H9_hap2",
    "BJ_hap1", "BJ_hap2", "IMR90_hap1", "IMR90_hap2",
    "HG008_tumor_hap1", "HG008_tumor_hap2", "HG008_normal_hap1", "HG008_normal_hap2",
)
LABELS = (
    "CHM13 v2.0", "HG002 maternal", "HG002 paternal", "H9 hap1", "H9 hap2",
    "BJ hap1", "BJ hap2", "IMR90 hap1", "IMR90 hap2",
    "HG008 tumor hap1", "HG008 tumor hap2", "HG008 normal hap1", "HG008 normal hap2",
)
ASSEMBLY_LABEL = dict(zip(ASSEMBLIES, LABELS))
HG008_COMBINED = ("HG008_tumor_combined", "HG008_normal_combined")
FIRST_AUTOSOMAL_ACCESSION = {
    "BJ_hap1": 150247, "BJ_hap2": 150284, "IMR90_hap1": 150201, "IMR90_hap2": 150224,
}
CHROMOSOMES = tuple(map(str, range(1, 23))) + ("X", "Y")
ARMS = tuple(chromosome + arm for chromosome in CHROMOSOMES for arm in "pq")
IUPAC = str.maketrans("acgtryswkmbdhvn", "tgcayrswmkvhdbn")
DNA = set("acgtryswkmbdhvn")
KNOWN = re.compile(r"[acgt]+")
CHROMOSOME = re.compile(r"(?<![a-z0-9])chr(\d+|[xy])(?:[_-]?([pq]))?(?![a-z0-9])", re.I)
SIDE = re.compile(r"(?:^|[_|:;-])(left|right)(?:[_-]?500kb)?(?=$|[_|:;-])", re.I)
HAPLOTYPE = re.compile(r"(?:^|[_|:;-])hap(?:lotype)?[_-]?([12])(?=$|[_|:;-])", re.I)
ACCESSION = re.compile(r"(?<![a-z0-9])CM(\d+)\.1(?![a-z0-9])", re.I)
SOURCE = re.compile(r"(?:^|\|)source=(\d+)-(\d+)(?=\||$)", re.I)
STRAND = re.compile(r"(?:^|\|)strand=([+-])(?=\||$)", re.I)


@dataclass(frozen=True)
class End:
    dataset: str
    identifier: str
    side: str
    arm: str
    sequence: str


@dataclass(frozen=True)
class Annotation:
    interval: tuple[int, int] | None
    sequence: str
    islands: tuple[tuple[int, int], ...]
    scan_orientation: str
    hit_count: int


def reverse_complement(sequence):
    return sequence.translate(IUPAC)[::-1]


def is_complete(annotation, end):
    return annotation.interval is not None and annotation.interval[1] <= min(WINDOW, len(end.sequence))


def read_mapping(path):
    by_output, by_original = {}, {}
    if path is None:
        return by_output, by_original
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("status", "ACCEPTED") == "ACCEPTED" and row.get("output_id"):
                by_output[row["dataset"], row["output_id"]] = row
                by_original[row["dataset"], row["original_end_id"]] = row
    return by_output, by_original


def label_end(dataset, identifier, mapping=None):
    source_id = mapping["original_end_id"] if mapping else identifier
    matches = CHROMOSOME.findall(source_id)
    explicit_arms = {arm.lower() for _, arm in matches if arm}
    source_side = mapping.get("source_side", "") if mapping else ""
    side_match = SIDE.search(source_id)
    side = source_side or (side_match.group(1).lower() if side_match else "")
    if not side and len(explicit_arms) == 1:
        side = {"p": "left", "q": "right"}[next(iter(explicit_arms))]
    chromosomes = {chromosome.upper() for chromosome, _ in matches}
    if len(chromosomes) != 1 and mapping and mapping.get("chromosome"):
        chromosomes = {mapping["chromosome"].removeprefix("chr").upper()}
    if not chromosomes and dataset in FIRST_AUTOSOMAL_ACCESSION:
        accession = ACCESSION.search(source_id)
        if accession:
            offset = int(accession.group(1)) - FIRST_AUTOSOMAL_ACCESSION[dataset]
            if 0 <= offset < 22:
                chromosomes = {str(offset + 1)}
    chromosome = next(iter(chromosomes)) if len(chromosomes) == 1 else ""
    if chromosome in CHROMOSOMES and side in {"left", "right"}:
        return side, chromosome + ("p" if side == "left" else "q")
    return side, ""


def find_fasta(directory, stem):
    for extension in (".fa", ".fasta", ".fna"):
        candidate = directory / (stem + extension)
        if candidate.is_file():
            return candidate
    return None


def select_sources(ends_dir, selected, mapping):
    """Prefer original end FASTAs, which retain every HG008 terminal record."""
    sources = []
    for dataset in selected:
        if dataset.startswith("HG008_"):
            merged = dataset.rsplit("_hap", 1)[0] + "_combined"
            original = find_fasta(ends_dir, merged + "_500kb")
            if original is not None:
                if (merged, original) not in sources:
                    sources.append((merged, original))
                continue
        original = find_fasta(ends_dir, dataset + "_500kb")
        grouped = find_fasta(ends_dir, dataset + "_chromosome_500kb")
        if original is None and grouped is None:
            raise FileNotFoundError(f"Missing {dataset}_500kb.fa or grouped equivalent in {ends_dir}")
        if original is None and not mapping:
            raise ValueError("Grouped FASTA IDs require --mapping record_mapping.tsv to resolve orientation")
        sources.append((dataset, original or grouped))
    return sources


def read_ends(source, fasta, maps):
    by_output, by_original = maps
    records = {}
    for header, sequence in fasta_records(fasta):
        identifier = header.split()[0]
        dataset = source
        if source in HG008_COMBINED:
            match = HAPLOTYPE.search(identifier)
            dataset = source.removesuffix("_combined") + ("_hap" + match.group(1) if match else "_unassigned")
        mapping = by_output.get((dataset, identifier)) or by_original.get((dataset, identifier))
        if mapping and identifier == mapping.get("output_id") and mapping.get("sequence_sha256"):
            digest = hashlib.sha256(sequence.upper().encode("ascii")).hexdigest()
            if digest != mapping["sequence_sha256"]:
                raise ValueError(f"Grouped end sequence differs from its mapping: {dataset}:{identifier}")
        side, arm = label_end(dataset, identifier, mapping)
        if identifier in records or not sequence or len(sequence) > 500_000 or set(sequence) - DNA:
            raise ValueError(f"Duplicated ID or invalid 500-kb end sequence: {fasta.name} / {identifier}")
        records[identifier] = End(dataset, identifier, side, arm, sequence)
    if not records:
        raise ValueError(f"No terminal records in {fasta}")
    return records


def place_hit(header, block, candidates):
    coordinates = SOURCE.search(header)
    strand = STRAND.search(header)
    reverse = reverse_complement(block)
    if coordinates and strand:
        first, last = sorted(map(int, coordinates.groups()))
        start = first - 1
        query = reverse if strand.group(1) == "-" else block
        matches = [
            (end.identifier, start, last) for end in candidates
            if 0 <= start < last <= len(end.sequence) and end.sequence[start:last] == query
        ]
        if len(matches) == 1:
            return matches[0], "source_coordinates_verified"
    placements = set()
    for end in candidates:
        for query in {block, reverse}:
            position = end.sequence.find(query)
            if position >= 0:
                placements.add((end.identifier, position, position + len(query)))
                if end.sequence.find(query, position + 1) >= 0:
                    return None, "ambiguous_sequence_match"
    if len(placements) != 1:
        return None, "ambiguous_sequence_match" if placements else "sequence_not_verified"
    return placements.pop(), "unique_full_sequence_match"


def block_path(directory, dataset):
    if directory is None:
        return None
    for suffix in ("_chromosome_500kb", "_500kb", ""):
        path = find_fasta(directory / (dataset + suffix), "tar1_blocks")
        if path:
            return path
    return None


def hmm_hits(fasta, hmm, threads):
    validate_model(hmm)
    executable = shutil.which("nhmmer")
    if not executable:
        raise FileNotFoundError("nhmmer must be on PATH when --hmm is used")
    with TemporaryDirectory(prefix="tar1-end-hmm-") as temporary:
        table = Path(temporary) / "hits.tbl"
        command = [
            executable, "--dna", "--cpu", str(threads), "--noali", "--tblout", str(table),
            "-E", "1e-5", "--incE", "1e-5", str(hmm), str(fasta),
        ]
        subprocess.run(command, check=True, stdout=subprocess.DEVNULL)
        with table.open() as handle:
            for line in handle:
                if line.startswith("#") or not line.strip():
                    continue
                fields = line.split()
                start, stop = sorted((int(fields[8]), int(fields[9])))
                yield fields[0], start - 1, stop


def source_hits(source, fasta, ends, paths, by_output, hmm, threads):
    hits, audit = defaultdict(list), []
    provided = block_path(paths, source)
    if provided is None and hmm is not None:
        for identifier, start, stop in hmm_hits(fasta, hmm, threads):
            if identifier not in ends or not 0 <= start < stop <= len(ends[identifier].sequence):
                raise ValueError(f"Invalid nhmmer coordinates for {identifier}: {start}, {stop}")
            hits[identifier].append((start, stop))
            audit.append((source, identifier, "nhmmer", identifier, start, stop))
        return hits, audit
    scoped = [(source, provided)] if provided else [
        (dataset, block_path(paths, dataset)) for dataset in sorted({end.dataset for end in ends.values()})
        if not dataset.endswith("_unassigned")
    ]
    if not scoped or any(path is None for _, path in scoped):
        raise FileNotFoundError(f"Missing block FASTA for {source}; supply it under --blocks-dir or use --hmm")
    for dataset, path in scoped:
        eligible = [end for end in ends.values() if dataset == source or end.dataset == dataset]
        for header, seq in fasta_records(path):
            if not seq or set(seq) - DNA:
                raise ValueError(f"Invalid DNA block {header} in {path}")
            target = header.split("|", 1)[0].split()[0]
            mapping = by_output.get((dataset, target))
            if target in ends:
                candidates = [ends[target]]
            elif mapping and mapping["original_end_id"] in ends:
                candidates = [ends[mapping["original_end_id"]]]
            else:
                candidates = eligible
            placement, status = place_hit(header, seq, candidates)
            if placement is None:
                audit.append((dataset, header, status, "", "", ""))
            else:
                identifier, start, stop = placement
                hits[identifier].append((start, stop))
                audit.append((dataset, header, status, identifier, start, stop))
    return hits, audit


def tip_window(end):
    if end.side == "left":
        return end.sequence[:WINDOW]
    return reverse_complement(end.sequence[-WINDOW:])


def annotate(end, hits):
    if not end.side:
        raise ValueError(f"Cannot determine end orientation for {end.identifier}")
    hit_count = len(set(hits))
    intervals = [item for item in merge_intervals(set(hits), max_gap=300) if item[1] - item[0] >= 1000]
    if end.side == "right":
        length = len(end.sequence)
        intervals = [(length - stop, length - start) for start, stop in intervals]
    if not intervals:
        return Annotation(None, "", (), "", hit_count)
    a, b = min(intervals, key=lambda item: (item[0], -(item[1] - item[0])))
    if end.side == "left":
        sequence = end.sequence[a:b]
    else:
        length = len(end.sequence)
        sequence = reverse_complement(end.sequence[length - b:length - a])
    f_score, forward = scan_orientation(sequence)
    r_score, reverse = scan_orientation(reverse_complement(sequence))
    if r_score > f_score:
        length = len(sequence)
        local_islands = merge_intervals((length - stop, length - start) for start, stop in reverse)
        orientation = "reverse_complement"
    else:
        local_islands = merge_intervals(forward)
        orientation = "forward"
    return Annotation((a, b), sequence, tuple((a + start, a + stop) for start, stop in local_islands), orientation, hit_count)


def recurrence_runs(sequence):
    """Count exact 20-mers across valid spans and yield a signal per span."""
    sequence = sequence.lower()
    spans = [
        (m.start(), m.end() - KMER_LENGTH + 1)
        for m in KNOWN.finditer(sequence) if m.end() - m.start() >= KMER_LENGTH
    ]
    counts = Counter(
        sequence[position:position + KMER_LENGTH]
        for start, stop in spans for position in range(start, stop)
    )
    for start, stop in spans:
        signal = np.fromiter(
            (counts[sequence[position:position + KMER_LENGTH]] for position in range(start, stop)),
            dtype=np.float64, count=stop - start,
        )
        yield start, stop, signal


def power_batches(signal, scales):
    for offset in range(0, len(scales), 16):
        indices = slice(offset, offset + 16)
        coefficients, _ = pywt.cwt(signal, scales[indices], "morl", method="fft")
        yield indices, np.square(np.abs(coefficients))


def log_scalogram(sequence, scales=SCALES):
    """Compute the S8 power map without bridging ambiguous-base gaps."""
    positions = len(sequence) - KMER_LENGTH + 1
    if positions <= 0:
        return None
    data = np.full((len(scales), positions), np.nan, dtype=np.float32)
    for start, stop, signal in recurrence_runs(sequence):
        if len(signal) <= 2 * scales[-1]:
            continue
        for indices, power in power_batches(signal, scales):
            data[indices, start:stop] = np.log10(1 + power)
    return data if np.isfinite(data).any() else None


def color_maximum(data):
    selected = data[:, ::16]
    peak = float(np.nanpercentile(selected, 99.5)) if np.isfinite(selected).any() else 0.0
    if not np.isfinite(peak) or peak <= 0:
        peak = float(np.nanmax(data)) or 1.0
    return peak


def draw_scalogram(axis, sequence, annotation, *, scales=SCALES, compact=False):
    data = log_scalogram(sequence, scales)
    colors = plt.get_cmap("viridis").copy()
    colors.set_bad("#dce0e5")
    axis.set_facecolor("#dce0e5")
    if data is not None:
        first_edge = (KMER_LENGTH / 2 - 0.5) / 1000
        last_edge = first_edge + data.shape[1] / 1000
        stride = max(1, data.shape[1] // 1800) if compact else 1
        image = axis.imshow(
            data[:, ::stride], origin="lower", aspect="auto", interpolation="nearest",
            extent=(first_edge, last_edge, scales[0] - 0.5, scales[-1] + 0.5),
            cmap=colors, vmin=0, vmax=color_maximum(data), rasterized=True,
        )
        limit = 3 * scales / 1000
        for x in (limit, len(sequence) / 1000 - limit):
            axis.plot(x, scales, "w--", alpha=0.8, linewidth=0.55)
        if not compact:
            axis.figure.colorbar(image, ax=axis, label="log10(1 + power)")
    if annotation.interval and annotation.interval[0] < len(sequence):
        start, stop = annotation.interval
        axis.axvspan(start / 1000, min(stop, len(sequence)) / 1000, color="#fd334e", alpha=0.33)
    for start, stop in annotation.islands:
        if start < len(sequence):
            axis.plot(
                [start / 1000, min(stop, len(sequence)) / 1000], [-0.025, -0.025],
                transform=axis.get_xaxis_transform(), color="black", lw=1.5, clip_on=False,
            )
    axis.set(xlim=(0, len(sequence) / 1000), ylim=(scales[0], scales[-1]))
    if not compact:
        axis.set(xlabel="Distance from assembly end (kb)", ylabel="Nominal Morlet scale")


def plot_supplement(path, entries, names, arms):
    plt.switch_backend("Agg")
    cells = defaultdict(list)
    for end, annotation in entries:
        if end.dataset in names and end.arm in arms:
            cells[end.arm, end.dataset].append((end, annotation))
    with PdfPages(path) as pdf:
        for offset in range(0, len(arms), 3):
            group = arms[offset:offset + 3]
            rows = []
            for arm in group:
                copies = max((len(cells[arm, name]) for name in names), default=1)
                rows.extend((arm, index) for index in range(max(1, copies)))
            fig, grid = plt.subplots(
                len(rows), len(names), figsize=(2.8 * len(names), 2.15 * len(rows)),
                squeeze=False, layout="constrained",
            )
            for row, (arm, index) in zip(grid, rows):
                for axis, name in zip(row, names):
                    if index < len(cells[arm, name]):
                        end, annotation = cells[arm, name][index]
                        draw_scalogram(axis, tip_window(end), annotation, compact=True)
                        axis.set_title(f"{arm}  {ASSEMBLY_LABEL[name]}", fontsize=8)
                        axis.tick_params(labelsize=7)
                    else:
                        axis.set_axis_off()
            fig.supxlabel("Distance from assembly end (kb)")
            fig.supylabel("Nominal Morlet scale")
            fig.suptitle(
                "TAR1 at chromosome ends | Red: selected TAR1 | Black: motif-positive islands | "
                "Gray: unavailable power | Color range scaled per end",
                fontsize=10,
            )
            pdf.savefig(fig, dpi=115)
            plt.close(fig)


def plot_figure1(path, entries):
    maternal = {
        end.arm: (end, annotation) for end, annotation in entries
        if end.dataset == "hg002_maternal" and end.arm in {"7q", "2q"} and is_complete(annotation, end)
    }
    if set(maternal) != {"7q", "2q"}:
        return
    q7, annotation = maternal["7q"]
    q2 = maternal["2q"][1]
    block = annotation.sequence
    block_scales = np.arange(50, 451)
    signal = next(recurrence_runs(block))[2]
    energy = np.empty(len(block_scales), dtype=float)
    for indices, power in power_batches(signal, block_scales):
        energy[indices] = power.sum(axis=1)
    energy -= energy.mean()
    norm = np.linalg.norm(energy)
    if norm:
        energy /= norm
    fig, axes = plt.subplots(4, 1, figsize=(7.8, 9.5), layout="constrained")
    draw_scalogram(axes[0], tip_window(q7), annotation)
    axes[0].set_title("A. HG002 maternal 7q: terminal window", loc="left")
    start = annotation.interval[0]
    local = tuple((a - start, b - start) for a, b in annotation.islands)
    draw_scalogram(
        axes[1], block, Annotation(None, block, local, "", 0), scales=block_scales,
    )
    axes[1].set(xlabel="Distance from TAR1 interval start (kb)")
    axes[1].set_title("7q TAR1: recurrence recalculated within the interval", loc="left")
    axes[2].plot(block_scales, energy, color="#385c77")
    axes[2].set(xlabel="Nominal Morlet scale", ylabel="Normalized sum of power")
    first, last = q2.interval
    for a, b in q2.islands:
        axes[3].broken_barh([(a - first, b - a)], (0, 1), color="#3d3d3d")
    axes[3].set(xlim=(0, last - first), yticks=[], xlabel="Distance from TAR1 interval start (bp)")
    axes[3].set_title("B. HG002 maternal 2q: motif-positive islands", loc="left")
    fig.savefig(path)
    plt.close(fig)


def alignment_summary(first, second):
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -2
    aligner.open_gap_score = -4
    aligner.extend_gap_score = -1
    aligned_first, aligned_second = aligner.align(first, second)[0].aligned
    matches = paired = 0
    for (start_a, stop_a), (start_b, stop_b) in zip(aligned_first, aligned_second):
        paired += stop_a - start_a
        matches += sum(x == y for x, y in zip(first[start_a:stop_a], second[start_b:stop_b]))
    inserted, deleted = len(second) - paired, len(first) - paired
    columns = paired + inserted + deleted
    return matches / columns, matches / paired if paired else None, matches, paired, columns, inserted, deleted


def write_tsv(path, columns, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)


def lengths(annotation):
    return [stop - start for start, stop in annotation.islands]


def gaps(annotation):
    return [
        next_start - stop
        for (_, stop), (next_start, _) in zip(annotation.islands[:-1], annotation.islands[1:])
    ]


def island_strings(annotation):
    position = annotation.interval[0]
    return [annotation.sequence[start - position:stop - position] for start, stop in annotation.islands]


def compare_assemblies(out_dir, entries):
    columns = (
        "arm", "full_alignment_identity", "paired_base_identity", "matches", "paired_bases",
        "alignment_columns", "paternal_insertion_bases", "paternal_deletion_bases",
        "maternal_island_bp", "paternal_island_bp", "maternal_internal_gaps_bp", "paternal_internal_gaps_bp",
    )
    by_arm = defaultdict(dict)
    for end, annotation in entries:
        if end.arm in ARMS[:44] and end.dataset in ASSEMBLIES[:9] and is_complete(annotation, end):
            if end.dataset in by_arm[end.arm]:
                raise ValueError(f"Multiple representative {end.dataset} intervals for {end.arm}")
            by_arm[end.arm][end.dataset] = annotation
    pairs, conserved, examples = [], [], []
    for arm in ARMS[:44]:
        available = by_arm[arm]
        m, p = available.get("hg002_maternal"), available.get("hg002_paternal")
        if m is not None and p is not None:
            aligned = alignment_summary(m.sequence, p.sequence)
            pairs.append((arm, *aligned, lengths(m), lengths(p), gaps(m), gaps(p)))
            local_index = {"2p": 0, "2q": 2}.get(arm)
            if local_index is not None and len(m.islands) > local_index and len(p.islands) > local_index:
                blocks = []
                for annotation in (m, p):
                    blocks.append(island_strings(annotation)[local_index])
                local = alignment_summary(*blocks)
                length_change = len(blocks[1]) - len(blocks[0])
                examples.append((arm, local_index + 1, *(map(len, blocks)), length_change, length_change / 29, *local))
        if set(available) == set(ASSEMBLIES[:9]):
            counts = [len(annotation.islands) for annotation in available.values()]
            conserved.append((arm, min(counts), max(counts), max(counts) - min(counts)))
    write_tsv(out_dir / "hg002_parental_tar1_alignments.tsv", columns, pairs)
    write_tsv(
        out_dir / "hg002_example_island_alignments.tsv",
        ("arm", "island_number", "maternal_bp", "paternal_bp", "gain_bp", "gain_div_29", *columns[1:8]),
        examples,
    )
    write_tsv(out_dir / "nine_assembly_island_counts.tsv", ("arm", "min", "max", "span"), conserved)
    write_tsv(
        out_dir / "cross_assembly_examples.tsv", ("arm", "assembly", "island_bp", "gap_bp"),
        [(arm, name, lengths(data), gaps(data)) for arm in ("1q", "2p") for name, data in by_arm[arm].items()],
    )
    p2 = [annotation for annotation in by_arm["2p"].values() if len(annotation.islands) == 3]
    q1 = [annotation for annotation in by_arm["1q"].values() if len(annotation.islands) == 5]
    summary = {
        "hg002_maternal_complete_autosomal_arms": sum("hg002_maternal" in row for row in by_arm.values()),
        "hg002_paternal_complete_autosomal_arms": sum("hg002_paternal" in row for row in by_arm.values()),
        "hg002_paired_complete_autosomal_arms": len(pairs),
        "hg002_median_full_alignment_identity": float(np.median([row[1] for row in pairs])) if pairs else None,
        "hg002_median_paired_base_identity": float(np.median([row[2] for row in pairs])) if pairs else None,
        "hg002_paired_base_identity_at_least_99_percent": sum(row[2] is not None and row[2] >= 0.99 for row in pairs),
        "all_nine_assemblies_complete_autosomal_arms": len(conserved),
        "all_nine_island_count_range_at_most_two": sum(row[3] <= 2 for row in conserved),
        "2p_copies_with_three_islands": len(p2),
        "2p_unique_sequences_in_islands_two_and_three": [
            len({island_strings(annotation)[i] for annotation in p2}) for i in (1, 2)
        ],
        "2p_unique_gap_profiles": len({tuple(gaps(annotation)) for annotation in p2}),
        "1q_copies_with_five_islands": len(q1),
        "1q_identical_gap_profile_maximum_copies": max(Counter(tuple(gaps(annotation)) for annotation in q1).values(), default=0),
    }
    (out_dir / "assembly_comparison_summary.json").write_text(json.dumps(summary, indent=2) + "\n")


def run(
    ends_dir, out_dir, *, blocks_dir=None, mapping=None, hmm=None, threads=2,
    selected=ASSEMBLIES, arms=ARMS, numeric_only=False,
):
    """Map, validate and annotate terminal records, then create the study outputs."""
    out_dir.mkdir(parents=True, exist_ok=True)
    mapping = mapping or DATA_DIR / "assembly_record_mapping.tsv"
    maps = read_mapping(mapping)
    entries, audit, unassigned = [], [], []
    for source, path in select_sources(ends_dir, selected, mapping):
        records = read_ends(source, path, maps)
        hits, hit_audit = source_hits(source, path, records, blocks_dir, maps[0], hmm, threads)
        audit.extend(hit_audit)
        for end in records.values():
            if end.dataset not in selected and not end.dataset.endswith("_unassigned"):
                continue
            if not end.arm:
                unassigned.append((end.dataset, end.identifier, end.side, len(end.sequence)))
            if end.side and (end.arm in arms or not end.arm):
                entries.append((end, annotate(end, hits[end.identifier])))
    write_tsv(
        out_dir / "assembly_end_report.tsv",
        ("assembly", "arm", "record_id", "side", "end_bp", "verified_hits", "tip_start0",
         "tip_end0", "scan_orientation", "island_count", "islands_tip0"),
        [
            (
                end.dataset, end.arm, end.identifier, end.side, len(end.sequence), annotation.hit_count,
                *(annotation.interval if annotation.interval is not None else ("", "")),
                annotation.scan_orientation, len(annotation.islands),
                ";".join(f"{a}-{b}" for a, b in annotation.islands),
            )
            for end, annotation in entries
        ],
    )
    write_tsv(
        out_dir / "assembly_hit_audit.tsv",
        ("assembly", "hit", "status", "target", "start0", "end0"), audit,
    )
    write_tsv(out_dir / "unassigned_assembly_ends.tsv", ("assembly", "id", "side", "bp"), unassigned)
    compare_assemblies(out_dir, entries)
    unmapped = sum(not row[3] for row in audit)
    if unmapped:
        print(f"{unmapped} block records did not map unambiguously; see assembly_hit_audit.tsv")
    if not numeric_only:
        plot_supplement(out_dir / "supplementary_figure_s1_scalograms.pdf", entries, selected, arms)
        plot_figure1(out_dir / "figure_1_data_panels.pdf", entries)
    return entries


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ends-dir", required=True, type=Path, help="500-kb terminal FASTAs in reference orientation")
    parser.add_argument("--blocks-dir", type=Path, help="assemblies subfolder of the extracted TAR1 archive")
    parser.add_argument("--mapping", type=Path, help="grouped FASTA mapping (default: bundled study mapping)")
    parser.add_argument("--hmm", type=Path, help="exact TAR1 HMM to fill missing block files, including combined HG008")
    parser.add_argument("--threads", type=int, default=2, help="threads for nhmmer")
    parser.add_argument("--assembly", action="append", choices=ASSEMBLIES, help="limit to this assembly, repeat as needed")
    parser.add_argument("--arm", action="append", choices=ARMS, help="limit to this arm, repeat as needed")
    parser.add_argument("--numeric-only", action="store_true", help="skip plotting and positional CWT")
    parser.add_argument("--out-dir", required=True, type=Path)
    args = parser.parse_args()
    if args.blocks_dir is None and args.hmm is None:
        parser.error("supply --blocks-dir or --hmm")
    if args.threads < 1:
        parser.error("--threads must be positive")
    run(
        args.ends_dir, args.out_dir, blocks_dir=args.blocks_dir, mapping=args.mapping,
        hmm=args.hmm, threads=args.threads, selected=tuple(args.assembly or ASSEMBLIES),
        arms=tuple(args.arm or ARMS), numeric_only=args.numeric_only,
    )


if __name__ == "__main__":
    main()
