"""Shared per-block architecture measurements for the two fibroblast studies."""

from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from Levenshtein import distance


# The Figure 5 notebook uses a 46-nt 29-like prototype even though its label
# and Supplementary Methods S6 describe 48 nt. Preserve the actual literal
# here to reproduce the supplied Figure 5 analysis. Blood, cancer and
# chromosome-assembly analyses use the separate 48-nt S13 prototype.
PROTOTYPES = (
    "gcacgcccgcctgctggcagctggggacactgctgggccctcttgctccaacagtagtggc",
    "agcgcgggggtggcgcggtgcacgcgcagagacacgtccccggcgg",
    "ggcgcgccgcgccggcgcaggcgcagaga",
    "ccgctctgtgctgacgagaacgcaactcggccgtcgc",
)
FEATURE_LABELS = {
    "architecture_fragmentation_index_mean": "Fragmentation index",
    "architecture_compactness_index_mean": "Compactness",
    "architecture_n_islands_mean": "Island count",
    "architecture_total_bp_mean": "Total island length (bp)",
    "architecture_longest_island_bp_mean": "Longest island (bp)",
    "architecture_mean_island_bp_mean": "Mean island length (bp)",
    "architecture_gap_mean_bp_mean": "Mean gap (bp)",
    "architecture_gap_max_bp_mean": "Maximum gap (bp)",
}
_COMPLEMENT = str.maketrans("acgt", "tgca")


def scan_orientation(sequence: str):
    """Return the orientation-ranking tuple and the passing half-open intervals."""
    intervals = []
    best_fractions = []
    passing_fractions = []
    for prototype in PROTOTYPES:
        length = len(prototype)
        best = 0.0
        for start in range(len(sequence) - length + 1):
            end = start + length
            fraction = (length - distance(sequence[start:end], prototype)) / length
            best = max(best, fraction)
            if fraction >= 0.75:
                intervals.append((start, end))
                passing_fractions.append(fraction)
        best_fractions.append(best)
    return (len(intervals), sum(best_fractions), sum(passing_fractions)), intervals


def measure_block(sequence: str):
    """Measure the eight features for a nonempty A/C/G/T block."""
    forward = sequence.lower()
    forward_score, forward_hits = scan_orientation(forward)
    reverse_score, reverse_hits = scan_orientation(forward.translate(_COMPLEMENT)[::-1])
    passing = reverse_hits if reverse_score > forward_score else forward_hits
    islands = []
    for start, end in sorted(passing):
        if islands and start <= islands[-1][1]:
            islands[-1] = (islands[-1][0], max(end, islands[-1][1]))
        else:
            islands.append((start, end))
    lengths = [end - start for start, end in islands]
    gaps = [right[0] - left[1] for left, right in zip(islands, islands[1:])]
    count = len(lengths)
    total = sum(lengths)
    return (
        count / (total / 100.0) if total else np.nan,
        max(lengths) / total if total else np.nan,
        count,
        total,
        max(lengths, default=np.nan),
        total / count if count else np.nan,
        sum(gaps) / len(gaps) if gaps else np.nan,
        max(gaps, default=np.nan),
    )


def summarize_sample(archive_root: Path, sample: str):
    """Average valid block-level features for one Schmidt run."""
    path = archive_root / "Schmidt" / sample / "tar1_blocks.fa"
    if not path.is_file():
        raise FileNotFoundError(f"Missing TAR1 block FASTA for {sample}: {path}")
    metrics = []
    read_ids = set()
    with path.open(encoding="utf-8") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            cleaned = "".join(base for base in str(record.seq).lower() if base in "acgt")
            if cleaned:
                read_ids.add(record.id)
                metrics.append(measure_block(cleaned))
    if not metrics:
        raise ValueError(f"No nonempty A/C/G/T blocks in {path}")
    means = pd.DataFrame(metrics, columns=list(FEATURE_LABELS)).mean().to_dict()
    return {"sample": sample, "n_blocks": len(metrics), "n_unique_block_ids": len(read_ids), **means}
