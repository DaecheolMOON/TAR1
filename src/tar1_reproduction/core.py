"""Study motif prototypes, FASTA iteration, and motif-positive islands."""

import csv
from pathlib import Path

from Levenshtein import distance

DATA_DIR = Path(__file__).with_name("data")
COMPLEMENT = str.maketrans("acgtACGT", "tgcaTGCA")
MIN_SIMILARITY = 0.75

with (DATA_DIR / "motif_prototypes.csv").open(newline="", encoding="utf-8") as handle:
    MOTIFS = tuple(row["sequence"].lower() for row in csv.DictReader(handle))


def fasta_records(path):
    """Yield the full FASTA header and lowercase sequence for each record."""
    header = None
    chunks = []
    with Path(path).open(encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks).lower()
                header, chunks = line[1:].strip(), []
                if not header:
                    raise ValueError(f"Missing FASTA header text in {path}")
            elif header is None:
                raise ValueError(f"Sequence appeared before the first FASTA header in {path}")
            else:
                chunks.append(line)
        if header is not None:
            yield header, "".join(chunks).lower()


def revcomp(sequence):
    # The original group scanner complements ACGT and keeps other symbols literal.
    return sequence.translate(COMPLEMENT)[::-1].lower()


def scan_orientation(sequence):
    """Find qualifying windows and calculate the original orientation tie-breaks."""
    intervals = []
    best_sum = 0.0
    matching_sum = 0.0
    for motif in MOTIFS:
        size = len(motif)
        best = 0.0
        accepted_sum = 0.0
        for start in range(len(sequence) - size + 1):
            end = start + size
            similarity = (size - distance(sequence[start:end], motif)) / size
            best = max(best, similarity)
            if similarity >= MIN_SIMILARITY:
                intervals.append((start, end))
                accepted_sum += similarity
        best_sum += best
        matching_sum += accepted_sum
    return (len(intervals), best_sum, matching_sum), intervals


def merge_intervals(intervals, max_gap=0):
    """Merge ordered or unordered half-open intervals, including adjacency."""
    merged = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1] + max_gap:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged


def motif_islands(sequence):
    """Return the chosen orientation and its zero-based, half-open islands."""
    forward_score, forward = scan_orientation(sequence.lower())
    reverse_score, reverse = scan_orientation(revcomp(sequence))
    if reverse_score > forward_score:
        return "reverse_complement", merge_intervals(reverse)
    return "forward", merge_intervals(forward)
