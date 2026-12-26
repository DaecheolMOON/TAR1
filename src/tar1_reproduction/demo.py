"""Run the motif and wavelet workflows on a small synthetic fixture."""

import argparse
from pathlib import Path
import random

from .architecture import run as run_architecture
from .cohort import SMOKE_SAMPLES, study_samples
from .core import MOTIFS
from .wavelet import run as run_wavelet


def build_demo_blocks(root):
    rng = random.Random(20261226)
    samples = [sample for sample in study_samples() if sample.sample in SMOKE_SAMPLES]
    for sample_number, sample in enumerate(samples):
        path = sample.fasta(root)
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("x", encoding="ascii") as handle:
            for index in range(6):
                unit_length = 23 + (sample_number * 7 + index * 4) % 35
                unit = "".join(rng.choices("acgt", k=unit_length))
                motif = MOTIFS[(sample_number + index) % len(MOTIFS)]
                sequences = [motif * (2 + index), unit * (17 + sample_number),
                             "".join(rng.choices("acgt", k=80 + 15 * index)), motif * 3, unit * 8]
                seq = "".join(sequences)
                handle.write(f">synthetic_{index + 1}\n{seq.upper()}\n")


def run(output):
    output = Path(output)
    blocks = output / "synthetic_blocks"
    if blocks.exists():
        raise FileExistsError("Choose a new demo output directory to keep earlier results intact.")
    build_demo_blocks(blocks)
    arch = output / "architecture"
    run_architecture(blocks, arch, smoke=True)
    run_wavelet(blocks, arch, output / "wavelet", smoke=True)
    print(f"Synthetic demo outputs: {output}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    run(parser.parse_args().out)


if __name__ == "__main__":
    main()
