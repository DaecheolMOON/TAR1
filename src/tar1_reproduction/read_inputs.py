"""Screen one FASTQ or FASTA with the TelSize settings in Methods S2."""

import argparse
import csv
import gzip
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


def write_uppercase_fasta(source: Path, destination: Path) -> None:
    opener = gzip.open if source.suffix.lower() == ".gz" else open
    with opener(source, "rt", encoding="utf-8") as input_handle, destination.open(
        "w", encoding="utf-8"
    ) as output_handle:
        for line in input_handle:
            if line.startswith(">"):
                output_handle.write(line.rstrip("\r\n") + "\n")
            else:
                output_handle.write(line.strip().upper() + "\n")


def run_telsize(
    source: Path, output: Path, telsize_script: Path, *, threads: int = 8
) -> None:
    """Generate the sequence-containing TelSize TSV for a single sample."""
    if not source.is_file():
        raise FileNotFoundError(source)
    if not telsize_script.is_file():
        raise FileNotFoundError(telsize_script)
    if threads < 1:
        raise ValueError("threads must be positive")
    if output.exists():
        raise FileExistsError(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    suffixes = source.name.lower().removesuffix(".gz")

    with tempfile.TemporaryDirectory(prefix="telsize-", dir=output.parent) as temp:
        scratch = Path(temp)
        fasta_source = source
        if suffixes.endswith((".fastq", ".fq")):
            seqtk = shutil.which("seqtk")
            if seqtk is None:
                raise FileNotFoundError("seqtk is required to convert FASTQ to FASTA")
            fasta_source = scratch / "reads.fa"
            with fasta_source.open("wb") as handle:
                subprocess.run([seqtk, "seq", "-A", str(source)], stdout=handle, check=True)
        elif not suffixes.endswith((".fa", ".fasta", ".fna")):
            raise ValueError(f"Expected FASTA or FASTQ, optionally gzipped: {source}")

        fasta = scratch / "uppercase.fa"
        write_uppercase_fasta(fasta_source, fasta)
        result = scratch / "telsize.tsv"
        command = [
            sys.executable, str(telsize_script.resolve()), fasta.name,
            "--cutoff", "0.35", "--motif", "TTAGGG", "--movave", "50",
            "--movmed", "501", "--threads", str(threads), "--format", "png",
            "--folder", ".", "--nofig",
        ]
        with result.open("w", encoding="utf-8") as handle:
            subprocess.run(command, cwd=scratch, stdout=handle, check=True)

        with result.open(encoding="utf-8-sig", newline="") as handle:
            columns = next(csv.reader(handle, delimiter="\t"), [])
        fields = {column.lower() for column in columns}
        if not {"readname", "sequence", "classification", "telomerelength"} <= fields:
            raise ValueError("TelSize did not emit the required sequence-containing TSV")
        os.link(result, output)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="one FASTA or FASTQ, optionally gzipped")
    parser.add_argument("--telsize-script", required=True, type=Path, help="path to estimatetelsize.py")
    parser.add_argument("--output", required=True, type=Path, help="new TelSize TSV")
    parser.add_argument("--threads", type=int, default=8)
    args = parser.parse_args()
    run_telsize(args.input, args.output, args.telsize_script, threads=args.threads)
    print(args.output)


if __name__ == "__main__":
    main()
