"""The manuscript's blood donor and cancer sequencing cohorts."""

import csv
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from .core import DATA_DIR

AGE_CUTOFF = 65
SMOKE_SAMPLES = {"JH122", "JH23", "JH34", "JH35", "SRR26842273", "SRR26842322"}


@dataclass(frozen=True)
class Sample:
    sample: str
    dataset: str
    age: Optional[int]
    cell_line: str = ""
    tmm: str = "Normal"

    @property
    def group(self):
        if self.age is None:
            return "Cancer"
        return "Young" if self.age < AGE_CUTOFF else "Old"

    @property
    def fasta_group(self):
        return {"JH": "Karimian", "SRR": "Schmidt"}[self.dataset]

    def fasta(self, block_root):
        return Path(block_root) / self.fasta_group / self.sample / "tar1_blocks.fa"


def study_samples():
    with (DATA_DIR / "blood_donors.csv").open(newline="", encoding="utf-8") as handle:
        blood = [Sample(r["sample"], "JH", int(r["age"])) for r in csv.DictReader(handle)]
    with (DATA_DIR / "cancer_runs.csv").open(newline="", encoding="utf-8") as handle:
        cancer = [Sample(r["run"], "SRR", None, r["cell_line"], r["tmm"])
                  for r in csv.DictReader(handle)]
    return sorted(blood, key=lambda entry: entry.sample) + sorted(cancer, key=lambda entry: entry.sample)


def require_samples(block_root, smoke=False):
    samples = [s for s in study_samples() if not smoke or s.sample in SMOKE_SAMPLES]
    missing = [str(s.fasta(block_root)) for s in samples if not s.fasta(block_root).is_file()]
    if missing:
        details = "\n".join(missing[:8])
        raise FileNotFoundError(f"{len(missing)} required TAR1 FASTA files are missing:\n{details}")
    return samples
