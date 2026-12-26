# TAR1 chromosome-end study reproduction

Analysis code for **Organization of telomere-associated repeat 1 at human chromosome ends and its association with telomere length and cell proliferation**, by Daecheol Moon and Hwajin Lee.

The scripts in `src/tar1_reproduction/` run each analysis with explicit input and output paths. The two [notebooks](notebooks/) guide readers through those scripts and their results. The package follows the task-oriented structure of [TelTools](https://github.com/ktan8/teltools/tree/26b66f80eb6ab6db914b477347667f6fc46e1028), which documents stand-alone Python scripts with small example inputs and command-line instructions. The reference repository's [file tree](https://api.github.com/repos/ktan8/teltools/git/trees/26b66f80eb6ab6db914b477347667f6fc46e1028?recursive=1) contains zero notebooks.

## Install and try a small example

Use Python 3.9 or later and run these commands from the repository root.

```sh
python -m venv .venv
source .venv/bin/activate
python -m pip install -c requirements-verified.txt -e .
python -m tar1_reproduction.demo --out results/demo
```

On Windows PowerShell, activate with `.venv\Scripts\Activate.ps1`. The demo generates synthetic FASTAs and writes Figure 2 and 3 style outputs. Use a fresh demo output directory for each run. To use Jupyter, install with `python -m pip install -c requirements-verified.txt -e ".[notebooks]"` and run `jupyter lab` from the repository root.

## Data

The main read-based analyses start from the study’s Zenodo TAR1 block archive. Obtain `TAR1_blocks_all_20261023.tar.gz` from the study data record or the reviewer access link provided by the authors. Unpack it into a directory of your choice.

```sh
mkdir -p data/tar1_blocks
tar -xzf /path/to/TAR1_blocks_all_20261023.tar.gz -C data/tar1_blocks
```

The input root contains `Karimian/JH…/tar1_blocks.fa`, `Schmidt/SRR…/tar1_blocks.fa`, and `assemblies/<assembly>_chromosome_500kb/tar1_blocks.fa`. The archive includes 131 donor files, 53 Schmidt run files and 13 assembly-copy files. The cohort and phenotype mappings and the motif prototypes are shipped with the Python package. Full sequencing reads and reference assemblies are stored at their source repositories. Figure 1 and Supplementary Figure S1 also need the terminal context around TAR1. See [raw inputs and assembly reproduction](docs/preprocessing.md).

- Karimian et al. published the original Telomere Profiling reads and sample metadata. [Study](https://doi.org/10.1126/science.ado0431) · [Dryad data](https://doi.org/10.5061/dryad.dz08kps5d)
- Schmidt et al. published the Telo-seq reads and run-level telomere phenotypes. [Study](https://doi.org/10.1038/s41467-024-48917-7) · [NCBI BioProject PRJNA1040425](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1040425)
- Cancer growth measurements use the Sanger Cell Model Passports release dated 2022-09-07. [Growth table](https://cog.sanger.ac.uk/cmp/download/growth_rate_20220907.csv)

## Reproduce the read-based analyses

```sh
python -m tar1_reproduction.architecture --blocks data/tar1_blocks --out results/architecture
python -m tar1_reproduction.wavelet --blocks data/tar1_blocks --architecture-dir results/architecture --out results/wavelet
python -m tar1_reproduction.correlations --blocks data/tar1_blocks --architecture-dir results/architecture --output results/cancer
python -m tar1_reproduction.imr90 --blocks data/tar1_blocks --output results/imr90
python -m tar1_reproduction.reprogramming --blocks data/tar1_blocks --output results/reprogramming
```

You can run the cancer and fibroblast steps while the wavelet job is running. Each script has `--help`. The full architecture and CWT stages scan every eligible block. They can be time-intensive. CWT power is cached in batches under `results/wavelet/cwt_cache/` by default. Repeating the wavelet command reuses valid batches. Use `--cache` to place those batches on a volume with sufficient disk space. Use new output directories for `--smoke` runs, which process only six sample directories and up to six blocks per sample.

| Manuscript result | Workflow | Main outputs |
| --- | --- | --- |
| Fig. 1 and Supplementary Fig. S1, assembly comparisons | `assembly_inputs`, `assembly_wavelet` | Terminal scalograms, TAR1 intervals, islands and assembly comparisons |
| Fig. 2A, Supplementary Table S1, cord-blood and island-length summaries | `architecture` | Box/violin panels, run and independent-unit values, Mann–Whitney tests and BH-adjusted q values |
| Fig. 3, Supplementary Tables S2–S4 | `wavelet` | Shared SVD basis, preferred-scale windows, means, effect sizes and architecture associations |
| Fig. 4, Supplementary Tables S5–S6 | `correlations` | Ten cell-line summaries and 53 Pearson/Spearman comparisons |
| Fig. 5A–F, Supplementary Table S7 | `imr90` | Basecaller-specific IMR90 PD associations |
| Fig. 5G–L, Supplementary Table S8 | `reprogramming` | Basecaller-specific donor-paired changes |
| Supplementary Tables S9–S13 | Package inputs used by the corresponding modules | Source phenotypes, run mappings and motif sequences |

Study schematics and final manuscript page layouts are composed separately. The workflows produce analysis panels and their underlying tables.



See the [analysis map](docs/analysis-map.md) for what was retained from the source notebooks and how to validate the outputs.
