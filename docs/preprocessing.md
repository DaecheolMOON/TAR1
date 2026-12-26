# TAR1 extraction and assembly inputs

The read-based analyses use the study's extracted `tar1_blocks.fa` files. If you have the author archive, keep the existing `Karimian/`, `Schmidt/` and `assemblies/` directories. To reconstruct blocks from source data, use the workflow below.

## Screen and extract one sequencing sample

Karimian et al. Telomere Profiling reads are available from the [Dryad data record](https://doi.org/10.5061/dryad.dz08kps5d). Schmidt et al. Telo-seq runs are available under [NCBI BioProject PRJNA1040425](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1040425), SRA study SRP472177. Match the sample names and run accessions to the study manifest. Keep the different basecalls from each flow cell separate.

The wrapper uses the Python TelSize command in the public repository. The following pinned checkout fixes the source version used by these instructions. The original notebook did not record a Git commit.

```bash
mkdir -p build
git clone https://github.com/ktan8/teltools.git build/teltools
git -C build/teltools checkout 26b66f80eb6ab6db914b477347667f6fc46e1028

python -m tar1_reproduction.read_inputs reads/JH100.fastq.gz \
  --telsize-script build/teltools/telsize/estimateTelLength/estimateTelSize.py \
  --output build/JH100.telsize.tsv --threads 8

python -m tar1_reproduction.extraction \
  --telomeric-tsv build/JH100.telsize.tsv \
  --output build/tar1/Karimian/JH100 --threads 6
```

Use a locally downloaded FASTQ or FASTA in the first command. `seqtk` is needed on `PATH` for FASTQ conversion and `nhmmer` from HMMER 3.4 is needed for the second command. The wrapper uses the TTAGGG motif, moving-average window 50, median window 501 and cutoff 0.35. Its TSV includes the original sequences for extraction. The extraction command excludes non-telomeric reads and reads under 1,000 nt, and requires a telomere length of at least 5 nt when a length field is supplied.

The bundled Dfam profile is `DF000001137.4` with 2,110 model positions and HMMER header checksum `2730093366`. The extraction command checks the profile metadata, uses both reporting and inclusion thresholds of `1e-5`, extracts the strand-adjusted hit envelope and writes `tar1_blocks.fa`, `tar1_hits.tsv` and `tar1_nhmmer.tblout`. Use `--eligible-fasta` to start from reads already passing the screen. Use `--tblout` to reuse a matching nhmmer result. See the [TelSize instructions](https://github.com/ktan8/teltools/blob/26b66f80eb6ab6db914b477347667f6fc46e1028/telsize/README.md) and [Dfam model](https://dfam.org/family/DF000001137).

## Reference versions for the assembly analyses

Download the following exact assemblies. Use the name in the first column as the `--dataset` value when preparing 500-kb chromosome and contig ends.

| Dataset name | Published reference |
| --- | --- |
| `chm13v2.0` | [CHM13 v2.0, GCA_009914755.4](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_009914755.4/) |
| `hg002_maternal` | [HG002 v1.1 maternal, GCA_018852615.3](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_018852615.3/) |
| `hg002_paternal` | [HG002 v1.1 paternal, GCA_018852605.3](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_018852605.3/) |
| `H9_hap1` | [H9 hap1, GCA_054883195.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_054883195.1/) |
| `H9_hap2` | [H9 hap2, GCA_054883265.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_054883265.1/) |
| `BJ_hap1` | [BJ hap1, GCA_056321145.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_056321145.1/) |
| `BJ_hap2` | [BJ hap2, GCA_056321375.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_056321375.1/) |
| `IMR90_hap1` | [IMR90 hap1, GCA_056321105.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_056321105.1/) |
| `IMR90_hap2` | [IMR90 hap2, GCA_056321115.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_056321115.1/) |
| `HG008_tumor_combined` | [GIAB HG008-T v3.2 combined FASTA](https://nist-giab.s3.us-east-1.amazonaws.com/giab_tumor-normal/analysis/HG008/NIST_asm_dev/HG008T_v3.2/HG008T_v3.2.fasta.gz) |
| `HG008_normal_combined` | [GIAB HG008-N v6.3 combined FASTA](https://nist-giab.s3.us-east-1.amazonaws.com/giab_tumor-normal/analysis/HG008/NIST_asm_dev/HG008N_v6.3/HG008N_v6.3.fasta.gz) |

For the GenBank assemblies, download the genomic FASTA and, when using accession-only headers, the NCBI `*_assembly_report.txt` from the assembly FTP directory. For CHM13, HG002 and H9, supply `--assembly-report` to normalize assembled-molecule accessions to `chr1`–`chr22`, `chrX` and `chrY`. FASTA files with those chromosome identifiers can be used directly. For BJ, IMR90 and HG008, preserve the original GenBank or GIAB identifiers, including the HG008 haplotype tags. The combined HG008 FASTAs already contain the tags.

```bash
python -m tar1_reproduction.assembly_inputs ends refs/H9_hap1.fna.gz \
  --dataset H9_hap1 --assembly-report refs/H9_hap1_assembly_report.txt \
  --output-dir build/ends

python -m tar1_reproduction.assembly_inputs ends refs/HG008N_v6.3.fasta.gz \
  --dataset HG008_normal_combined --output-dir build/ends
```

Repeat for each row. The extractor writes `<dataset>_500kb.fa` and `<dataset>_end_manifest.tsv`. Both ends are initially written in reference orientation. Original, ungrouped HG008 inputs retain 70 tumor and 98 normal ends. Six normal ends lack chromosome assignments and remain in the audit without an assigned panel.

## Replay grouped targets for the archived block IDs

The repository includes `src/tar1_reproduction/data/assembly_record_mapping.tsv`, a sanitized record of the study's accepted endpoint assignments and the excluded anonymous HG008 ends. Replaying the assignments preserves the grouped IDs found in the archive. This step checks recorded sequence hashes and writes `<dataset>_chromosome_500kb.fa` files plus `record_mapping.tsv`.

```bash
python -m tar1_reproduction.assembly_inputs group \
  --ends-dir build/ends \
  --mapping src/tar1_reproduction/data/assembly_record_mapping.tsv \
  --output-dir build/grouped_ends
```

Grouping maps the two combined HG008 files to four haplotype-specific files. The grouped normal FASTAs contain the 92 assigned ends. They have no grouped record for the six anonymous ends.

## Reproduce Figure 1 data panels and Supplementary Figure S1

The assembly workflow starts from the full terminal 500-kb records because the archive contains only the extracted HMM hits. It validates each block against its reference-aligned source interval, merges hits separated by up to 300 bp and selects the closest merged interval of at least 1 kb. Right ends are reverse-complemented before reporting positions. The scalograms use the terminal 30 kb with the strand-oriented TAR1 span and motif islands overlaid.

Use the ungrouped endpoints for the study's full endpoint inventory. For HG008, the paper workflow used one combined block FASTA per specimen. If those two intermediate files are available, put each `tar1_blocks.fa` in `HG008_tumor_combined_500kb/` or `HG008_normal_combined_500kb/` under `--blocks-dir`. Otherwise supply the bundled `--hmm` to regenerate calls for the combined end FASTAs. With the deposit and no `--hmm`, the available haplotype block FASTAs annotate the compatible grouped records, while the anonymous ends have no corresponding deposited block records.

```bash
python -m tar1_reproduction.assembly_wavelet \
  --ends-dir build/ends \
  --blocks-dir tar1_archive/assemblies \
  --hmm src/tar1_reproduction/data/TAR1_DF000001137.4.hmm \
  --out-dir results/assembly
```

For a shorter run add `--assembly hg002_maternal --arm 7q --arm 2q`. Use `--numeric-only` for the interval, alignment and motif-island tables without rendering or the positional wavelet transform. The generated Figure 1 PDF contains the quantitative panels based on HG002 maternal 7q and 2q. The study-design diagram is a manuscript illustration. The Figure S1 PDF groups the eligible scalograms by chromosome arm and assembly haplotype.

The full numeric check on the archived original endpoints and block files recovered 34 complete maternal and 32 paternal autosomal TAR1 intervals, with 31 shared arms. Median HG002 identity was 91.576% across all alignment columns and 99.772% across paired nucleotides. Sixteen autosomal arms had complete intervals across the nine compared assemblies, and 13 differed by at most two islands. The 7q interval spanned `[2114, 3563)` and the two HG002 island comparisons reproduced the 174-bp and 377-bp paternal gains.
