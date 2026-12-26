# Analysis map and verification

The code was curated from the two author-supplied submission notebooks and matched to the NAR manuscript and supplement. Cell numbers below are zero-based.

| Source | Retained procedure |
| --- | --- |
| Notebook 1, cells 0 and 1 | TelSize screening and nhmmer extraction of TAR1 envelopes |
| Notebook 1, cells 2–5 | SRA input preparation guidance, assembly-end extraction and replay of chromosome-end names |
| Notebook 2, cells 0 and 1 | Shared read-based island architecture and equal-weight donor/cell-line summaries, including the supplementary cord-blood split |
| Notebook 2, cell 3 | Pooled 401-scale CWT–SVD, 200–350 preferred-scale summaries and nominal group tests |
| Notebook 2, cell 4 | Cancer phenotype correlations with the ten-line and 17-run mappings |
| Notebook 2, cells 5 and 6 | Separate serial IMR90 and donor-paired reprogramming runs by basecaller |
| Assembly analysis used for the manuscript | Terminal 30-kb CWT, selected TAR1 intervals and motif islands, and descriptive cross-assembly comparisons |

Exploratory primer matching, duplicate end-extraction variants, machine-specific path searches, notebook-only inspection cells, and the obsolete wavelength-candidate note were omitted. The current wavelet reference peaks for V2–V4 are 301, 251 and 200 within 200–350, respectively.

## Scientific checks

- The blood cohort is 131 donors, including 18 cord-blood samples. The primary age contrast uses 96 younger and 35 older donors. The cancer cohort uses 17 equally weighted run means aggregated into ten cell lines.
- Figure 2 retains literal ambiguous bases during window matching. The read-based wavelet workflow rejects entire blocks with non-ACGT bases and blocks shorter than 490 nt. Figure 5 follows its source notebook, which removes non-ACGT characters from each record before scanning.
- Architecture tables retain zero island count and zero total island length for blocks without islands. Length, gap and ratio measures remain missing when undefined.
- Look for 16 primary architecture comparisons spanning two BH families of eight, 35 wavelet contrasts, 24 wavelet–architecture associations and 53 cancer phenotype comparisons. The two Figure 5 results each contain 16 rows, one per architecture measure and basecaller.
- The full Figure 3 run recomputes the reference peaks. A warning is printed if the observed peaks differ from those in the supplied manuscript. The small synthetic or smoke runs do not reproduce cohort-level estimates.
- Saved Figure 5 runs provide spot checks for the 46-nt variant used in `paired.py`. The Bonito serial mean island length association has Spearman ρ ≈ 0.885714 with nominal P ≈ 0.018845, and the Dorado association has ρ ≈ 0.942857 with P ≈ 0.004805. The Bonito and Dorado paired total island length comparisons each have P = 0.03125 in the saved analysis. These are software and input checks, not thresholds enforced by code.

The verification runs compared motif-island metrics for blood/cancer and Figure 5 against the original implementations on real TAR1 blocks. The CWT power and normalization also matched the notebook on a subset of real blocks. Using the original saved run- and sample-level summaries, the Figure 4 and Figure 5 modules reproduced the published-analysis statistical tables. The [assembly input guide](preprocessing.md) records the full assembly numeric checks. The repository was checked with the synthetic example and a small real-data run. Full read-level analyses across all cohorts were not rerun for this packaging step.
