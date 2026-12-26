# Analysis checks

The [workflow table](../README.md#reproduce-the-read-based-analyses) maps the manuscript figures and tables to their Python modules. Use the checks below after running the workflows on the full inputs.

- The blood cohort is 131 donors, including 18 cord-blood samples. The primary age contrast uses 96 younger and 35 older donors. The cancer cohort uses 17 equally weighted run means aggregated into ten cell lines.
- Figure 2 retains literal ambiguous bases during window matching. The read-based wavelet workflow excludes blocks with non-ACGT bases and blocks shorter than 490 nt. The Figure 5 workflows remove non-ACGT characters from each record before motif matching.
- Architecture tables retain zero island count and zero total island length for blocks without islands. Length, gap and ratio measures remain missing when undefined.
- Look for 16 primary architecture comparisons spanning two BH families of eight, 35 wavelet contrasts, 24 wavelet–architecture associations and 53 cancer phenotype comparisons. The two Figure 5 results each contain 16 rows, one per architecture measure and basecaller.
- Figure 3 recomputes the reference peaks. Within scales 200–350, the Figure 3 reference peaks for V2–V4 are 301, 251 and 200, respectively.
- The Figure 5 workflows use the shared Table S13 prototypes in `motif_prototypes.csv`, including the 48-nt empirical 29-like prototype.

See the [assembly input guide](preprocessing.md) for the Figure 1 and Supplementary Figure S1 checks.
