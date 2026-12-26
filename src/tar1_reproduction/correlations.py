"""Cancer-cell-line phenotype associations (Fig. 4, Tables S5–S6)."""

import argparse
from io import StringIO
from pathlib import Path
import re

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

from .paired import FEATURE_LABELS


# Schmidt et al., https://doi.org/10.1038/s41467-024-48917-7, Supplementary Table 6b.
# This is the manuscript analysis table from notebook 2; the corrected upper quartile
# for SRR26854884 (9,606 bp) is already applied.
TELOMERE_TABLE = """Run_ID,Sample_Name,Matched_Flow_Cell_ID,Lower_quartile_bp,Upper_quartile_bp,Percent_telomeres_lt_1kb,Mean_bp,Median_bp
SRR26842273,G-292,FAT60863,2320,8351,10.23,6202,4720
SRR26842320,SK-N-F1,FAV34018,2141,8529,8.65,6750,4311
SRR26842322,SK-N-AS,FAV35348,3805,6548,0.94,5246,5118
SRR26842324,SK-LU-1,FAV35378,595,3055,38.48,2268,1435
SRR26842325,SK-LU-1,FAV21836,490,2796,43.32,2035,1218
SRR26842326,SK-LU-1,FAU08605,556,2619,41.54,2072,1333
SRR26842329,Saos-2,FAV92737,1673,5268,13.40,3945,3101
SRR26842343,HT-29,FAU93874,3979,7719,1.23,6040,5733
SRR26842344,HT-1080,FAV27627,2582,3974,1.01,3357,3240
SRR26842345,HOS,FAV28723,2098,3328,2.11,2755,2663
SRR26854876,G-292,FAW29984,2278,8393,10.48,6189,4669
SRR26854882,U2-OS,FAW19540,2253,11466,10.62,8505,5395
SRR26854884,U2-OS,FAV89509,2009,9606,11.93,7090,4722
SRR26854885,SK-N-AS,FAW30055,3766,6493,1.19,5198,5074
SRR26854886,SK-LU-1,FAW30048,619,2800,37.79,2302,1434
SRR26854887,Saos-2,FAW30039,1689,5286,12.83,3958,3109
SRR26854895,Calu-3,FAW31323,1019,1866,23.84,1522,1406
"""

# Sanger Cell Model Passports, growth_rate_20220907.csv and Supplementary Table S10.
GROWTH_TABLE = """Sample_Name,Model_ID,Doubling_Time
Calu-3,SIDM00922,105.83
G-292,SIDM00858,102.19
HOS,SIDM00806,41.06
HT-1080,SIDM00828,78.31
HT-29,SIDM00136,28.35
SK-LU-1,SIDM01108,98.21
SK-N-AS,SIDM01101,46.57
Saos-2,SIDM01084,99.13
U2-OS,SIDM01191,71.88
SK-N-F1,SIDM01099,97.22
"""

TELOMERE_LABELS = {
    "Lower_quartile_bp": "Telomere length lower quartile (bp)",
    "Upper_quartile_bp": "Telomere length upper quartile (bp)",
    "Percent_telomeres_lt_1kb": "Telomeres <1 kb (%)",
    "Mean_bp": "Mean telomere length (bp)",
    "Median_bp": "Median telomere length (bp)",
}
LABELS = {**FEATURE_LABELS, **TELOMERE_LABELS, "Doubling_Time": "Doubling time (hours)"}
RUN_PATTERN = re.compile(r"(?<![A-Za-z0-9])SRR[0-9]+(?![A-Za-z0-9])")
ARCHITECTURE_FILENAME = "tar1_all_monomer_architecture_per_sample_SRR.csv"


def read_source_tables(phenotypes=None, growth=None):
    standard_telomeres = pd.read_csv(StringIO(TELOMERE_TABLE))
    standard_growth = pd.read_csv(StringIO(GROWTH_TABLE))
    telomeres = pd.read_csv(phenotypes) if phenotypes is not None else standard_telomeres.copy()
    doubling = pd.read_csv(growth) if growth is not None else standard_growth.copy()
    for table, expected, keys, measurements in (
        (telomeres, standard_telomeres, ["Run_ID", "Sample_Name", "Matched_Flow_Cell_ID"],
         list(TELOMERE_LABELS)),
        (doubling, standard_growth, ["Sample_Name", "Model_ID"], ["Doubling_Time"]),
    ):
        missing = sorted(set(keys + measurements) - set(table.columns))
        if missing:
            raise ValueError(f"Missing source table columns: {', '.join(missing)}")
        observed = set(table[keys].itertuples(index=False, name=None))
        required = set(expected[keys].itertuples(index=False, name=None))
        if observed != required or len(table) != len(required):
            raise ValueError(f"Expected the published unique {', '.join(keys)} mappings")
        for key in measurements:
            table[key] = pd.to_numeric(table[key], errors="raise")
            if not np.isfinite(table[key]).all():
                raise ValueError(f"Missing or nonfinite values for {key}")
    return telomeres, doubling


def merge_runs(architecture: Path, telomeres: pd.DataFrame, blocks=None):
    df = pd.read_csv(architecture)
    required = {"sample", *FEATURE_LABELS}
    if not required.issubset(df):
        raise ValueError(f"{architecture} is missing columns: {sorted(required - set(df))}")
    expected_runs = set(telomeres["Run_ID"])

    def run_id(label):
        matching_runs = set(RUN_PATTERN.findall(str(label))) & expected_runs
        if len(matching_runs) > 1:
            raise ValueError(f"Ambiguous cancer-run label in architecture table: {label!r}")
        return next(iter(matching_runs), None)

    df["Run_ID"] = df["sample"].map(run_id)
    selected = df.loc[df["Run_ID"].notna(), ["Run_ID", "sample", *FEATURE_LABELS]].copy()
    missing = sorted(expected_runs - set(selected["Run_ID"]))
    if missing:
        raise ValueError(f"Expected 17 cancer runs. Missing: {', '.join(missing)}")
    for column in FEATURE_LABELS:
        selected[column] = pd.to_numeric(selected[column], errors="raise")
    if blocks is not None:
        for accession in sorted(expected_runs):
            path = blocks / "Schmidt" / accession / "tar1_blocks.fa"
            if not path.is_file() or path.stat().st_size == 0:
                raise FileNotFoundError(f"Missing or empty analysis FASTA: {path}")
    return telomeres.merge(selected, on="Run_ID", validate="one_to_one")


def correlations(cell_lines: pd.DataFrame):
    test_pairs = [
        (feature, phenotype)
        for feature in FEATURE_LABELS
        for phenotype in (*TELOMERE_LABELS, "Doubling_Time")
    ]
    test_pairs.extend((phenotype, "Doubling_Time") for phenotype in TELOMERE_LABELS)
    rows = []
    for feature, phenotype in test_pairs:
        pair = cell_lines[[feature, phenotype]].dropna()
        pearson_r = pearson_p = spearman_rho = spearman_p = np.nan
        if len(pair) >= 3 and pair[feature].nunique() >= 2 and pair[phenotype].nunique() >= 2:
            pearson_r, pearson_p = stats.pearsonr(pair[feature], pair[phenotype])
            spearman_rho, spearman_p = stats.spearmanr(pair[feature], pair[phenotype])
        rows.append(
            {"feature": feature, "phenotype": phenotype, "N": len(pair),
             "Pearson_R": pearson_r, "Pearson_P": pearson_p,
             "Spearman_Rho": spearman_rho, "Spearman_P": spearman_p}
        )
    return pd.DataFrame(rows)


def plot_associations(cell_lines, tests, output, panel):
    selected = tests.loc[tests["Spearman_P"].lt(0.05)].sort_values(
        ["Spearman_P", "feature", "phenotype"]
    )
    selected.to_csv(output / f"figure_4{panel}_plotted_pairs.csv", index=False)
    cols = min(3, max(1, len(selected)))
    rows = max(1, (len(selected) + cols - 1) // cols)
    fig, axes = plt.subplots(rows, cols, figsize=(3.8 * cols, 3.3 * rows),
                             squeeze=False, layout="constrained")
    for axis, result in zip(axes.flat, selected.itertuples(index=False)):
        x_name, y_name = result.feature, result.phenotype
        values = cell_lines[["Sample_Name", x_name, y_name]].dropna()
        x, y = values[x_name], values[y_name]
        axis.scatter(x, y, color="#4C78A8", edgecolors="white", zorder=3)
        line_x = np.linspace(x.min(), x.max(), 100)
        axis.plot(line_x, np.polyval(np.polyfit(x, y, 1), line_x),
                  linestyle="--", color="#555555")
        for name, x_i, y_i in zip(values["Sample_Name"], x, y):
            axis.annotate(name, (x_i, y_i), xytext=(4, 3), textcoords="offset points", fontsize=7)
        axis.set_xlabel(LABELS[x_name])
        axis.set_ylabel(LABELS[y_name])
        axis.set_title(f"Spearman ρ = {result.Spearman_Rho:.2f}, p = {result.Spearman_P:.3g}", fontsize=9)
        axis.margins(x=.15, y=.15)
    for axis in list(axes.flat)[len(selected):]:
        axis.set_axis_off()
    if selected.empty:
        axes[0, 0].text(.5, .5, "No nominal Spearman p < 0.05", ha="center")
    for extension in ("pdf", "png"):
        fig.savefig(output / f"figure_4{panel}_cancer_associations.{extension}", dpi=300)
    plt.close(fig)


def run(architecture: Path, output: Path, phenotypes=None, growth=None, blocks=None):
    """Preserve equal weighting of runs within cell lines and the 53 original comparisons."""
    telomeres, doubling = read_source_tables(phenotypes, growth)
    merged = merge_runs(architecture, telomeres, blocks)
    metrics = [*FEATURE_LABELS, *TELOMERE_LABELS]
    merged[metrics] = merged[metrics].replace([np.inf, -np.inf], np.nan)
    mean_metrics = merged.groupby("Sample_Name", as_index=False)[metrics].mean()
    cell_lines = mean_metrics.merge(
        doubling[["Sample_Name", "Model_ID", "Doubling_Time"]], on="Sample_Name",
        validate="one_to_one",
    )
    tests = correlations(cell_lines)
    output.mkdir(parents=True, exist_ok=True)
    telomeres.to_csv(output / "cancer_telomere_source_table.csv", index=False)
    doubling.to_csv(output / "cancer_growth_source_table.csv", index=False)
    merged.to_csv(output / "cancer_run_level_means.csv", index=False)
    merged.groupby("Sample_Name")[metrics].count().to_csv(output / "cancer_valid_run_counts.csv")
    cell_lines.to_csv(output / "cancer_cell_line_means.csv", index=False)
    tests.to_csv(output / "cancer_phenotype_correlations.csv", index=False)
    for panel, comparison in (("a", tests["phenotype"].isin(TELOMERE_LABELS)),
                              ("b", tests["phenotype"].eq("Doubling_Time"))):
        plot_associations(cell_lines, tests.loc[comparison], output, panel)
    return cell_lines, tests


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--architecture", type=Path, help="Per-run Schmidt architecture CSV")
    group.add_argument("--architecture-dir", type=Path, help="Output directory of the architecture stage")
    parser.add_argument("--out", "--output", dest="output", required=True, type=Path,
                        help="Directory for CSVs and figures")
    parser.add_argument("--phenotypes", type=Path, help="Optional CSV with the bundled Schmidt table schema")
    parser.add_argument("--growth", type=Path, help="Optional CSV with the bundled Sanger table schema")
    parser.add_argument("--blocks", type=Path, help="Optionally verify Schmidt TAR1 FASTAs in the archive root")
    args = parser.parse_args()
    architecture = args.architecture or args.architecture_dir / ARCHITECTURE_FILENAME
    run(architecture, args.output, args.phenotypes, args.growth, args.blocks)


if __name__ == "__main__":
    main()
