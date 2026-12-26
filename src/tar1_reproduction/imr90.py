"""IMR90 E6/E7 serial-culture architecture and trend analyses (Fig. 5A–F, Table S7)."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd
from scipy.stats import linregress, pearsonr, spearmanr

from .paired import FEATURE_LABELS, summarize_sample


# Supplementary Table S11. Each column is a basecall of the same sample.
SERIAL_SAMPLES = (
    (66.2, "SRR26842341", "SRR26842298"),
    (68.7, "SRR26842340", "SRR26842297"),
    (71.4, "SRR26842339", "SRR26842296"),
    (85.0, "SRR26854875", "SRR26842295"),
    (96.0, "SRR26854893", "SRR26842293"),
    (106.1, "SRR26842342", "SRR26842299"),
)
BASECALLERS = ("Bonito", "Dorado")
PD = "population_doubling"


def trend_metrics(samples: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for feature in FEATURE_LABELS:
        pair = samples[[PD, feature]].replace([np.inf, -np.inf], np.nan).dropna()
        x, y = pair[PD], pair[feature]
        n = len(pair)
        rho = spearman_p = pearson_r = pearson_p = np.nan
        slope = slope_p = r_squared = np.nan
        if n >= 4 and x.nunique() >= 2 and y.nunique() >= 2:
            rho, spearman_p = spearmanr(x, y)
            pearson_r, pearson_p = pearsonr(x, y)
        if n >= 3 and x.nunique() >= 2:
            regression = linregress(x, y)
            slope, slope_p, r_squared = regression.slope, regression.pvalue, regression.rvalue**2
        rows.append(
            {
                "feature": feature,
                "n_samples": n,
                "spearman_rho_vs_PD": rho,
                "spearman_p": spearman_p,
                "pearson_r_vs_PD": pearson_r,
                "pearson_p": pearson_p,
                "linear_slope_per_PD": slope,
                "linear_slope_p": slope_p,
                "linear_r_squared": r_squared,
            }
        )
    return pd.DataFrame(rows)


def plot_trends(samples: pd.DataFrame, trends: pd.DataFrame, output: Path):
    selected = trends.loc[trends["spearman_p"].lt(0.05)]
    fig, axes = plt.subplots(
        1, max(len(selected), 1),
        figsize=(3.2 * max(len(selected), 1), 3.0),
        squeeze=False, layout="constrained",
    )
    if selected.empty:
        axes[0, 0].set_axis_off()
        axes[0, 0].text(0.5, 0.5, "No nominal Spearman p < 0.05", ha="center")
    for axis, row in zip(axes.flat, selected.itertuples(index=False)):
        panel = samples.loc[samples["basecaller"].eq(row.basecaller), [PD, row.feature]].dropna()
        axis.scatter(panel[PD], panel[row.feature], s=40, color="#4C78A8", zorder=3)
        grid = np.linspace(panel[PD].min(), panel[PD].max(), 100)
        axis.plot(grid, np.polyval(np.polyfit(panel[PD], panel[row.feature], 1), grid),
                  color="#4C78A8", linestyle="--")
        axis.set_title(f"{row.basecaller}\n{FEATURE_LABELS[row.feature]}")
        axis.set_xlabel("Cumulative population doublings")
        axis.yaxis.set_major_locator(MaxNLocator(4))
        axis.text(
            0.03, 0.97, f"Spearman ρ = {row.spearman_rho_vs_PD:.2f}\np = {row.spearman_p:.3g}",
            transform=axis.transAxes, va="top", fontsize=8,
        )
    for suffix in ("pdf", "png"):
        fig.savefig(output / f"figure_5a_f_imr90.{suffix}", dpi=300)
    plt.close(fig)


def run(blocks: Path, output: Path):
    """Run the reported analysis, with each basecaller analyzed separately."""
    output.mkdir(parents=True, exist_ok=True)
    sample_frames = []
    trend_frames = []
    for column, caller in enumerate(BASECALLERS, start=1):
        records = []
        for sample_row in SERIAL_SAMPLES:
            sample = sample_row[column]
            print(f"{caller} {sample}", flush=True)
            records.append({"basecaller": caller, PD: sample_row[0], **summarize_sample(blocks, sample)})
        samples = pd.DataFrame(records)
        trends = trend_metrics(samples).assign(basecaller=caller)
        sample_frames.append(samples)
        trend_frames.append(trends)
    samples = pd.concat(sample_frames, ignore_index=True)
    trends = pd.concat(trend_frames, ignore_index=True)
    samples.to_csv(output / "imr90_architecture_per_sample.csv", index=False)
    trends.to_csv(output / "imr90_architecture_PD_trends.csv", index=False)
    plot_trends(samples, trends, output)
    return samples, trends


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--blocks", required=True, type=Path,
                        help="Unpacked TAR1 block archive root containing Schmidt/")
    parser.add_argument("--out", "--output", dest="output", required=True, type=Path,
                        help="Directory for CSVs and figures")
    args = parser.parse_args()
    run(args.blocks, args.output)


if __name__ == "__main__":
    main()
