"""Donor-paired fibroblast/iPSC architecture analysis (Fig. 5G–L, Table S8)."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

from .paired import FEATURE_LABELS, summarize_sample


# Supplementary Table S12, in the order donor, age, fibroblast, iPSC.
DONOR_PAIRS = {
    "Bonito": (
        ("iPSCORE_7_5", 25, "SRR26842274", "SRR26842330"),
        ("3449", 73, "SRR26854880", "SRR26854890"),
        ("3342", 78, "SRR26854883", "SRR26854891"),
        ("3551", 82, "SRR26854879", "SRR26854889"),
        ("27", 86, "SRR26854894", "SRR26854892"),
        ("40", 94, "SRR26854878", "SRR26854888"),
    ),
    "Dorado": (
        ("iPSCORE_7_5", 25, "SRR26842308", "SRR26842287"),
        ("3449", 73, "SRR26842312", "SRR26842290"),
        ("3342", 78, "SRR26842314", "SRR26842291"),
        ("3551", 82, "SRR26842311", "SRR26842289"),
        ("27", 86, "SRR26842315", "SRR26842292"),
        ("40", 94, "SRR26842310", "SRR26842288"),
    ),
}
STATES = ("fibroblast", "iPSC")
FIGURE_FEATURES = (
    "architecture_total_bp_mean",
    "architecture_longest_island_bp_mean",
    "architecture_mean_island_bp_mean",
    "architecture_n_islands_mean",
    "architecture_fragmentation_index_mean",
    "architecture_compactness_index_mean",
)


def paired_values(samples: pd.DataFrame, feature: str) -> pd.DataFrame:
    return (
        samples.pivot(index=["donor_id", "age"], columns="state", values=feature)
        .reindex(columns=STATES)
        .replace([np.inf, -np.inf], np.nan)
        .dropna()
        .sort_index(level="age")
    )


def paired_results(samples: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for feature in FEATURE_LABELS:
        paired = paired_values(samples, feature)
        delta = paired["iPSC"] - paired["fibroblast"]
        n = len(paired)
        p_value = np.nan
        if n >= 2:
            p_value = 1.0 if delta.eq(0.0).all() else wilcoxon(
                paired["iPSC"], paired["fibroblast"], alternative="two-sided"
            ).pvalue
        sd = delta.std(ddof=1)
        rows.append(
            {
                "feature": feature,
                "n_pairs": n,
                "fibroblast_mean": paired["fibroblast"].mean(),
                "iPSC_mean": paired["iPSC"].mean(),
                "mean_delta": delta.mean(),
                "median_delta": delta.median(),
                "paired_dz": delta.mean() / sd if np.isfinite(sd) and sd > 0 else np.nan,
                "wilcoxon_p": p_value,
                "n_increased": int(delta.gt(0).sum()),
                "n_decreased": int(delta.lt(0).sum()),
                "n_unchanged": int(delta.eq(0).sum()),
            }
        )
    return pd.DataFrame(rows)


def plot_pairs(samples: pd.DataFrame, results: pd.DataFrame, output: Path):
    selected = []
    for caller in DONOR_PAIRS:
        table = results.loc[results["basecaller"].eq(caller)].set_index("feature")
        selected.extend(
            (caller, feature, table.loc[feature])
            for feature in FIGURE_FEATURES
            if table.loc[feature, "wilcoxon_p"] < 0.05
        )
    ncols = min(3, max(len(selected), 1))
    nrows = max(1, (len(selected) + ncols - 1) // ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(3.3 * ncols, 3.2 * nrows),
                             squeeze=False, layout="constrained")
    for axis, (caller, feature, row) in zip(axes.flat, selected):
        cohort = samples.loc[samples["basecaller"].eq(caller)]
        paired = paired_values(cohort, feature)
        first = paired["fibroblast"].to_numpy()
        second = paired["iPSC"].to_numpy()
        offsets = np.linspace(-0.045, 0.045, len(paired))
        for offset, left, right in zip(offsets, first, second):
            axis.plot([offset, 1 + offset], [left, right], color="#A9A9A9", alpha=0.8, zorder=1)
        axis.scatter(offsets, first, color="#4C78A8", edgecolors="white", zorder=3)
        axis.scatter(1 + offsets, second, color="#E45756", edgecolors="white", zorder=3)
        axis.hlines(first.mean(), -.13, .13, color="black", linewidth=2)
        axis.hlines(second.mean(), .87, 1.13, color="black", linewidth=2)
        axis.set_xticks([0, 1], ["Fibroblast", "iPSC"])
        axis.set_xlim(-.28, 1.28)
        axis.set_title(f"{caller}\n{FEATURE_LABELS[feature]}")
        axis.yaxis.set_major_locator(MaxNLocator(4))
        low, high = axis.get_ylim()
        axis.set_ylim(low, high + .25 * (high - low))
        axis.text(
            .03, .97, f"Wilcoxon p = {row.wilcoxon_p:.3g}\nPaired $d_z$ = {row.paired_dz:.2f}",
            transform=axis.transAxes, va="top", fontsize=8,
        )
    for axis in list(axes.flat)[len(selected):]:
        axis.set_axis_off()
    if not selected:
        axes[0, 0].text(.5, .5, "No nominal Wilcoxon p < 0.05", ha="center")
    for suffix in ("pdf", "png"):
        fig.savefig(output / f"figure_5g_l_reprogramming.{suffix}", dpi=300)
    plt.close(fig)


def run(blocks: Path, output: Path):
    """Analyze six complete donor pairs independently for each basecaller."""
    output.mkdir(parents=True, exist_ok=True)
    sample_frames = []
    result_frames = []
    for caller, pairs in DONOR_PAIRS.items():
        records = []
        for donor_id, age, fibroblast, ipsc in pairs:
            for state, sample in zip(STATES, (fibroblast, ipsc)):
                print(f"{caller} {sample}", flush=True)
                records.append(
                    {"basecaller": caller, "donor_id": donor_id, "age": age, "state": state,
                     **summarize_sample(blocks, sample)}
                )
        samples = pd.DataFrame(records)
        sample_frames.append(samples)
        result_frames.append(paired_results(samples).assign(basecaller=caller))
    samples = pd.concat(sample_frames, ignore_index=True)
    results = pd.concat(result_frames, ignore_index=True)
    samples.to_csv(output / "reprogramming_architecture_per_sample.csv", index=False)
    results.to_csv(output / "reprogramming_paired_architecture_results.csv", index=False)
    plot_pairs(samples, results, output)
    return samples, results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--blocks", type=Path, required=True,
                        help="Unpacked TAR1 block archive root containing Schmidt/")
    parser.add_argument("--out", "--output", dest="output", required=True, type=Path,
                        help="Directory for CSVs and figures")
    args = parser.parse_args()
    run(args.blocks, args.output)


if __name__ == "__main__":
    main()
