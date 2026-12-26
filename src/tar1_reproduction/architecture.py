"""Motif-island architecture for the blood and cancer cohorts (Fig. 2, S1)."""

import argparse
from itertools import islice
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

from .cohort import require_samples
from .core import fasta_records, motif_islands

METRICS = {
    "fragmentation_index": "Fragmentation index",
    "compactness_index": "Compactness",
    "n_islands": "Island count",
    "total_bp": "Total island length (bp)",
    "longest_island_bp": "Longest island (bp)",
    "mean_island_bp": "Mean island length (bp)",
    "gap_mean_bp": "Mean gap length (bp)",
    "gap_max_bp": "Maximum gap length (bp)",
}
FEATURES = {f"architecture_{key}_mean": label for key, label in METRICS.items()}
PRIMARY_GROUPS = ("Young", "Old", "Cancer")
PRIMARY_TESTS = (("Young", "Old"), ("Old", "Cancer"))
SENSITIVITY_GROUPS = ("Cord", "Young", "Old", "Cancer")
SENSITIVITY_TESTS = (("Cord", "Young"), *PRIMARY_TESTS)
COLORS = {"Cord": "#B279A2", "Young": "#4C78A8", "Old": "#72B7B2", "Cancer": "#B7B7B7"}
CANCER_MARKERS = {"ALT+": ("^", "#F58518"), "TERT+": ("s", "#E45756")}


def metrics_for_islands(islands):
    lengths = [end - start for start, end in islands]
    gaps = [right[0] - left[1] for left, right in zip(islands, islands[1:])]
    total = sum(lengths)
    longest = max(lengths, default=np.nan)
    return {
        "fragmentation_index": len(islands) * 100 / total if total else np.nan,
        "compactness_index": longest / total if total else np.nan,
        "n_islands": len(islands),
        "total_bp": total,
        "longest_island_bp": longest,
        "mean_island_bp": total / len(islands) if islands else np.nan,
        "gap_mean_bp": float(np.mean(gaps)) if gaps else np.nan,
        "gap_max_bp": max(gaps, default=np.nan),
    }


def summarize_sample(sample, block_root, limit):
    entries = fasta_records(sample.fasta(block_root))
    entries = islice(entries, limit) if limit else entries
    metrics = []
    headers = set()
    for header, sequence in entries:
        if not sequence:
            raise ValueError(f"Empty sequence in {sample.sample}: {header}")
        headers.add(header)
        _, islands = motif_islands(sequence)
        metrics.append(metrics_for_islands(islands))
    if not metrics:
        raise ValueError(f"{sample.sample} contains no FASTA records.")
    table = pd.DataFrame(metrics)
    summary = {
        "dataset": sample.dataset, "sample": sample.sample,
        "n_reads": len(headers), "n_records": len(metrics),
    }
    for key in METRICS:
        summary[f"architecture_{key}_mean"] = table[key].mean()
        summary[f"architecture_{key}_median"] = table[key].median() if table[key].notna().any() else np.nan
    summary.update(age=sample.age, group=sample.group, cell_line=sample.cell_line, subtype=sample.tmm)
    return summary, table


def group_values(units, group, feature):
    values = units.loc[units["group"].eq(group), feature].to_numpy(dtype=float)
    return values[np.isfinite(values)]


def bh(p_values):
    values = np.asarray(p_values)
    adjusted = np.full(values.shape, np.nan, dtype=float)
    valid = np.flatnonzero(np.isfinite(values))
    order = valid[np.argsort(values[valid])]
    family = values[order] * len(values) / np.arange(1, len(order) + 1)
    adjusted[order] = np.minimum.accumulate(family[::-1])[::-1].clip(0, 1)
    return adjusted


def significance(p):
    if not np.isfinite(p):
        return "NA"
    for threshold, label in ((0.0001, "****"), (0.001, "***"), (0.01, "**"), (0.05, "*")):
        if p < threshold:
            return label
    return "ns"


def group_tests(units, comparisons):
    rows = []
    for group_1, group_2 in comparisons:
        family = []
        for feature in FEATURES:
            first = group_values(units, group_1, feature)
            second = group_values(units, group_2, feature)
            result = mannwhitneyu(first, second, alternative="two-sided", method="auto") if len(first) and len(second) else None
            family.append({
                "feature": feature, "group_1": group_1, "group_2": group_2,
                "n_group_1": len(first), "n_group_2": len(second),
                "U_group_1": result.statistic if result else np.nan,
                "p_value": result.pvalue if result else np.nan,
                "median_group_1": np.median(first) if len(first) else np.nan,
                "median_group_2": np.median(second) if len(second) else np.nan,
            })
        for row, q in zip(family, bh([row["p_value"] for row in family])):
            row.update(fdr_q=q, significance=significance(q))
        rows.extend(family)
    return pd.DataFrame(rows)


def architecture_figure(units, tests, groups, outfile):
    rng = np.random.default_rng(20260818)
    fig, axes = plt.subplots(2, 4, figsize=(14, 7), layout="constrained")
    for ax, (feature, title) in zip(axes.flat, FEATURES.items()):
        distributions = [group_values(units, group, feature) for group in groups]
        for index, (group, values) in enumerate(zip(groups, distributions)):
            if not len(values):
                continue
            if len(values) > 1 and np.ptp(values):
                violin = ax.violinplot([values], positions=[index], widths=0.8,
                                      showextrema=False)
                violin["bodies"][0].set_facecolor(COLORS[group])
            box = ax.boxplot([values], positions=[index], widths=0.33, manage_ticks=False,
                             showfliers=False, patch_artist=True)
            box["boxes"][0].set_facecolor(COLORS[group])
            box["boxes"][0].set_alpha(0.45)
            if group == "Cancer":
                for subtype, (marker, color) in CANCER_MARKERS.items():
                    points = group_values(units.loc[units["subtype"].eq(subtype)], group, feature)
                    ax.scatter(index + rng.uniform(-0.12, 0.12, len(points)), points, s=16,
                               marker=marker, color=color, zorder=3, label=subtype)
            else:
                ax.scatter(index + rng.uniform(-0.13, 0.13, len(values)), values, s=9,
                           color=COLORS[group], alpha=0.75, zorder=3)
        values = np.concatenate(distributions)
        if len(values):
            ceiling, floor = float(max(values)), float(min(values))
            span = max(ceiling - floor, 0.1 * abs(ceiling), 1e-12)
            for height, row in enumerate(tests.loc[tests["feature"].eq(feature)].itertuples(), 1):
                left, right = groups.index(row.group_1), groups.index(row.group_2)
                y = ceiling + (0.10 + 0.13 * (height - 1)) * span
                rise = 0.025 * span
                ax.plot([left, left, right, right], [y, y + rise, y + rise, y], c="#444444", lw=0.8)
                ax.text((left + right) / 2, y + rise, row.significance, ha="center", va="bottom")
            ax.set_ylim(floor - 0.08 * span, ceiling + 0.52 * span)
        ax.set_title(title)
        ax.set_xticks(range(len(groups)), [f"{group}\n(n={len(values)})"
                                         for group, values in zip(groups, distributions)])
        ax.spines[["top", "right"]].set_visible(False)
    axes.flat[0].legend(loc="upper left", frameon=False, fontsize="small")
    for suffix in (".pdf", ".png"):
        fig.savefig(outfile.with_suffix(suffix), dpi=300)
    plt.close(fig)


def run(block_root, out, smoke=False):
    samples = require_samples(block_root, smoke)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    summaries, island_fractions = [], []
    for sample in samples:
        row, metrics = summarize_sample(sample, block_root, limit=6 if smoke else None)
        summaries.append(row)
        if sample.dataset == "JH":
            island_lengths = metrics.loc[metrics["n_islands"].gt(0), "mean_island_bp"]
            island_fractions.append({
                "sample": sample.sample, "group": sample.group, "n_blocks": len(metrics),
                "n_island_blocks": len(island_lengths),
                "fraction_mean_island_lt100": island_lengths.lt(100).mean(),
                "fraction_mean_island_ge300": island_lengths.ge(300).mean(),
                "fraction_no_islands": metrics["n_islands"].eq(0).mean(),
            })
        print(f"{sample.dataset}/{sample.sample}: {len(metrics):,} blocks", flush=True)
    per_sample = pd.DataFrame(summaries)
    for dataset in ("JH", "SRR"):
        per_sample.loc[per_sample["dataset"].eq(dataset)].to_csv(
            out / f"tar1_all_monomer_architecture_per_sample_{dataset}.csv", index=False)
    per_sample.to_csv(out / "tar1_all_monomer_architecture_per_sample_combined.csv", index=False)

    blood = per_sample.loc[per_sample["dataset"].eq("JH")].assign(unit=lambda frame: frame["sample"])
    cancer = per_sample.loc[per_sample["dataset"].eq("SRR")].copy()
    cancer["srr"] = cancer["sample"]
    cancer["unit"] = cancer["cell_line"]
    cancer.to_csv(out / "cancer_run_to_cell_line.csv", index=False)
    cell_means = cancer.groupby(["unit", "subtype"], as_index=False)[list(FEATURES)].mean()
    cell_means["group"] = "Cancer"
    units = pd.concat([blood[["unit", "age", "group", "subtype", *FEATURES]], cell_means],
                      ignore_index=True)
    units.to_csv(out / "architecture_independent_units.csv", index=False)

    tests = group_tests(units, PRIMARY_TESTS)
    tests.to_csv(out / "architecture_group_tests.csv", index=False)
    architecture_figure(units, tests, PRIMARY_GROUPS, out / "figure_2a_architecture")

    sensitivity = units.copy()
    sensitivity.loc[sensitivity["age"].eq(0), "group"] = "Cord"
    sensitivity.to_csv(out / "architecture_units_cord_sensitivity.csv", index=False)
    sensitivity_tests = group_tests(sensitivity, SENSITIVITY_TESTS)
    sensitivity_tests.to_csv(out / "architecture_tests_cord_sensitivity.csv", index=False)
    fractions = pd.DataFrame(island_fractions)
    fractions.to_csv(out / "island_length_fractions_per_donor.csv", index=False)
    fractions.groupby("group", as_index=False)[[
        "fraction_mean_island_lt100", "fraction_mean_island_ge300", "fraction_no_islands",
    ]].mean().to_csv(out / "island_length_fractions_age_groups.csv", index=False)
    return units


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--blocks", type=Path, required=True, help="Root containing Karimian/ and Schmidt/")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--smoke", action="store_true", help="Six samples and up to six blocks per sample")
    args = parser.parse_args()
    if args.smoke and (args.out / "architecture_independent_units.csv").exists():
        raise SystemExit("Use a new output directory for the smoke run.")
    run(args.blocks, args.out, smoke=args.smoke)


if __name__ == "__main__":
    main()
