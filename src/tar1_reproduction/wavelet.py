"""Common CWT–SVD basis and exploratory group comparisons (Fig. 3, S2–S4)."""

import argparse
from collections import Counter
import hashlib
from pathlib import Path
import re
import tempfile
import warnings

import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np
import pandas as pd
import pywt
from scipy.stats import mannwhitneyu, spearmanr

from .architecture import FEATURES, COLORS, CANCER_MARKERS, significance
from .cohort import require_samples
from .core import fasta_records

KMER_LENGTH = 20
MIN_LENGTH = 490
SCALES = np.arange(50, 451)
IN_RANGE = (SCALES >= 200) & (SCALES <= 350)
RESTRICTED = SCALES[IN_RANGE]
WAVELET = "morl"
METHOD = "fft"
MODES = (2, 3, 4)
RECONSTRUCTION_MODES = 8
SCALE_BATCH = 8
READ_BATCH = 256
BATCH_SEQUENCE_BP = 1_000_000
REFERENCE_PEAKS = {2: 301, 3: 251, 4: 200}
NON_ACGT = re.compile("[^acgt]")
METRICS = [
    feature for mode in MODES
    for feature in (f"V{mode}_abs_alignment_mean", f"V{mode}_mode_peak_window_fraction")
] + ["preferred_scale_iqr"]
COMPARISONS = (
    ("Young", "Old"), ("Old", "Cancer"), ("Old", "ALT+"),
    ("Old", "TERT+"), ("ALT+", "TERT+"),
)


def energy_profile(sequence):
    count = len(sequence) - KMER_LENGTH + 1
    counts = Counter(sequence[i:i + KMER_LENGTH] for i in range(count))
    signal = np.fromiter((counts[sequence[i:i + KMER_LENGTH]] for i in range(count)),
                         dtype=np.float64, count=count)
    power = np.empty(len(SCALES), dtype=np.float64)
    for start in range(0, len(SCALES), SCALE_BATCH):
        batch = SCALES[start:start + SCALE_BATCH]
        coefficients, _ = pywt.cwt(signal, batch, WAVELET, method=METHOD)
        power[start:start + len(batch)] = np.sum(np.abs(coefficients) ** 2, axis=1)
    return power


def normalize_rows(power):
    centered = power - power.mean(axis=1, keepdims=True)
    norms = np.linalg.norm(centered, axis=1, keepdims=True)
    return np.divide(centered, norms, out=np.zeros_like(centered), where=norms > 0)


def fingerprint(path, limit):
    digest = hashlib.sha256()
    spec = (
        "tar1_cwt_v1", KMER_LENGTH, MIN_LENGTH, tuple(SCALES.tolist()), WAVELET,
        METHOD, SCALE_BATCH, READ_BATCH, BATCH_SEQUENCE_BP, limit, np.__version__, pywt.__version__,
    )
    digest.update(repr(spec).encode("ascii"))
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_power(path):
    with np.load(path, allow_pickle=False) as cache:
        power = cache["power"]
    if power.ndim != 2 or power.shape[1] != len(SCALES) or not np.isfinite(power).all():
        raise ValueError(f"Invalid cached CWT power: {path.name}")
    return power


def batch_power(sequences, path):
    if path.is_file():
        try:
            power = read_power(path)
            if len(power) == len(sequences):
                return power
        except (EOFError, KeyError, ValueError, OSError):
            warnings.warn(f"Recomputing unreadable wavelet cache {path.name}")
    power = np.stack([energy_profile(sequence) for sequence in sequences])
    if not np.isfinite(power).all():
        raise ValueError("Nonfinite CWT power in a retained block.")
    # Final filenames are replaced atomically so incomplete jobs can be retried.
    with tempfile.NamedTemporaryFile(dir=path.parent, suffix=".npz", delete=False) as temporary:
        filename = Path(temporary.name)
    try:
        np.savez_compressed(filename, power=power)
        filename.replace(path)
    finally:
        filename.unlink(missing_ok=True)
    return power


def sample_batches(sample, root, cache, limit, gram):
    path = sample.fasta(root)
    initial = path.stat()
    directory = cache / fingerprint(path, limit)
    directory.mkdir(parents=True, exist_ok=True)
    audit = {"sample": sample.sample, "n_input": 0, "n_ambiguous": 0,
             "n_short": 0, "n_eligible": 0, "n_used": 0}
    paths = []
    sequences = []
    bases = 0
    for _, seq in fasta_records(path):
        audit["n_input"] += 1
        if NON_ACGT.search(seq):
            audit["n_ambiguous"] += 1
            continue
        if len(seq) < MIN_LENGTH:
            audit["n_short"] += 1
            continue
        audit["n_eligible"] += 1
        if limit and audit["n_used"] >= limit:
            continue
        if sequences and (len(sequences) >= READ_BATCH or bases + len(seq) > BATCH_SEQUENCE_BP):
            batch_path = directory / f"block_{len(paths):05d}.npz"
            data = normalize_rows(batch_power(sequences, batch_path))
            gram += data.T @ data
            paths.append(batch_path)
            sequences, bases = [], 0
        sequences.append(seq)
        bases += len(seq)
        audit["n_used"] += 1
    if sequences:
        batch_path = directory / f"block_{len(paths):05d}.npz"
        data = normalize_rows(batch_power(sequences, batch_path))
        gram += data.T @ data
        paths.append(batch_path)
    final = path.stat()
    if (initial.st_size, initial.st_mtime_ns) != (final.st_size, final.st_mtime_ns):
        raise RuntimeError(f"Input changed during CWT computation: {sample.sample}")
    if not paths:
        raise ValueError(f"{sample.sample} has no eligible TAR1 blocks.")
    return paths, audit


def make_basis(gram):
    eigenvalues, eigenvectors = np.linalg.eigh(gram)
    order = np.argsort(eigenvalues)[::-1][:RECONSTRUCTION_MODES]
    retained = eigenvalues[order]
    if retained[-1] <= retained[0] * 1e-12:
        raise ValueError("The normalized CWT profiles have insufficient numerical rank for eight modes.")
    basis = eigenvectors[:, order].T.copy()
    for row in basis:
        if row[np.argmax(np.abs(row))] < 0:
            row *= -1
    return basis, np.sqrt(retained)


def peak_windows(basis):
    result = {}
    for mode in MODES:
        loading = basis[mode - 1, IN_RANGE]
        index = int(np.argmax(np.abs(loading)))
        peak = int(RESTRICTED[index])
        result[mode] = {
            "peak_scale": peak, "orientation": 1 if loading[index] >= 0 else -1,
            "peak_window_low": max(int(RESTRICTED[0]), peak - 15),
            "peak_window_high": min(int(RESTRICTED[-1]), peak + 15),
        }
    return result


def histogram_quantile(counts, q):
    rank = (int(counts.sum()) - 1) * q
    lo, hi = int(np.floor(rank)), int(np.ceil(rank))
    cum_counts = np.cumsum(counts)
    endpoints = RESTRICTED[np.searchsorted(cum_counts, [lo, hi], side="right")]
    return float(endpoints[0] + (rank - lo) * (endpoints[1] - endpoints[0]))


def summarize_wavelet(sample, paths, basis, peaks):
    histogram = np.zeros(len(RESTRICTED), dtype=np.int64)
    sums = np.zeros(len(MODES))
    for path in paths:
        scores = normalize_rows(read_power(path)) @ basis.T
        reconstructed = scores @ basis[:, IN_RANGE]
        preferred = np.argmax(reconstructed, axis=1)
        histogram += np.bincount(preferred, minlength=len(RESTRICTED))
        sums += np.abs(scores[:, np.array(MODES) - 1]).sum(axis=0)
    count = int(histogram.sum())
    row = {"sample": sample.sample, "age": sample.age, "group": sample.group,
           "cell_line": sample.cell_line, "tmm": sample.tmm, "n_reads": count}
    for mode, score in zip(MODES, sums):
        peak = peaks[mode]
        window = (RESTRICTED >= peak["peak_window_low"]) & (RESTRICTED <= peak["peak_window_high"])
        row[f"V{mode}_abs_alignment_mean"] = score / count
        row[f"V{mode}_mode_peak_window_fraction"] = histogram[window].sum() / count
    row["preferred_scale_iqr"] = histogram_quantile(histogram, 0.75) - histogram_quantile(histogram, 0.25)
    return row, histogram


def cohen_d(first, second):
    if min(len(first), len(second)) < 2:
        return np.nan
    numerator = (len(first) - 1) * first.var(ddof=1) + (len(second) - 1) * second.var(ddof=1)
    pooled = np.sqrt(numerator / (len(first) + len(second) - 2))
    return (second.mean() - first.mean()) / pooled if pooled else np.nan


def get_values(units, group, metric):
    mask = units["tmm"].eq(group) if group in CANCER_MARKERS else units["group"].eq(group)
    return units.loc[mask, metric].dropna().to_numpy(float)


def comparisons(units):
    rows = []
    for first_group, second_group in COMPARISONS:
        for metric in METRICS:
            first, second = (get_values(units, group, metric) for group in (first_group, second_group))
            rows.append({
                "group_1": first_group, "group_2": second_group, "column": metric,
                "n_group_1": len(first), "n_group_2": len(second),
                "cohen_d_group2_minus_group1": cohen_d(first, second),
                "p_unadjusted": mannwhitneyu(first, second, alternative="two-sided").pvalue
                if min(len(first), len(second)) >= 2 else np.nan,
            })
    return pd.DataFrame(rows)


def architecture_links(units, architecture):
    merged = units.merge(architecture[["unit", *FEATURES]], on="unit",
                         how="left", validate="one_to_one", indicator=True)
    if not merged["_merge"].eq("both").all():
        raise ValueError("The architecture input does not include all wavelet statistical units.")
    rows = []
    for cohort, mode in (("Blood", 2), ("Cancer", 3), ("Cancer", 4)):
        selected = merged.loc[merged["group"].eq("Cancer").eq(cohort == "Cancer")]
        score = f"V{mode}_abs_alignment_mean"
        for feature in FEATURES:
            valid = selected[[score, feature]].replace([np.inf, -np.inf], np.nan).dropna()
            enough = len(valid) >= 8 and valid.nunique().gt(1).all()
            rho, p = spearmanr(valid[score], valid[feature]) if enough else (np.nan, np.nan)
            rows.append({"cohort": cohort, "mode_name": f"V{mode}", "architecture_feature": feature,
                         "n_units": len(valid), "spearman_rho": rho, "p_unadjusted": p})
    return pd.DataFrame(rows)


def figure_3(basis, peaks, units, tests, out):
    fig = plt.figure(figsize=(13, 11), layout="constrained")
    grid = fig.add_gridspec(3, 3, height_ratios=(1, 1, 1.35))
    ax_a = fig.add_subplot(grid[0, :])
    score_grid = grid[1, :].subgridspec(1, 3)
    ax_b = [fig.add_subplot(score_grid[0, j]) for j in range(3)]
    ax_c = fig.add_subplot(grid[2, :])
    palette = {2: "#4C78A8", 3: "#F58518", 4: "#54A24B"}
    rng = np.random.default_rng(20260818)
    groups = ("Young", "Old", "Cancer")
    for mode, ax in zip(MODES, ax_b):
        peak = peaks[mode]
        loading = basis[mode - 1, IN_RANGE] * peak["orientation"]
        ax_a.plot(RESTRICTED, loading, c=palette[mode], label=f"V{mode} ({peak['peak_scale']})")
        ax_a.axvspan(peak["peak_window_low"], peak["peak_window_high"], color=palette[mode], alpha=0.12)
        metric = f"V{mode}_abs_alignment_mean"
        for index, group in enumerate(groups):
            values = get_values(units, group, metric)
            if not len(values):
                continue
            ax.boxplot([values], positions=[index], showfliers=False, widths=0.4)
            if group == "Cancer":
                for subtype, (marker, color) in CANCER_MARKERS.items():
                    points = get_values(units, subtype, metric)
                    ax.scatter(index + rng.uniform(-0.12, 0.12, len(points)), points, s=18,
                               marker=marker, color=color, label=subtype)
            else:
                ax.scatter(index + rng.uniform(-0.13, 0.13, len(values)), values,
                           color=COLORS[group], s=10, alpha=0.72)
        ax.set_xticks(range(3), groups, rotation=15)
        ax.set_title(f"V{mode} mean component score")
    ax_b[0].set_ylabel("Absolute projection")
    ax_b[0].legend(frameon=False, fontsize="small")
    ax_a.set(xlabel="Nominal CWT scale", ylabel="Oriented loading", title="A  Component loadings")
    ax_a.axhline(0, c="#888888", lw=0.6)
    ax_a.legend(frameon=False)
    ax_b[0].set_title("B  V2 mean component score")

    differences = tests["cohen_d_group2_minus_group1"].to_numpy().reshape(len(COMPARISONS), -1).T
    p_grid = tests["p_unadjusted"].to_numpy().reshape(len(COMPARISONS), -1).T
    finite = np.abs(differences[np.isfinite(differences)])
    limit = max(1, float(finite.max())) if len(finite) else 1
    im = ax_c.imshow(np.ma.masked_invalid(differences), cmap="RdBu_r",
                     norm=TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit), aspect="auto")
    for (row, col), effect in np.ndenumerate(differences):
        label = f"{effect:.2f} {significance(p_grid[row, col])}" if np.isfinite(effect) else "NA"
        text_color = "white" if np.isfinite(effect) and abs(effect) > 0.58 * limit else "#222222"
        ax_c.text(col, row, label, ha="center", va="center", fontsize=7, color=text_color)
    labels = [name for mode in MODES for name in (f"V{mode} score", f"V{mode} window")] + ["Scale IQR"]
    ax_c.set_yticks(range(len(labels)), labels)
    ax_c.set_xticks(range(len(COMPARISONS)), [f"{a} → {b}" for a, b in COMPARISONS],
                    rotation=30, ha="right")
    ax_c.set_title("C  Standardized differences")
    fig.colorbar(im, ax=ax_c, label="Cohen's d (second minus first)")
    for suffix in ("pdf", "png"):
        fig.savefig(out / f"figure_3_wavelet.{suffix}", dpi=300)
    plt.close(fig)


def run(blocks, architecture_dir, out, cache=None, smoke=False):
    samples = require_samples(blocks, smoke)
    out = Path(out)
    cache = Path(cache) if cache else out / "cwt_cache"
    architecture = pd.read_csv(Path(architecture_dir) / "architecture_independent_units.csv")
    out.mkdir(parents=True, exist_ok=True)
    gram = np.zeros((len(SCALES), len(SCALES)), dtype=np.float64)
    audits, batch_paths = [], []
    for sample in samples:
        paths, audit = sample_batches(sample, blocks, cache, 6 if smoke else None, gram)
        audits.append(audit)
        batch_paths.append(paths)
        print(f"CWT {sample.sample}: {audit['n_used']:,} blocks", flush=True)
    basis, singular_values = make_basis(gram)
    peaks = peak_windows(basis)
    if not smoke and {mode: peak["peak_scale"] for mode, peak in peaks.items()} != REFERENCE_PEAKS:
        warnings.warn("Computed wavelet peaks differ from the manuscript reference. Inspect inputs and versions.")
    pd.DataFrame(audits).to_csv(out / "02_read_filtering.csv", index=False)
    np.savez_compressed(out / "03_svd_basis.npz", scales=SCALES, Vt=basis,
                        singular_values=singular_values)
    pd.DataFrame({"mode": np.repeat(np.arange(1, RECONSTRUCTION_MODES + 1), len(SCALES)),
                  "cwt_scale": np.tile(SCALES, RECONSTRUCTION_MODES),
                  "v_loading": basis.ravel()}).to_csv(out / "04_V_scale_loadings.csv", index=False)
    pd.DataFrame([{"mode": mode, **peak} for mode, peak in peaks.items()]).to_csv(
        out / "05_target_peak_windows.csv", index=False)
    rows, histograms = [], []
    for sample, paths in zip(samples, batch_paths):
        row, histogram = summarize_wavelet(sample, paths, basis, peaks)
        rows.append(row)
        histograms.append({"sample": sample.sample,
                           **{f"scale_{scale}": count for scale, count in zip(RESTRICTED, histogram)}})
    run_metrics = pd.DataFrame(rows)
    run_metrics.to_csv(out / "06_svd_metrics_per_run.csv", index=False)
    pd.DataFrame(histograms).to_csv(out / "preferred_scale_histograms.csv", index=False)
    blood = run_metrics.loc[run_metrics["group"].ne("Cancer")].assign(unit=lambda df: df["sample"],
                                                                       n_runs=1)
    cancer = run_metrics.loc[run_metrics["group"].eq("Cancer")].groupby(
        ["cell_line", "tmm"], as_index=False).agg(**{k: (k, "mean") for k in METRICS},
                                                n_runs=("sample", "nunique"), n_reads=("n_reads", "sum"))
    cancer = cancer.assign(group="Cancer", unit=cancer["cell_line"])
    units = pd.concat([blood, cancer], ignore_index=True)
    units.to_csv(out / "07_svd_metrics_independent_units.csv", index=False)
    tests = comparisons(units)
    tests.to_csv(out / "08_svd_group_tests_unadjusted.csv", index=False)
    architecture_links(units, architecture).to_csv(out / "09_svd_architecture_associations_unadjusted.csv",
                                                    index=False)
    figure_3(basis, peaks, units, tests, out)
    return units


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--blocks", type=Path, required=True)
    parser.add_argument("--architecture-dir", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cache", type=Path, help="Reuse CWT cache blocks on subsequent runs")
    parser.add_argument("--smoke", action="store_true", help="Six samples and up to six eligible blocks per sample")
    args = parser.parse_args()
    if args.smoke and (args.out / "07_svd_metrics_independent_units.csv").exists():
        raise SystemExit("Use a new output directory for the smoke run.")
    run(args.blocks, args.architecture_dir, args.out, args.cache, args.smoke)


if __name__ == "__main__":
    main()
