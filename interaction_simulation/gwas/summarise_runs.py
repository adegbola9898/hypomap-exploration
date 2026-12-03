"""Summarise validated per-run GWAS tables."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from interaction_simulation.gwas.summaries import (
    summarise_effect,
    summarise_proportion,
)


def summarise_null(counts, n_null=4996):
    """Summarise one threshold using scans as the independent repetitions."""
    values = np.asarray(counts)
    if (
        values.ndim != 1
        or len(values) < 2
        or not np.issubdtype(values.dtype, np.integer)
        or (values < 0).any()
        or (values > n_null).any()
    ):
        raise ValueError("Invalid null rejection counts.")

    fractions = values / n_null
    any_rejection = summarise_proportion(
        int((values > 0).sum()), len(values)
    )
    return {
        "repetitions": len(values),
        "mean_null_fraction": float(fractions.mean()),
        "null_fraction_mcse": float(
            fractions.std(ddof=1) / np.sqrt(len(values))
        ),
        **{f"any_null_{key}": value
           for key, value in any_rejection.items()},
    }


def build_summaries(causal, scans, repetitions):
    """Require a complete pilot or final run set, then summarise."""
    expected_runs = {
        (n, r) for n in (500, 2000) for r in range(repetitions)
    }
    if scans.duplicated(["n_samples", "repetition"]).any():
        raise ValueError("Duplicate scan records.")
    actual_runs = set(
        scans[["n_samples", "repetition"]].itertuples(index=False, name=None)
    )
    if actual_runs != expected_runs:
        raise ValueError("Missing or unexpected scan repetitions.")

    truth = {
        "causal001": (0.10, 0.20),
        "causal002": (0.10, 0.35),
        "causal003": (0.30, 0.20),
        "causal004": (0.30, 0.35),
    }
    keys = ["n_samples", "repetition", "variant_id"]
    if causal.duplicated(keys).any():
        raise ValueError("Duplicate causal records.")
    actual_keys = set(causal[keys].itertuples(index=False, name=None))
    expected_keys = {
        (n, r, variant) for n, r in expected_runs for variant in truth
    }
    if actual_keys != expected_keys:
        raise ValueError("Missing or unexpected causal records.")
    if not np.isfinite(causal[["estimate_A", "SE", "P"]].to_numpy()).all():
        raise ValueError("Nonfinite causal statistics.")
    if not causal.P.between(0, 1).all() or not causal.SE.gt(0).all():
        raise ValueError("Invalid causal statistics.")

    thresholds = [
        ("nominal", 0.05, "null_nominal_hits"),
        ("scan_wide", 1e-5, "null_scan_wide_hits"),
    ]
    effect_rows, null_rows = [], []

    for (n, variant), group in causal.groupby(["n_samples", "variant_id"]):
        frequency, beta = truth[variant]
        if (
            not group.beta.eq(beta).all()
            or not group.allele_frequency.eq(frequency).all()
        ):
            raise ValueError("Generating settings differ across runs.")

        effect = summarise_effect(
            group.estimate_A.to_numpy(),
            group.SE.to_numpy(),
            np.full(len(group), int(n)),
            true_effect=beta,
        )
        for name, alpha, _ in thresholds:
            power = summarise_proportion(
                int((group.P < alpha).sum()), len(group)
            )
            effect_rows.append({
                "n_samples": n,
                "variant_id": variant,
                "allele_frequency": frequency,
                "true_effect": beta,
                "threshold": name,
                "alpha": alpha,
                "repetitions": len(group),
                "mean_estimate": effect["mean_estimate"],
                "bias": effect["bias"],
                "bias_mcse": effect["bias_mcse"],
                **{f"power_{key}": value for key, value in power.items()},
                **{f"coverage_{key}": value
                   for key, value in effect["coverage"].items()},
            })

    for n, group in scans.groupby("n_samples"):
        for name, alpha, column in thresholds:
            null_rows.append({
                "n_samples": n,
                "threshold": name,
                "alpha": alpha,
                "n_null_per_scan": 4996,
                **summarise_null(group[column].to_numpy()),
            })

        # Reconcile the existing scan totals against causal p-values.
        subset = causal.loc[causal.n_samples == n]
        for _, alpha, _ in thresholds:
            column = (
                "causal_nominal_hits" if alpha == 0.05
                else "causal_scan_wide_hits"
            )
            calculated = subset.assign(hit=subset.P < alpha).groupby(
                "repetition"
            ).hit.sum()
            recorded = group.set_index("repetition")[column]
            if not calculated.sort_index().eq(recorded.sort_index()).all():
                raise ValueError("Causal counts disagree with scan summary.")

    return pd.DataFrame(effect_rows), pd.DataFrame(null_rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--repetitions", type=int, choices=[5, 100], required=True)
    args = parser.parse_args()

    causal = pd.read_csv(args.input_dir / "causal_results.tsv", sep="\t")
    scans = pd.read_csv(args.input_dir / "scan_summary.tsv", sep="\t")
    effects, nulls = build_summaries(causal, scans, args.repetitions)

    label = "pilot" if args.repetitions == 5 else "final"
    effects.to_csv(args.input_dir / f"{label}_effect_summary.tsv",
                   sep="\t", index=False)
    nulls.to_csv(args.input_dir / f"{label}_null_summary.tsv",
                 sep="\t", index=False)

    print(f"\n{label.upper()} — causal detection and coverage")
    print(effects.loc[effects.threshold == "scan_wide", [
        "n_samples", "variant_id", "repetitions",
        "power_proportion", "power_ci_lower", "power_ci_upper",
        "bias", "coverage_proportion",
    ]].to_string(index=False))
    print("\nNull summaries")
    print(nulls[[
        "n_samples", "threshold", "mean_null_fraction",
        "null_fraction_mcse", "any_null_proportion",
        "any_null_ci_lower", "any_null_ci_upper",
    ]].to_string(index=False))


if __name__ == "__main__":
    main()
