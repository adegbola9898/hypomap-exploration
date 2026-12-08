"""Summaries of predefined interaction simulations."""

from numbers import Integral

import numpy as np
import pandas as pd

from interaction_simulation.gwas.summaries import summarise_proportion


def summarise_results(results, *, repetitions=1000):
    """Return final-stage scenario summaries using saved confidence intervals."""
    if (
        isinstance(repetitions, (bool, np.bool_))
        or not isinstance(repetitions, Integral)
        or repetitions < 2
    ):
        raise ValueError("repetitions must be an integer of at least two.")
    repetitions = int(repetitions)

    required = [
        "stage", "scenario", "repetition", "effect",
        "estimate", "standard_error", "ci_lower", "ci_upper",
        "p_value", "n", "true_effect",
    ]
    if not isinstance(results, pd.DataFrame):
        raise ValueError("results must be a DataFrame.")
    if (
        not results.columns.is_unique
        or not set(required).issubset(results.columns)
    ):
        raise ValueError("Required columns must be present and unique.")

    data = results[required].copy()
    if data.isna().any().any():
        raise ValueError("Required values must not be missing.")
    if not data.stage.eq("final").all():
        raise ValueError("Only final-stage records may be summarised.")

    numeric_columns = [
        "repetition", "estimate", "standard_error", "ci_lower",
        "ci_upper", "p_value", "n", "true_effect",
    ]
    for column in numeric_columns:
        dtype = data[column].dtype
        if (
            not pd.api.types.is_numeric_dtype(dtype)
            or pd.api.types.is_bool_dtype(dtype)
            or pd.api.types.is_complex_dtype(dtype)
        ):
            raise ValueError(f"{column} must contain real numeric values.")
    if not np.isfinite(data[numeric_columns].to_numpy(dtype=float)).all():
        raise ValueError("Numeric values must be finite.")

    for column in ("repetition", "n"):
        if not pd.api.types.is_integer_dtype(data[column].dtype):
            raise ValueError(f"{column} must have an integer dtype.")

    effects = ["intact", "neutered", "interaction"]
    if (
        not data.scenario.isin(["A", "B", "C"]).all()
        or not data.effect.isin(effects).all()
    ):
        raise ValueError("Unexpected scenario or effect label.")

    keys = ["scenario", "repetition", "effect"]
    expected_keys = {
        (scenario, repetition, effect)
        for scenario in ("A", "B", "C")
        for repetition in range(repetitions)
        for effect in effects
    }
    observed_keys = set(data[keys].itertuples(index=False, name=None))
    if data.duplicated(keys).any() or observed_keys != expected_keys:
        raise ValueError("Missing, duplicate or unexpected model records.")

    if (
        not data.standard_error.gt(0).all()
        or not data.p_value.between(0, 1).all()
        or not data.ci_lower.le(data.estimate).all()
        or not data.ci_upper.ge(data.estimate).all()
    ):
        raise ValueError("Invalid standard errors, p-values or intervals.")

    sizes = {"A": (200, 2000), "B": (2000, 2000), "C": (200, 200)}
    rows = []

    for scenario in ("A", "B", "C"):
        subset = data.loc[data.scenario.eq(scenario)]
        truth = 0.0 if scenario == "A" else 0.20
        n0, n1 = sizes[scenario]
        expected_n = dict(zip(effects, [n0, n1, n0 + n1]))
        expected_truth = dict(zip(effects, [0.15, 0.15 + truth, truth]))

        for effect in effects:
            selected = subset.loc[subset.effect.eq(effect)]
            if not selected.n.eq(expected_n[effect]).all():
                raise ValueError(f"Incorrect sample counts for {scenario}/{effect}.")
            if not np.allclose(
                selected.true_effect, expected_truth[effect],
                rtol=0, atol=1e-12,
            ):
                raise ValueError(f"Incorrect true effect for {scenario}/{effect}.")

        p_values = subset.pivot(
            index="repetition", columns="effect", values="p_value"
        ).sort_index()
        estimates = subset.pivot(
            index="repetition", columns="effect", values="estimate"
        ).sort_index()

        if not np.allclose(
            estimates["interaction"],
            estimates["neutered"] - estimates["intact"],
            rtol=1e-8, atol=1e-10,
        ):
            raise ValueError(f"Slope-difference check failed for {scenario}.")

        interaction = subset.loc[
            subset.effect.eq("interaction")
        ].sort_values("repetition")

        intact_rejected = p_values["intact"] < 0.05
        neutered_rejected = p_values["neutered"] < 0.05
        indicators = {
            "intact": intact_rejected,
            "neutered": neutered_rejected,
            "discordant": intact_rejected ^ neutered_rejected,
            "interaction": p_values["interaction"] < 0.05,
            "coverage": (
                interaction.ci_lower.le(truth)
                & interaction.ci_upper.ge(truth)
            ),
        }

        mean_estimate = float(interaction.estimate.mean())
        bias = mean_estimate - truth
        bias_mcse = float(
            interaction.estimate.std(ddof=1) / np.sqrt(repetitions)
        )
        if not np.isfinite([mean_estimate, bias, bias_mcse]).all():
            raise ValueError("Nonfinite effect-summary calculation.")

        row = {
            "scenario": scenario,
            "repetitions": repetitions,
            "alpha": 0.05,
            "true_interaction": truth,
            "mean_interaction": mean_estimate,
            "interaction_bias": bias,
            "bias_mcse": bias_mcse,
        }
        for prefix, indicator in indicators.items():
            summary = summarise_proportion(
                int(indicator.sum()), repetitions
            )
            row.update({
                f"{prefix}_{name}": value
                for name, value in summary.items()
            })
        rows.append(row)

    return pd.DataFrame(rows)
