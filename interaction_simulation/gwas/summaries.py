"""Statistical summaries for repeated simulated GWAS."""

from math import sqrt
from numbers import Integral
from statistics import NormalDist

import numpy as np


def summarise_proportion(successes, repetitions):
    """Return a proportion, Monte Carlo SE and 95% Wilson interval."""
    for name, value in (
        ("successes", successes),
        ("repetitions", repetitions),
    ):
        if (
            isinstance(value, (bool, np.bool_))
            or not isinstance(value, Integral)
        ):
            raise ValueError(f"{name} must be an integer, excluding Booleans.")

    successes = int(successes)
    repetitions = int(repetitions)

    if repetitions <= 0:
        raise ValueError("repetitions must be positive.")
    if not 0 <= successes <= repetitions:
        raise ValueError("successes must lie between zero and repetitions.")

    proportion = successes / repetitions
    mcse = sqrt(proportion * (1 - proportion) / repetitions)

    z = NormalDist().inv_cdf(0.975)
    z_squared = z * z
    denominator = 1 + z_squared / repetitions
    centre = (proportion + z_squared / (2 * repetitions)) / denominator
    half_width = (
        z
        * sqrt(
            proportion * (1 - proportion) / repetitions
            + z_squared / (4 * repetitions * repetitions)
        )
        / denominator
    )

    lower = max(0.0, centre - half_width)
    upper = min(1.0, centre + half_width)

    # Preserve exact endpoint bounds despite floating-point rounding.
    if successes == 0:
        lower = 0.0
    if successes == repetitions:
        upper = 1.0

    return {
        "successes": successes,
        "repetitions": repetitions,
        "proportion": proportion,
        "mcse": mcse,
        "ci_lower": lower,
        "ci_upper": upper,
    }


def summarise_effect(
    estimates, standard_errors, observation_counts, *, true_effect
):
    """Summarise bias and t-interval coverage for one causal variant."""
    from numbers import Real
    from scipy.stats import t

    def finite_real(value):
        return (
            not isinstance(value, (bool, np.bool_))
            and isinstance(value, Real)
            and np.isfinite(value)
        )

    if not finite_real(true_effect):
        raise ValueError("true_effect must be a finite numeric scalar.")

    arrays = {}
    for name, values in (
        ("estimates", estimates),
        ("standard_errors", standard_errors),
        ("observation_counts", observation_counts),
    ):
        array = np.asarray(values, dtype=object)
        if array.ndim != 1 or len(array) < 2:
            raise ValueError(
                f"{name} must be one-dimensional with at least two entries."
            )
        arrays[name] = array

    repetitions = len(arrays["estimates"])
    if any(len(array) != repetitions for array in arrays.values()):
        raise ValueError("Input sequences must have equal lengths.")

    for name in ("estimates", "standard_errors"):
        if not all(finite_real(value) for value in arrays[name]):
            raise ValueError(f"{name} must contain finite numeric values.")

    counts = arrays["observation_counts"]
    if any(
        isinstance(value, (bool, np.bool_))
        or not isinstance(value, Integral)
        or value <= 2
        for value in counts
    ):
        raise ValueError("Observation counts must be integers greater than two.")
    if any(value != counts[0] for value in counts):
        raise ValueError("Observation counts must match across repetitions.")

    estimates_array = arrays["estimates"].astype(float)
    se_array = arrays["standard_errors"].astype(float)
    if not (se_array > 0).all():
        raise ValueError("Standard errors must be strictly positive.")

    degrees_of_freedom = int(counts[0]) - 2
    critical_value = float(t.ppf(0.975, df=degrees_of_freedom))
    half_width = critical_value * se_array
    lower = estimates_array - half_width
    upper = estimates_array + half_width
    covered = (lower <= true_effect) & (true_effect <= upper)

    mean_estimate = float(estimates_array.mean())
    bias = mean_estimate - float(true_effect)
    bias_mcse = float(estimates_array.std(ddof=1) / sqrt(repetitions))

    if (
        not np.isfinite(lower).all()
        or not np.isfinite(upper).all()
        or not np.isfinite([mean_estimate, bias, bias_mcse]).all()
    ):
        raise ValueError("Effect-summary calculations produced nonfinite values.")

    return {
        "repetitions": repetitions,
        "mean_estimate": mean_estimate,
        "bias": bias,
        "bias_mcse": bias_mcse,
        "ci_lower": lower,
        "ci_upper": upper,
        "covered": covered,
        "coverage": summarise_proportion(int(covered.sum()), repetitions),
    }
