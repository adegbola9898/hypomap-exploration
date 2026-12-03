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
