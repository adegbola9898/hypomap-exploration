"""Synthetic expression and traits for the locus-to-gene exercise."""

from numbers import Integral

import numpy as np
import pandas as pd


GENES = (
    "NR5A2", "PTPRC", "ATP6V1G3", "NEK7",
    "LHX9", "DENND1B", "CRB1",
)


def simulate_phenotypes(
    genotypes, n_intact, scenario, expression_rng, trait_rng
):
    """Return aligned synthetic expression and phenotype tables."""
    if (
        not isinstance(genotypes, np.ndarray)
        or genotypes.ndim != 2
        or genotypes.shape[1] != 101
    ):
        raise ValueError("genotypes must be a 2D NumPy array with 101 columns.")

    if not np.issubdtype(genotypes.dtype, np.integer):
        raise ValueError("genotypes must have an integer dtype.")
    if not np.isin(genotypes, [0, 1, 2]).all():
        raise ValueError("genotypes must contain only 0, 1 or 2.")

    n_samples = genotypes.shape[0]
    if (
        isinstance(n_intact, (bool, np.bool_))
        or not isinstance(n_intact, Integral)
        or not 0 < n_intact < n_samples
    ):
        raise ValueError("n_intact must be an integer leaving both groups nonempty.")

    if not isinstance(scenario, str) or scenario not in ("A", "B", "C"):
        raise ValueError("scenario must be 'A', 'B' or 'C'.")

    for name, rng in (
        ("expression_rng", expression_rng),
        ("trait_rng", trait_rng),
    ):
        if not isinstance(rng, np.random.Generator):
            raise ValueError(f"{name} must be a NumPy Generator.")

    if expression_rng is trait_rng:
        raise ValueError("Expression and trait RNGs must be distinct objects.")

    # All input validation precedes random draws.
    group = np.ones(n_samples, dtype=np.int64)
    group[:int(n_intact)] = 0

    expression = expression_rng.normal(
        0.0, 1.0, size=(n_samples, len(GENES))
    )
    expression[:, GENES.index("DENND1B")] += 0.60 * genotypes[:, 50]
    expression[:, GENES.index("LHX9")] += 0.60 * genotypes[:, 55]

    effector = "LHX9" if scenario == "C" else "DENND1B"
    coefficient = 0.40 if scenario == "A" else 0.40 + 0.40 * group
    trait_error = trait_rng.normal(0.0, 1.0, size=n_samples)
    outcome = (
        0.30 * group
        + coefficient * expression[:, GENES.index(effector)]
        + trait_error
    )

    sample_index = pd.Index(
        [f"sample{i:06d}" for i in range(1, n_samples + 1)],
        name="IID",
    )

    return {
        "expression": pd.DataFrame(
            expression, columns=list(GENES), index=sample_index
        ),
        "phenotypes": pd.DataFrame(
            {"N": group, "Y": outcome}, index=sample_index
        ),
    }
