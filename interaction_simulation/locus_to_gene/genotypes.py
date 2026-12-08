"""Synthetic regional genotypes for the locus-to-gene exercise."""

from numbers import Integral

import numpy as np
import pandas as pd


def simulate_genotypes(n_samples, rng):
    """Return the variant specification, haplotypes and genotype dosages."""
    if (
        isinstance(n_samples, (bool, np.bool_))
        or not isinstance(n_samples, Integral)
        or n_samples <= 0
    ):
        raise ValueError("n_samples must be a positive integer.")

    if not isinstance(rng, np.random.Generator):
        raise ValueError("rng must be a NumPy Generator.")

    n_samples = int(n_samples)
    n_variants = 101

    variants = pd.DataFrame({
        "variant_id": [
            f"SIM{i:04d}" for i in range(1, n_variants + 1)
        ],
        "chromosome": np.full(n_variants, 7, dtype=np.int64),
        "position": np.array([
            3062016 + (j * 2217185) // 100
            for j in range(n_variants)
        ], dtype=np.int64),
        "counted_allele": "A",
        "other_allele": "G",
        "allele_frequency": 0.30,
    })

    haplotypes = np.empty(
        (n_samples, 2, n_variants), dtype=np.int64
    )
    haplotypes[:, :, 0] = rng.binomial(
        1, 0.30, size=(n_samples, 2)
    )

    for column in range(1, n_variants):
        retain = rng.random(size=(n_samples, 2)) < 0.98
        replacement = rng.binomial(
            1, 0.30, size=(n_samples, 2)
        )
        haplotypes[:, :, column] = np.where(
            retain,
            haplotypes[:, :, column - 1],
            replacement,
        )

    return {
        "variants": variants,
        "haplotypes": haplotypes,
        "genotypes": haplotypes.sum(axis=1, dtype=np.int64),
    }
