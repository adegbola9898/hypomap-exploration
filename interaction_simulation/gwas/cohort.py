"""Generate individual genotypes and phenotypes for the simulated GWAS."""

from numbers import Integral, Real

import numpy as np
import pandas as pd


def simulate_cohort(variants, n_samples, rng, *, residual_sd=1.0):
    """Return aligned genotypes, identifiers and phenotype components."""
    required = {
        "variant_id", "counted_allele", "allele_frequency", "beta"
    }
    if not isinstance(variants, pd.DataFrame):
        raise ValueError("Variants must be a pandas DataFrame.")
    if variants.empty or not required.issubset(variants.columns):
        raise ValueError("Variant table is empty or lacks required columns.")
    if not variants.columns.is_unique:
        raise ValueError("Variant column names must be unique.")

    if (
        isinstance(n_samples, (bool, np.bool_))
        or not isinstance(n_samples, Integral)
        or n_samples <= 0
    ):
        raise ValueError("n_samples must be a positive integer.")

    def finite_real(value):
        return (
            not isinstance(value, (bool, np.bool_))
            and isinstance(value, Real)
            and np.isfinite(value)
        )

    if not finite_real(residual_sd) or residual_sd < 0:
        raise ValueError("residual_sd must be finite and nonnegative.")

    variant_ids = variants["variant_id"].tolist()
    if any(
        not isinstance(identifier, str)
        or not identifier
        or any(character.isspace() for character in identifier)
        for identifier in variant_ids
    ):
        raise ValueError("Variant IDs must be nonempty strings without whitespace.")
    if len(set(variant_ids)) != len(variant_ids):
        raise ValueError("Variant IDs must be unique.")

    if any(
        not isinstance(allele, str) or allele != "A"
        for allele in variants["counted_allele"]
    ):
        raise ValueError("Every counted allele must be A.")

    for column in ("allele_frequency", "beta"):
        if not all(finite_real(value) for value in variants[column]):
            raise ValueError(f"{column} must contain finite numeric values.")

    frequencies = variants["allele_frequency"].to_numpy(dtype=float)
    effects = variants["beta"].to_numpy(dtype=float)
    if not ((frequencies > 0) & (frequencies < 1)).all():
        raise ValueError("Allele frequencies must lie strictly between 0 and 1.")

    genotypes = rng.binomial(
        2, frequencies, size=(int(n_samples), len(variant_ids))
    )
    genetic_value = genotypes @ effects
    residual = rng.normal(0.0, float(residual_sd), size=int(n_samples))

    sample_ids = [
        f"sample{i:06d}" for i in range(1, int(n_samples) + 1)
    ]
    phenotypes = pd.DataFrame({
        "FID": sample_ids,
        "IID": sample_ids,
        "genetic_value": genetic_value,
        "residual": residual,
        "Y": genetic_value + residual,
    })

    return {
        "sample_ids": sample_ids,
        "variant_ids": variant_ids,
        "genotypes": genotypes,
        "phenotypes": phenotypes,
    }
