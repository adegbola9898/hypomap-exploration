"""Construct the predefined interaction teaching panels."""

from numbers import Integral

import numpy as np
import pandas as pd


def build_teaching_panel(table, *, scenario_id):
    """Return variant specification and genotypes, preserving input G/N/Y."""
    if (
        isinstance(scenario_id, (bool, np.bool_))
        or not isinstance(scenario_id, Integral)
        or scenario_id not in (0, 1, 2)
    ):
        raise ValueError("scenario_id must be integer 0, 1 or 2.")

    required = ["G", "N", "Y"]
    if not isinstance(table, pd.DataFrame):
        raise ValueError("table must be a DataFrame.")
    if (
        table.empty
        or not table.columns.is_unique
        or not set(required).issubset(table.columns)
    ):
        raise ValueError("A nonempty table with unique G, N and Y columns is required.")

    for column in required:
        dtype = table[column].dtype
        if (
            not pd.api.types.is_numeric_dtype(dtype)
            or pd.api.types.is_bool_dtype(dtype)
            or pd.api.types.is_complex_dtype(dtype)
        ):
            raise ValueError(f"{column} must contain real numeric values.")

    values = table[required].to_numpy(dtype=float, na_value=np.nan)
    if not np.isfinite(values).all():
        raise ValueError("G, N and Y must contain finite values.")
    if not np.isin(values[:, 0], [0, 1, 2]).all():
        raise ValueError("G must contain only 0, 1 and 2.")
    if not np.isin(values[:, 1], [0, 1]).all():
        raise ValueError("N must contain only 0 and 1.")
    if set(values[:, 1]) != {0, 1}:
        raise ValueError("Both groups must be present.")

    coordinates = [
        (chromosome, index * 1000)
        for chromosome in range(1, 39)
        for index in range(1, (132 if chromosome <= 22 else 131) + 1)
    ]
    chromosomes = np.array([item[0] for item in coordinates], dtype=np.int64)
    positions = np.array([item[1] for item in coordinates], dtype=np.int64)
    is_target = (chromosomes == 1) & (positions == 66000)
    null_mask = ~is_target

    frequency_rng = np.random.default_rng(
        np.random.SeedSequence(20261121, spawn_key=(2, 0))
    )
    null_frequencies = frequency_rng.uniform(0.05, 0.50, 4999)

    frequencies = np.empty(5000, dtype=float)
    frequencies[is_target] = 0.30
    frequencies[null_mask] = null_frequencies

    variant_ids = []
    null_index = 1
    for target in is_target:
        if target:
            variant_ids.append("target001")
        else:
            variant_ids.append(f"null{null_index:04d}")
            null_index += 1

    variants = pd.DataFrame({
        "variant_id": variant_ids,
        "chromosome": chromosomes,
        "position": positions,
        "counted_allele": "A",
        "other_allele": "G",
        "allele_frequency": frequencies,
        "is_target": is_target,
    })

    genotype_rng = np.random.default_rng(
        np.random.SeedSequence(
            20261121, spawn_key=(2, 1, int(scenario_id))
        )
    )
    genotypes = np.empty((len(table), 5000), dtype=np.int8)
    genotypes[:, null_mask] = genotype_rng.binomial(
        2, null_frequencies, size=(len(table), 4999)
    )
    target_index = int(np.flatnonzero(is_target)[0])
    genotypes[:, target_index] = table["G"].to_numpy(dtype=np.int8)

    return {
        "variants": variants,
        "genotypes": genotypes,
        "table": table.copy(deep=True),
    }
