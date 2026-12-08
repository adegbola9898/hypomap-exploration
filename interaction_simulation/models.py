"""OLS models for the genotype-by-group interaction exercise."""

import numpy as np
import pandas as pd
import statsmodels.api as sm


def fit_models(table):
    """Return group-specific genetic effects and their interaction."""
    required = ["G", "N", "Y"]
    if not isinstance(table, pd.DataFrame):
        raise ValueError("Input must be a pandas DataFrame.")
    if not table.columns.is_unique:
        raise ValueError("Column names must be unique.")
    if not set(required).issubset(table.columns):
        raise ValueError("Input must contain G, N and Y.")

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
        raise ValueError("G, N and Y must contain only finite values.")

    genotype, group, outcome = values.T
    if not np.isin(genotype, [0, 1, 2]).all():
        raise ValueError("G must contain only 0, 1 and 2.")
    if not np.isin(group, [0, 1]).all():
        raise ValueError("N must contain only 0 and 1.")

    for label in (0, 1):
        selected = group == label
        if selected.sum() < 3:
            raise ValueError("Each group must contain at least three observations.")
        if np.unique(genotype[selected]).size < 2:
            raise ValueError("Each group must have variation in G.")

    def fit_effect(design, response, coefficient, effect, frequency):
        if (
            len(response) <= design.shape[1]
            or np.linalg.matrix_rank(design) != design.shape[1]
        ):
            raise ValueError("Model requires full rank and positive residual df.")

        fit = sm.OLS(response, design, missing="raise").fit(
            cov_type="nonrobust", use_t=True
        )
        interval = fit.conf_int(alpha=0.05)[coefficient]
        inference = np.array([
            fit.params[coefficient],
            fit.bse[coefficient],
            interval[0],
            interval[1],
            fit.pvalues[coefficient],
        ])
        if not np.isfinite(inference).all():
            raise ValueError(f"Nonfinite inference output for {effect}.")

        return {
            "effect": effect,
            "estimate": float(inference[0]),
            "standard_error": float(inference[1]),
            "ci_lower": float(inference[2]),
            "ci_upper": float(inference[3]),
            "p_value": float(inference[4]),
            "n": len(response),
            "allele_frequency": frequency,
        }

    records = []
    for label, effect in ((0, "intact"), (1, "neutered")):
        selected = group == label
        dosage = genotype[selected]
        design = np.column_stack([np.ones(len(dosage)), dosage])
        records.append(fit_effect(
            design, outcome[selected], 1, effect,
            float(dosage.mean() / 2),
        ))

    combined = np.column_stack([
        np.ones(len(outcome)), genotype, group, genotype * group,
    ])
    records.append(fit_effect(
        combined, outcome, 3, "interaction", np.nan,
    ))

    return pd.DataFrame(records)
