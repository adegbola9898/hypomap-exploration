import numpy as np
import pandas as pd
import pytest
from scipy.stats import t

from interaction_simulation.models import fit_models


@pytest.fixture
def table():
    genotype = np.array([0, 0, 1, 1, 2, 2])
    residual = np.array([-1, 1, -1, 1, -1, 1], dtype=float)
    return pd.DataFrame({
        "G": np.tile(genotype, 2),
        "N": np.repeat([0, 1], 6),
        "Y": np.concatenate([
            1.0 + 0.2 * genotype + residual,
            1.3 + 0.7 * genotype + 2 * residual,
        ]),
    })


def test_known_effects_and_inference(table):
    before = table.copy(deep=True)
    result = fit_models(table)

    assert result.columns.tolist() == [
        "effect", "estimate", "standard_error",
        "ci_lower", "ci_upper", "p_value", "n", "allele_frequency",
    ]
    assert result.effect.tolist() == ["intact", "neutered", "interaction"]
    assert result.n.tolist() == [6, 6, 12]
    np.testing.assert_allclose(result.allele_frequency.iloc[:2], [0.5, 0.5])
    assert pd.isna(result.allele_frequency.iloc[2])

    # Within each group: sum((G - mean(G))**2) = 4.
    # Residual sums of squares are 6 and 24; group residual df = 4.
    # Combined residual variance = (6 + 24) / (12 - 4).
    estimates = np.array([0.2, 0.7, 0.5])
    standard_errors = np.sqrt([6 / 4 / 4, 24 / 4 / 4, (30 / 8) * (1 / 4 + 1 / 4)])
    degrees_of_freedom = np.array([4, 4, 8])
    critical = t.ppf(0.975, degrees_of_freedom)

    np.testing.assert_allclose(result.estimate, estimates, atol=1e-12)
    np.testing.assert_allclose(result.standard_error, standard_errors)
    np.testing.assert_allclose(
        result.ci_lower, estimates - critical * standard_errors
    )
    np.testing.assert_allclose(
        result.ci_upper, estimates + critical * standard_errors
    )
    np.testing.assert_allclose(
        result.p_value,
        2 * t.sf(np.abs(estimates / standard_errors), degrees_of_freedom),
    )
    pd.testing.assert_frame_equal(table, before)


def test_interaction_equals_slope_difference_with_unequal_groups(table):
    extra = table.loc[table.N == 1].copy()
    extra["Y"] += np.array([0.1, -0.2, 0.3, -0.1, 0.2, -0.3])
    unequal = pd.concat([table, extra], ignore_index=True)

    result = fit_models(unequal).set_index("effect")
    assert result.loc["interaction", "estimate"] == pytest.approx(
        result.loc["neutered", "estimate"]
        - result.loc["intact", "estimate"],
        abs=1e-12,
    )
    assert result["n"].tolist() == [6, 12, 18]


def test_row_order_and_index_labels_do_not_change_results(table):
    expected = fit_models(table)
    shuffled = table.sample(frac=1, random_state=17)
    shuffled.index = [42] * len(shuffled)

    pd.testing.assert_frame_equal(
        fit_models(shuffled), expected, check_exact=False,
        rtol=1e-10, atol=1e-12,
    )


@pytest.mark.parametrize("column,value", [
    ("G", np.nan),
    ("G", 3),
    ("G", 0.5),
    ("N", np.nan),
    ("N", 2),
    ("Y", np.nan),
    ("Y", np.inf),
    ("Y", -np.inf),
])
def test_invalid_values_are_rejected(table, column, value):
    invalid = table.astype({"G": float, "N": float})
    invalid.loc[0, column] = value
    with pytest.raises(ValueError):
        fit_models(invalid)


@pytest.mark.parametrize("column", ["G", "N", "Y"])
def test_missing_columns_are_rejected(table, column):
    with pytest.raises(ValueError):
        fit_models(table.drop(columns=column))


def test_missing_group_is_rejected(table):
    with pytest.raises(ValueError):
        fit_models(table.loc[table.N == 0])


def test_group_without_genotype_variation_is_rejected(table):
    table.loc[table.N == 0, "G"] = 1
    with pytest.raises(ValueError):
        fit_models(table)


def test_group_with_fewer_than_three_observations_is_rejected(table):
    short = pd.concat([table.iloc[:2], table.loc[table.N == 1]])
    with pytest.raises(ValueError):
        fit_models(short)


def test_nonnumeric_outcome_is_rejected(table):
    table["Y"] = "invalid"
    with pytest.raises(ValueError):
        fit_models(table)
