import numpy as np
import pandas as pd
import pytest

from interaction_simulation.gwas.cohort import simulate_cohort


@pytest.fixture
def variants():
    return pd.DataFrame({
        "variant_id": ["vZ", "vA", "vM"],
        "counted_allele": ["A", "A", "A"],
        "allele_frequency": [0.20, 0.40, 0.30],
        "beta": [0.25, -0.50, 0.0],
    }, index=[8, 2, 5])


def test_structure_alignment_and_equation(variants):
    original = variants.copy(deep=True)
    result = simulate_cohort(
        variants, 20, np.random.default_rng(123)
    )

    ids = [f"sample{i:06d}" for i in range(1, 21)]
    assert list(result["sample_ids"]) == ids
    assert list(result["variant_ids"]) == ["vZ", "vA", "vM"]

    genotypes = result["genotypes"]
    assert genotypes.shape == (20, 3)
    assert np.issubdtype(genotypes.dtype, np.integer)
    assert np.isin(genotypes, [0, 1, 2]).all()

    phenotypes = result["phenotypes"]
    assert phenotypes.columns.tolist() == [
        "FID", "IID", "genetic_value", "residual", "Y"
    ]
    assert phenotypes.FID.tolist() == ids
    assert phenotypes.IID.tolist() == ids
    assert np.isfinite(
        phenotypes[["genetic_value", "residual", "Y"]].to_numpy()
    ).all()

    expected_genetic = genotypes[:, 0] * 0.25 - genotypes[:, 1] * 0.50
    np.testing.assert_allclose(
        phenotypes.genetic_value, expected_genetic
    )
    np.testing.assert_allclose(
        phenotypes.Y, expected_genetic + phenotypes.residual
    )
    pd.testing.assert_frame_equal(variants, original)


def test_zero_noise_matches_genetic_contribution(variants):
    result = simulate_cohort(
        variants, 20, np.random.default_rng(456), residual_sd=0
    )
    phenotypes = result["phenotypes"]
    np.testing.assert_array_equal(phenotypes.residual, np.zeros(20))
    np.testing.assert_allclose(
        phenotypes.Y,
        result["genotypes"] @ variants.beta.to_numpy(),
    )


def test_reproducibility_and_rng_advancement(variants):
    rng = np.random.default_rng(789)
    before = repr(rng.bit_generator.state)
    first = simulate_cohort(variants, 20, rng)
    assert repr(rng.bit_generator.state) != before

    second = simulate_cohort(
        variants, 20, np.random.default_rng(789)
    )
    assert list(first["sample_ids"]) == list(second["sample_ids"])
    assert list(first["variant_ids"]) == list(second["variant_ids"])
    np.testing.assert_array_equal(
        first["genotypes"], second["genotypes"]
    )
    pd.testing.assert_frame_equal(
        first["phenotypes"], second["phenotypes"]
    )


@pytest.mark.parametrize("n_samples", [0, -1, 2.5, True])
def test_rejects_invalid_sample_count(variants, n_samples):
    with pytest.raises(ValueError):
        simulate_cohort(variants, n_samples, np.random.default_rng(1))


@pytest.mark.parametrize("residual_sd", [-1, np.nan, np.inf, True, "1"])
def test_rejects_invalid_residual_sd(variants, residual_sd):
    with pytest.raises(ValueError):
        simulate_cohort(
            variants, 10, np.random.default_rng(1),
            residual_sd=residual_sd,
        )


@pytest.mark.parametrize(
    "column,values",
    [
        ("variant_id", ["v1", "v1", "v3"]),
        ("variant_id", ["", "v2", "v3"]),
        ("variant_id", ["v 1", "v2", "v3"]),
        ("variant_id", [1, "v2", "v3"]),
        ("counted_allele", ["G", "A", "A"]),
        ("allele_frequency", [0.0, 0.4, 0.3]),
        ("allele_frequency", [1.0, 0.4, 0.3]),
        ("allele_frequency", [np.nan, 0.4, 0.3]),
        ("allele_frequency", [True, 0.4, 0.3]),
        ("allele_frequency", ["0.2", 0.4, 0.3]),
        ("beta", [np.inf, -0.5, 0.0]),
        ("beta", [True, -0.5, 0.0]),
        ("beta", ["0.25", -0.5, 0.0]),
    ],
)
def test_rejects_invalid_variant_values(variants, column, values):
    invalid = variants.copy(deep=True)
    invalid[column] = values
    with pytest.raises(ValueError):
        simulate_cohort(invalid, 10, np.random.default_rng(1))


def test_rejects_empty_variant_table(variants):
    with pytest.raises(ValueError):
        simulate_cohort(variants.iloc[:0], 10, np.random.default_rng(1))


@pytest.mark.parametrize(
    "column", ["variant_id", "counted_allele", "allele_frequency", "beta"]
)
def test_rejects_missing_columns(variants, column):
    with pytest.raises(ValueError):
        simulate_cohort(
            variants.drop(columns=column),
            10,
            np.random.default_rng(1),
        )
