import numpy as np
import pandas as pd
import pytest

from interaction_simulation.gwas.variants import build_variant_table


@pytest.fixture
def variants():
    seed = np.random.SeedSequence(20261202, spawn_key=(0,))
    return build_variant_table(np.random.default_rng(seed))


def test_schema_and_genomic_layout(variants):
    assert variants.columns.tolist() == [
        "variant_id", "chromosome", "position",
        "counted_allele", "other_allele",
        "allele_frequency", "beta", "is_causal",
    ]
    assert len(variants) == 5000
    assert not variants.isna().any().any()
    assert variants.variant_id.is_unique
    assert not variants.duplicated(["chromosome", "position"]).any()

    for column in ("chromosome", "position"):
        assert pd.api.types.is_integer_dtype(variants[column])
    for column in ("allele_frequency", "beta"):
        assert pd.api.types.is_float_dtype(variants[column])
    assert pd.api.types.is_bool_dtype(variants.is_causal)

    assert variants.counted_allele.eq("A").all()
    assert variants.other_allele.eq("G").all()

    expected_coordinates = [
        (chromosome, index * 1000)
        for chromosome in range(1, 39)
        for index in range(1, (132 if chromosome <= 22 else 131) + 1)
    ]
    actual_coordinates = list(
        variants[["chromosome", "position"]]
        .itertuples(index=False, name=None)
    )
    assert actual_coordinates == expected_coordinates


def test_causal_variants_match_design(variants):
    causal = variants.loc[variants.is_causal]
    actual = list(
        causal[
            ["variant_id", "chromosome", "position",
             "allele_frequency", "beta"]
        ].itertuples(index=False, name=None)
    )
    assert actual == [
        ("causal001", 1, 66000, 0.10, 0.20),
        ("causal002", 2, 66000, 0.10, 0.35),
        ("causal003", 3, 66000, 0.30, 0.20),
        ("causal004", 4, 66000, 0.30, 0.35),
    ]


def test_null_variants_and_frequency_draws(variants):
    null = variants.loc[~variants.is_causal]
    assert null.variant_id.tolist() == [
        f"null{i:04d}" for i in range(1, 4997)
    ]
    assert null.beta.eq(0.0).all()

    seed = np.random.SeedSequence(20261202, spawn_key=(0,))
    expected = np.random.default_rng(seed).uniform(0.05, 0.50, 4996)
    np.testing.assert_array_equal(
        null.allele_frequency.to_numpy(), expected
    )


def test_reproducible_and_uses_supplied_rng():
    rng = np.random.default_rng(123)
    before = repr(rng.bit_generator.state)
    first = build_variant_table(rng)
    assert repr(rng.bit_generator.state) != before

    repeated = build_variant_table(np.random.default_rng(123))
    pd.testing.assert_frame_equal(first, repeated)

    different = build_variant_table(np.random.default_rng(456))
    pd.testing.assert_frame_equal(
        first.drop(columns="allele_frequency"),
        different.drop(columns="allele_frequency"),
    )
    assert not np.array_equal(
        first.loc[~first.is_causal, "allele_frequency"],
        different.loc[~different.is_causal, "allele_frequency"],
    )
