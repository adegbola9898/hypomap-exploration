from copy import deepcopy

import numpy as np
import pandas as pd
import pytest

from interaction_simulation.locus_to_gene.genotypes import simulate_genotypes


@pytest.mark.parametrize("n_samples", [1, np.int64(8)])
def test_schema_layout_and_allele_counts(n_samples):
    result = simulate_genotypes(n_samples, np.random.default_rng(123))

    assert set(result) == {"variants", "haplotypes", "genotypes"}
    variants = result["variants"]
    haplotypes = result["haplotypes"]
    genotypes = result["genotypes"]

    assert isinstance(variants, pd.DataFrame)
    assert variants.columns.tolist() == [
        "variant_id", "chromosome", "position",
        "counted_allele", "other_allele", "allele_frequency",
    ]
    assert len(variants) == 101
    assert not variants.isna().any().any()
    assert variants.variant_id.tolist() == [
        f"SIM{i:04d}" for i in range(1, 102)
    ]
    assert variants.variant_id.is_unique
    assert variants.chromosome.eq(7).all()
    assert pd.api.types.is_integer_dtype(variants.chromosome)
    assert pd.api.types.is_integer_dtype(variants.position)

    expected_positions = [
        3062016 + (j * 2217185) // 100 for j in range(101)
    ]
    assert variants.position.tolist() == expected_positions
    assert variants.position.iloc[-1] == 5279201
    assert variants.position.is_unique
    assert variants.counted_allele.eq("A").all()
    assert variants.other_allele.eq("G").all()
    assert variants.allele_frequency.eq(0.30).all()

    assert isinstance(haplotypes, np.ndarray)
    assert isinstance(genotypes, np.ndarray)
    assert haplotypes.shape == (int(n_samples), 2, 101)
    assert genotypes.shape == (int(n_samples), 101)
    assert haplotypes.dtype == np.dtype("int64")
    assert genotypes.dtype == np.dtype("int64")
    assert np.isin(haplotypes, [0, 1]).all()
    assert np.isin(genotypes, [0, 1, 2]).all()
    np.testing.assert_array_equal(genotypes, haplotypes.sum(axis=1))


def test_reproducible_with_supplied_rng():
    rng = np.random.default_rng(456)
    before = deepcopy(rng.bit_generator.state)
    first = simulate_genotypes(12, rng)

    assert rng.bit_generator.state != before

    repeated = simulate_genotypes(12, np.random.default_rng(456))
    pd.testing.assert_frame_equal(first["variants"], repeated["variants"])
    for key in ("haplotypes", "genotypes"):
        np.testing.assert_array_equal(first[key], repeated[key])


def test_documented_haplotype_process_and_rng_consumption():
    n_samples = 10
    reference_rng = np.random.default_rng(789)
    previous = reference_rng.binomial(
        1, 0.30, size=(n_samples, 2)
    )
    columns = [previous.copy()]

    for _ in range(100):
        retain = reference_rng.random(size=(n_samples, 2)) < 0.98
        replacement = reference_rng.binomial(
            1, 0.30, size=(n_samples, 2)
        )
        previous = np.where(retain, previous, replacement)
        columns.append(previous.copy())

    expected = np.stack(columns, axis=2)

    rng = np.random.default_rng(789)
    result = simulate_genotypes(n_samples, rng)

    np.testing.assert_array_equal(result["haplotypes"], expected)
    np.testing.assert_array_equal(
        result["genotypes"], expected.sum(axis=1)
    )
    assert rng.bit_generator.state == reference_rng.bit_generator.state


@pytest.mark.parametrize(
    "n_samples",
    [0, -1, True, np.bool_(False), 1.0, 1.5, "10", None],
)
def test_invalid_sample_count_preserves_rng(n_samples):
    rng = np.random.default_rng(321)
    before = deepcopy(rng.bit_generator.state)

    with pytest.raises(ValueError):
        simulate_genotypes(n_samples, rng)

    assert rng.bit_generator.state == before


@pytest.mark.parametrize("rng", [None, 123, np.random.RandomState(123)])
def test_invalid_rng_is_rejected(rng):
    with pytest.raises(ValueError):
        simulate_genotypes(5, rng)
