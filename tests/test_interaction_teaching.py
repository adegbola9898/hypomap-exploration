import numpy as np
import pandas as pd
import pytest

from interaction_simulation.teaching import build_teaching_panel


@pytest.fixture
def table():
    return pd.DataFrame({
        "G": [0, 1, 2, 1, 0, 2],
        "N": [0, 0, 0, 1, 1, 1],
        "Y": [0.2, -0.1, 0.8, 1.2, 0.4, 0.9],
    }, index=[9, 3, 8, 2, 7, 1])


def test_layout_and_original_data_are_preserved(table):
    before = table.copy(deep=True)
    panel = build_teaching_panel(table, scenario_id=0)
    variants = panel["variants"]
    genotypes = panel["genotypes"]

    assert variants.columns.tolist() == [
        "variant_id", "chromosome", "position",
        "counted_allele", "other_allele",
        "allele_frequency", "is_target",
    ]
    assert len(variants) == 5000
    assert variants.variant_id.is_unique
    assert variants.is_target.sum() == 1
    assert variants.counted_allele.eq("A").all()
    assert variants.other_allele.eq("G").all()

    expected_coordinates = [
        (chromosome, index * 1000)
        for chromosome in range(1, 39)
        for index in range(1, (132 if chromosome <= 22 else 131) + 1)
    ]
    assert list(
        variants[["chromosome", "position"]]
        .itertuples(index=False, name=None)
    ) == expected_coordinates

    target_index = np.flatnonzero(variants.is_target.to_numpy())[0]
    target = variants.iloc[target_index]
    assert target.variant_id == "target001"
    assert (target.chromosome, target.position) == (1, 66000)
    assert target.allele_frequency == 0.30

    assert genotypes.shape == (6, 5000)
    assert np.issubdtype(genotypes.dtype, np.integer)
    assert np.isin(genotypes, [0, 1, 2]).all()
    np.testing.assert_array_equal(
        genotypes[:, target_index], table.G.to_numpy()
    )
    pd.testing.assert_frame_equal(panel["table"], before)
    pd.testing.assert_frame_equal(table, before)

    panel["table"].iloc[0, 2] = 999.0
    pd.testing.assert_frame_equal(table, before)


def test_null_specification_and_genotypes_use_documented_streams(table):
    panel = build_teaching_panel(table, scenario_id=2)
    null_mask = ~panel["variants"].is_target.to_numpy()
    null = panel["variants"].loc[null_mask]

    assert null.variant_id.tolist() == [
        f"null{index:04d}" for index in range(1, 5000)
    ]
    frequency_rng = np.random.default_rng(
        np.random.SeedSequence(20261121, spawn_key=(2, 0))
    )
    frequencies = frequency_rng.uniform(0.05, 0.50, 4999)
    np.testing.assert_array_equal(null.allele_frequency, frequencies)

    genotype_rng = np.random.default_rng(
        np.random.SeedSequence(20261121, spawn_key=(2, 1, 2))
    )
    expected = genotype_rng.binomial(
        2, frequencies, size=(len(table), 4999)
    )
    np.testing.assert_array_equal(
        panel["genotypes"][:, null_mask], expected
    )


def test_reproducibility_and_scenario_separation(table):
    first = build_teaching_panel(table, scenario_id=0)
    repeated = build_teaching_panel(table, scenario_id=0)
    other = build_teaching_panel(table, scenario_id=1)

    pd.testing.assert_frame_equal(first["variants"], repeated["variants"])
    pd.testing.assert_frame_equal(first["variants"], other["variants"])
    np.testing.assert_array_equal(first["genotypes"], repeated["genotypes"])

    null_mask = ~first["variants"].is_target.to_numpy()
    assert not np.array_equal(
        first["genotypes"][:, null_mask],
        other["genotypes"][:, null_mask],
    )


@pytest.mark.parametrize("scenario_id", [-1, 3, True, 1.0, "A"])
def test_invalid_scenario_is_rejected(table, scenario_id):
    with pytest.raises(ValueError):
        build_teaching_panel(table, scenario_id=scenario_id)


@pytest.mark.parametrize("problem", ["missing_column", "bad_genotype", "missing_y"])
def test_invalid_input_is_rejected(table, problem):
    invalid = table.copy()
    if problem == "missing_column":
        invalid = invalid.drop(columns="N")
    elif problem == "bad_genotype":
        invalid.iloc[0, 0] = 3
    else:
        invalid.iloc[0, 2] = np.nan

    with pytest.raises(ValueError):
        build_teaching_panel(invalid, scenario_id=0)
