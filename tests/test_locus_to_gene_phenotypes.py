from copy import deepcopy

import numpy as np
import pandas as pd
import pytest

from interaction_simulation.locus_to_gene.phenotypes import (
    simulate_phenotypes,
)


GENES = [
    "NR5A2", "PTPRC", "ATP6V1G3", "NEK7",
    "LHX9", "DENND1B", "CRB1",
]


@pytest.fixture
def genotypes():
    table = np.zeros((6, 101), dtype=np.int64)
    table[:, 50] = [0, 1, 2, 0, 1, 2]
    table[:, 55] = [2, 0, 1, 1, 2, 0]
    return table


@pytest.mark.parametrize("scenario", ["A", "B", "C"])
def test_equations_alignment_and_input_preservation(genotypes, scenario):
    original = genotypes.copy()
    expression_rng = np.random.default_rng(123)
    trait_rng = np.random.default_rng(456)

    result = simulate_phenotypes(
        genotypes, np.int64(2), scenario, expression_rng, trait_rng
    )

    reference_expression_rng = np.random.default_rng(123)
    reference_trait_rng = np.random.default_rng(456)
    expected_expression = reference_expression_rng.normal(
        0.0, 1.0, size=(6, 7)
    )
    expected_expression[:, 5] += 0.60 * genotypes[:, 50]
    expected_expression[:, 4] += 0.60 * genotypes[:, 55]

    group = np.array([0, 0, 1, 1, 1, 1], dtype=np.int64)
    coefficient = 0.40 if scenario == "A" else 0.40 + 0.40 * group
    effector_column = 4 if scenario == "C" else 5
    expected_y = (
        0.30 * group
        + coefficient * expected_expression[:, effector_column]
        + reference_trait_rng.normal(0.0, 1.0, size=6)
    )

    assert set(result) == {"expression", "phenotypes"}
    expression = result["expression"]
    phenotypes = result["phenotypes"]
    assert isinstance(expression, pd.DataFrame)
    assert isinstance(phenotypes, pd.DataFrame)
    assert expression.columns.tolist() == GENES
    assert phenotypes.columns.tolist() == ["N", "Y"]

    expected_ids = [f"sample{i:06d}" for i in range(1, 7)]
    assert expression.index.tolist() == expected_ids
    assert expression.index.name == "IID"
    pd.testing.assert_index_equal(expression.index, phenotypes.index)

    assert all(pd.api.types.is_float_dtype(d) for d in expression.dtypes)
    assert pd.api.types.is_integer_dtype(phenotypes.N)
    assert pd.api.types.is_float_dtype(phenotypes.Y)
    np.testing.assert_array_equal(phenotypes.N, group)
    np.testing.assert_allclose(
        expression.to_numpy(), expected_expression, rtol=1e-14, atol=1e-14
    )
    np.testing.assert_allclose(
        phenotypes.Y, expected_y, rtol=1e-14, atol=1e-14
    )
    np.testing.assert_array_equal(genotypes, original)
    assert (
        expression_rng.bit_generator.state
        == reference_expression_rng.bit_generator.state
    )
    assert trait_rng.bit_generator.state == reference_trait_rng.bit_generator.state


def test_reproducibility_and_stream_separation(genotypes):
    def generate(scenario="B", trait_seed=456):
        return simulate_phenotypes(
            genotypes, 2, scenario,
            np.random.default_rng(123),
            np.random.default_rng(trait_seed),
        )

    first = generate()
    repeated = generate()
    for key in first:
        pd.testing.assert_frame_equal(first[key], repeated[key])

    changed_trait = generate(trait_seed=789)
    pd.testing.assert_frame_equal(
        first["expression"], changed_trait["expression"]
    )
    assert not np.array_equal(
        first["phenotypes"].Y, changed_trait["phenotypes"].Y
    )

    for scenario in ("A", "C"):
        changed_scenario = generate(scenario=scenario)
        pd.testing.assert_frame_equal(
            first["expression"], changed_scenario["expression"]
        )


@pytest.mark.parametrize(
    "case",
    [
        "not_array", "one_dimension", "wrong_columns", "empty",
        "float_genotypes", "boolean_genotypes", "negative_dosage",
        "large_dosage", "zero_intact", "all_intact",
        "boolean_intact", "numpy_boolean_intact", "float_intact",
        "unknown_scenario", "numeric_scenario",
        "bad_expression_rng", "bad_trait_rng", "shared_rng",
    ],
)
def test_invalid_inputs_preserve_rng_states(genotypes, case):
    expression_rng = np.random.default_rng(123)
    trait_rng = np.random.default_rng(456)
    expression_before = deepcopy(expression_rng.bit_generator.state)
    trait_before = deepcopy(trait_rng.bit_generator.state)

    args = {
        "genotypes": genotypes,
        "n_intact": 2,
        "scenario": "A",
        "expression_rng": expression_rng,
        "trait_rng": trait_rng,
    }

    if case == "not_array":
        args["genotypes"] = genotypes.tolist()
    elif case == "one_dimension":
        args["genotypes"] = genotypes[0]
    elif case == "wrong_columns":
        args["genotypes"] = genotypes[:, :-1]
    elif case == "empty":
        args["genotypes"] = genotypes[:0]
    elif case == "float_genotypes":
        args["genotypes"] = genotypes.astype(float)
    elif case == "boolean_genotypes":
        args["genotypes"] = genotypes.astype(bool)
    elif case in ("negative_dosage", "large_dosage"):
        invalid = genotypes.copy()
        invalid[0, 0] = -1 if case == "negative_dosage" else 3
        args["genotypes"] = invalid
    elif case == "zero_intact":
        args["n_intact"] = 0
    elif case == "all_intact":
        args["n_intact"] = len(genotypes)
    elif case == "boolean_intact":
        args["n_intact"] = True
    elif case == "numpy_boolean_intact":
        args["n_intact"] = np.bool_(True)
    elif case == "float_intact":
        args["n_intact"] = 2.0
    elif case == "unknown_scenario":
        args["scenario"] = "D"
    elif case == "numeric_scenario":
        args["scenario"] = 0
    elif case == "bad_expression_rng":
        args["expression_rng"] = None
    elif case == "bad_trait_rng":
        args["trait_rng"] = np.random.RandomState(456)
    elif case == "shared_rng":
        args["trait_rng"] = expression_rng

    with pytest.raises(ValueError):
        simulate_phenotypes(**args)

    assert expression_rng.bit_generator.state == expression_before
    assert trait_rng.bit_generator.state == trait_before
