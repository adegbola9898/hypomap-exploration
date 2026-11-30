import numpy as np
import pandas as pd
import pytest

from interaction_simulation.qc.generate import build_qc_example


@pytest.fixture
def example():
    return build_qc_example(np.random.default_rng(20261201))


def test_structure_and_genotype_values(example):
    assert list(example["sample_ids"]) == [
        f"dog{i:03d}" for i in range(1, 201)
    ]
    assert list(example["variant_ids"]) == [
        f"snp{i:03d}" for i in range(1, 101)
    ]

    for name, allowed in (
        ("clean", [0, 1, 2]),
        ("modified", [-1, 0, 1, 2]),
    ):
        matrix = example[name]
        assert matrix.shape == (200, 100)
        assert np.issubdtype(matrix.dtype, np.integer)
        assert np.isin(matrix, allowed).all()

    assert not np.shares_memory(example["clean"], example["modified"])


def test_same_seed_reproduces_outputs():
    first = build_qc_example(np.random.default_rng(123))
    second = build_qc_example(np.random.default_rng(123))

    assert list(first["sample_ids"]) == list(second["sample_ids"])
    assert list(first["variant_ids"]) == list(second["variant_ids"])
    for name in ("clean", "modified"):
        np.testing.assert_array_equal(first[name], second[name])
    pd.testing.assert_frame_equal(first["changes"], second["changes"])


def test_supplied_rng_advances():
    rng = np.random.default_rng(456)
    before = repr(rng.bit_generator.state)
    build_qc_example(rng)
    assert repr(rng.bit_generator.state) != before


def test_deliberate_modification_patterns(example):
    clean = example["clean"]
    modified = example["modified"]

    # snp001: 40 missing individuals, excluding dog001.
    assert np.count_nonzero(modified[:, 0] == -1) == 40
    assert modified[0, 0] == clean[0, 0]
    observed = modified[:, 0] != -1
    np.testing.assert_array_equal(
        modified[observed, 0], clean[observed, 0]
    )

    # snp002: one designated-allele copy, in dog002.
    expected_rare = np.zeros(200, dtype=int)
    expected_rare[1] = 1
    np.testing.assert_array_equal(modified[:, 1], expected_rare)

    # snp003: equal numbers of the two homozygotes.
    assert np.count_nonzero(modified[:, 2] == 0) == 100
    assert np.count_nonzero(modified[:, 2] == 2) == 100

    # dog001: 20 missing calls among otherwise unmodified variants.
    assert np.count_nonzero(modified[0, 3:] == -1) == 20
    observed = modified[0, 3:] != -1
    np.testing.assert_array_equal(
        modified[0, 3:][observed], clean[0, 3:][observed]
    )

    # No other entries in this region may change.
    np.testing.assert_array_equal(modified[1:, 3:], clean[1:, 3:])
    assert np.count_nonzero(modified == -1) == 60


def test_change_record_matches_every_changed_entry(example):
    clean = example["clean"]
    modified = example["modified"]
    changes = example["changes"]

    assert changes.columns.tolist() == [
        "sample_id", "variant_id", "original_dosage",
        "modified_dosage", "reason",
    ]
    assert not changes.duplicated(["sample_id", "variant_id"]).any()
    assert not changes.isna().any().any()

    expected = []
    for row, column in np.argwhere(clean != modified):
        if column == 0:
            reason = "variant_missingness"
        elif column == 1:
            reason = "rare_variant"
        elif column == 2:
            reason = "heterozygote_deficit"
        else:
            assert row == 0
            reason = "sample_missingness"

        expected.append((
            example["sample_ids"][row],
            example["variant_ids"][column],
            int(clean[row, column]),
            int(modified[row, column]),
            reason,
        ))

    assert list(changes.itertuples(index=False, name=None)) == expected
