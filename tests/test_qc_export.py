import numpy as np
import pytest

from interaction_simulation.qc.export import write_ped_map


def test_exact_export_and_unchanged_inputs(tmp_path):
    genotypes = np.array([[0, 1], [2, -1]], dtype=int)
    original = genotypes.copy()
    samples = ["dogB", "dogA"]
    variants = ["snpZ", "snpX"]
    prefix = tmp_path / "nested" / "example.v1"

    ped, map_path = write_ped_map(genotypes, samples, variants, prefix)

    assert ped == prefix.parent / "example.v1.ped"
    assert map_path == prefix.parent / "example.v1.map"
    assert [line.split() for line in ped.read_text().splitlines()] == [
        ["dogB", "dogB", "0", "0", "0", "-9", "G", "G", "A", "G"],
        ["dogA", "dogA", "0", "0", "0", "-9", "A", "A", "0", "0"],
    ]
    assert [line.split() for line in map_path.read_text().splitlines()] == [
        ["1", "snpZ", "0", "1000"],
        ["1", "snpX", "0", "2000"],
    ]
    np.testing.assert_array_equal(genotypes, original)
    assert samples == ["dogB", "dogA"]
    assert variants == ["snpZ", "snpX"]


@pytest.mark.parametrize(
    "genotypes,samples,variants",
    [
        (np.array([0, 1]), ["dog1"], ["snp1", "snp2"]),
        (np.zeros((0, 1), dtype=int), [], ["snp1"]),
        (np.zeros((1, 0), dtype=int), ["dog1"], []),
        (np.array([[0.0]]), ["dog1"], ["snp1"]),
        (np.array([[True]]), ["dog1"], ["snp1"]),
        (np.array([[3]]), ["dog1"], ["snp1"]),
        (np.array([[-2]]), ["dog1"], ["snp1"]),
        (np.array([[0]]), [], ["snp1"]),
        (np.array([[0]]), ["dog1"], []),
        (np.array([[0], [1]]), ["dog1", "dog1"], ["snp1"]),
        (np.array([[0, 1]]), ["dog1"], ["snp1", "snp1"]),
        (np.array([[0]]), [""], ["snp1"]),
        (np.array([[0]]), ["dog 1"], ["snp1"]),
        (np.array([[0]]), ["dog1"], ["snp\t1"]),
        (np.array([[0]]), [1], ["snp1"]),
        (np.array([[0]]), ["dog1"], [""]),
        (np.array([[0]]), ["dog1"], [None]),
    ],
)
def test_invalid_inputs_write_no_files(
    tmp_path, genotypes, samples, variants
):
    prefix = tmp_path / "invalid"

    with pytest.raises(ValueError):
        write_ped_map(genotypes, samples, variants, prefix)

    assert not (tmp_path / "invalid.ped").exists()
    assert not (tmp_path / "invalid.map").exists()


@pytest.mark.parametrize("existing_suffix", [".ped", ".map"])
def test_existing_file_is_preserved(tmp_path, existing_suffix):
    prefix = tmp_path / "example"
    existing = tmp_path / f"example{existing_suffix}"
    existing.write_text("Keep this original content.\n")

    with pytest.raises(FileExistsError):
        write_ped_map(
            np.array([[0]]), ["dog1"], ["snp1"], prefix
        )

    assert existing.read_text() == "Keep this original content.\n"
    other_suffix = ".map" if existing_suffix == ".ped" else ".ped"
    assert not (tmp_path / f"example{other_suffix}").exists()


def test_explicit_coordinates_preserve_order_and_inputs(tmp_path):
    genotypes = np.array([[0, 1, 2]], dtype=int)
    chromosomes = [38, 1, 1]
    positions = [1000, 2000, 1000]

    ped, map_path = write_ped_map(
        genotypes,
        ["dog1"],
        ["vZ", "vA", "vM"],
        tmp_path / "explicit",
        chromosomes=chromosomes,
        positions=positions,
    )

    assert [line.split() for line in map_path.read_text().splitlines()] == [
        ["38", "vZ", "0", "1000"],
        ["1", "vA", "0", "2000"],
        ["1", "vM", "0", "1000"],
    ]
    assert ped.read_text().split() == [
        "dog1", "dog1", "0", "0", "0", "-9",
        "G", "G", "A", "G", "A", "A",
    ]
    assert chromosomes == [38, 1, 1]
    assert positions == [1000, 2000, 1000]
    np.testing.assert_array_equal(genotypes, [[0, 1, 2]])


def test_numpy_integer_coordinates_are_accepted(tmp_path):
    _, map_path = write_ped_map(
        np.array([[1, 2]]),
        ["dog1"],
        ["v1", "v2"],
        tmp_path / "numpy_coordinates",
        chromosomes=np.array([1, 38], dtype=np.int64),
        positions=np.array([1000, 2000], dtype=np.int64),
    )

    assert [line.split() for line in map_path.read_text().splitlines()] == [
        ["1", "v1", "0", "1000"],
        ["38", "v2", "0", "2000"],
    ]


@pytest.mark.parametrize(
    "chromosomes,positions",
    [
        ([1, 2], None),
        (None, [1000, 2000]),
        ([1], [1000, 2000]),
        ([1, 2], [1000]),
        ([[1, 2]], [1000, 2000]),
        ([1, 2], [[1000, 2000]]),
        (1, [1000, 2000]),
        ([1, 2], 1000),
        ([0, 2], [1000, 2000]),
        ([1, 39], [1000, 2000]),
        ([True, 2], [1000, 2000]),
        ([1.0, 2], [1000, 2000]),
        (["1", 2], [1000, 2000]),
        ([1, 2], [0, 2000]),
        ([1, 2], [-1, 2000]),
        ([1, 2], [True, 2000]),
        ([1, 2], [1000.0, 2000]),
        ([1, 2], [np.nan, 2000]),
        ([1, 1], [1000, 1000]),
    ],
)
def test_invalid_coordinates_write_no_files(
    tmp_path, chromosomes, positions
):
    with pytest.raises(ValueError):
        write_ped_map(
            np.array([[0, 1]]),
            ["dog1"],
            ["v1", "v2"],
            tmp_path / "invalid_coordinates",
            chromosomes=chromosomes,
            positions=positions,
        )

    assert not (tmp_path / "invalid_coordinates.ped").exists()
    assert not (tmp_path / "invalid_coordinates.map").exists()
