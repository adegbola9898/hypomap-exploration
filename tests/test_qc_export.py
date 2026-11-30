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
