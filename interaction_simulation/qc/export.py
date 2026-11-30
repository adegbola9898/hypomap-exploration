"""Export synthetic genotype dosages to PED/MAP files."""

from pathlib import Path

import numpy as np


def write_ped_map(genotypes, sample_ids, variant_ids, prefix):
    """Write ordered PED/MAP files and return their paths."""
    if not isinstance(genotypes, np.ndarray) or genotypes.ndim != 2:
        raise ValueError("Genotypes must be a two-dimensional NumPy array.")

    n_samples, n_variants = genotypes.shape
    if n_samples == 0 or n_variants == 0:
        raise ValueError("Both genotype dimensions must be nonzero.")

    if not np.issubdtype(genotypes.dtype, np.integer):
        raise ValueError("Genotypes must have an integer dtype.")
    if not np.isin(genotypes, [-1, 0, 1, 2]).all():
        raise ValueError("Genotypes must contain only -1, 0, 1 or 2.")

    for label, identifiers, expected in (
        ("Sample", sample_ids, n_samples),
        ("Variant", variant_ids, n_variants),
    ):
        if len(identifiers) != expected:
            raise ValueError(f"{label} identifier count does not match.")
        if any(
            not isinstance(identifier, str)
            or not identifier
            or any(character.isspace() for character in identifier)
            for identifier in identifiers
        ):
            raise ValueError(
                f"{label} identifiers must be nonempty strings "
                "without whitespace."
            )
        if len(set(identifiers)) != len(identifiers):
            raise ValueError(f"{label} identifiers must be unique.")

    prefix = Path(prefix)
    ped_path = Path(f"{prefix}.ped")
    map_path = Path(f"{prefix}.map")

    for path in (ped_path, map_path):
        if path.exists() or path.is_symlink():
            raise FileExistsError(f"Output already exists: {path}")

    allele_pairs = {
        -1: ("0", "0"),
        0: ("G", "G"),
        1: ("A", "G"),
        2: ("A", "A"),
    }

    prefix.parent.mkdir(parents=True, exist_ok=True)

    with ped_path.open("x", encoding="utf-8") as handle:
        for sample_id, row in zip(sample_ids, genotypes):
            fields = [sample_id, sample_id, "0", "0", "0", "-9"]
            for dosage in row:
                fields.extend(allele_pairs[int(dosage)])
            handle.write(" ".join(fields) + "\n")

    with map_path.open("x", encoding="utf-8") as handle:
        for position, variant_id in enumerate(variant_ids, start=1):
            handle.write(f"1 {variant_id} 0 {position * 1000}\n")

    return ped_path, map_path
