"""Synthetic genotypes for the controlled QC exercise."""

import numpy as np
import pandas as pd


def build_qc_example(rng):
    """Return baseline genotypes, modified genotypes and a change record."""
    sample_ids = [f"dog{i:03d}" for i in range(1, 201)]
    variant_ids = [f"snp{i:03d}" for i in range(1, 101)]

    clean = rng.binomial(2, 0.30, size=(200, 100))
    modified = clean.copy()

    # snp001: 40 missing calls, excluding dog001.
    missing_samples = rng.choice(np.arange(1, 200), size=40, replace=False)
    modified[missing_samples, 0] = -1

    # snp002: exactly one designated-allele copy, carried by dog002.
    modified[:, 1] = 0
    modified[1, 1] = 1

    # snp003: 100 homozygotes of each type, with no heterozygotes.
    zero_homozygotes = rng.choice(200, size=100, replace=False)
    modified[:, 2] = 2
    modified[zero_homozygotes, 2] = 0

    # dog001: 20 missing calls outside the three modified variants.
    missing_variants = rng.choice(np.arange(3, 100), size=20, replace=False)
    modified[0, missing_variants] = -1

    variant_reasons = {
        0: "variant_missingness",
        1: "rare_variant",
        2: "heterozygote_deficit",
    }
    records = []
    for row, column in np.argwhere(clean != modified):
        reason = variant_reasons.get(column, "sample_missingness")
        records.append({
            "sample_id": sample_ids[row],
            "variant_id": variant_ids[column],
            "original_dosage": int(clean[row, column]),
            "modified_dosage": int(modified[row, column]),
            "reason": reason,
        })

    changes = pd.DataFrame(
        records,
        columns=[
            "sample_id",
            "variant_id",
            "original_dosage",
            "modified_dosage",
            "reason",
        ],
    )

    return {
        "sample_ids": sample_ids,
        "variant_ids": variant_ids,
        "clean": clean,
        "modified": modified,
        "changes": changes,
    }
