"""Variant specification for the simulated GWAS."""

import pandas as pd


def build_variant_table(rng):
    """Return the ordered 5,000-variant simulation specification."""
    causal_settings = {
        (1, 66000): ("causal001", 0.10, 0.20),
        (2, 66000): ("causal002", 0.10, 0.35),
        (3, 66000): ("causal003", 0.30, 0.20),
        (4, 66000): ("causal004", 0.30, 0.35),
    }
    null_frequencies = rng.uniform(0.05, 0.50, size=4996)
    null_index = 0
    records = []

    for chromosome in range(1, 39):
        n_variants = 132 if chromosome <= 22 else 131

        for index in range(1, n_variants + 1):
            position = index * 1000
            causal = causal_settings.get((chromosome, position))

            if causal is not None:
                variant_id, frequency, beta = causal
                is_causal = True
            else:
                variant_id = f"null{null_index + 1:04d}"
                frequency = float(null_frequencies[null_index])
                beta = 0.0
                is_causal = False
                null_index += 1

            records.append({
                "variant_id": variant_id,
                "chromosome": chromosome,
                "position": position,
                "counted_allele": "A",
                "other_allele": "G",
                "allele_frequency": frequency,
                "beta": beta,
                "is_causal": is_causal,
            })

    return pd.DataFrame(records)
