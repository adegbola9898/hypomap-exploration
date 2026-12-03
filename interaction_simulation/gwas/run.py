"""Run one reproducible simulated GWAS cohort."""

import hashlib
import io
import json
import shutil

import pandas as pd

from numbers import Integral
from pathlib import Path

import numpy as np


def run_cohort(
    variant_path, output_dir, *,
    n_samples, repetition, master_seed=20261202,
    plink="plink", plink2="plink2",
):
    """Generate, scan and validate one cohort; return its manifest."""
    for name, value in (
        ("n_samples", n_samples),
        ("repetition", repetition),
        ("master_seed", master_seed),
    ):
        if (
            isinstance(value, (bool, np.bool_))
            or not isinstance(value, Integral)
        ):
            raise ValueError(f"{name} must be an integer, excluding Booleans.")

    if n_samples not in (500, 2000):
        raise ValueError("n_samples must be 500 or 2000.")
    if not 0 <= repetition <= 99:
        raise ValueError("repetition must lie between 0 and 99.")
    if master_seed < 0:
        raise ValueError("master_seed must be nonnegative.")

    output_dir = Path(output_dir)
    if output_dir.exists() or output_dir.is_symlink():
        raise FileExistsError(f"Output already exists: {output_dir}")

    variant_path = Path(variant_path)
    reference_path = variant_path.parent / "n500_rep000_generation.json"
    with reference_path.open(encoding="utf-8") as handle:
        reference = json.load(handle)

    checksum_key = "interaction_simulation/gwas/evidence/variants.tsv"
    try:
        expected_checksum = reference["sha256"][checksum_key]
    except (KeyError, TypeError) as error:
        raise ValueError(
            "Reference manifest lacks the variant-table checksum."
        ) from error

    if (
        not isinstance(expected_checksum, str)
        or len(expected_checksum) != 64
        or any(character not in "0123456789abcdefABCDEF"
               for character in expected_checksum)
    ):
        raise ValueError("Invalid variant-table checksum in reference manifest.")

    variant_bytes = variant_path.read_bytes()
    actual_checksum = hashlib.sha256(variant_bytes).hexdigest()
    if actual_checksum != expected_checksum.lower():
        raise ValueError("Variant-table checksum mismatch.")

    variants = pd.read_csv(
        io.BytesIO(variant_bytes), sep="\t"
    )
    required = {
        "variant_id", "chromosome", "position", "counted_allele",
        "other_allele", "allele_frequency", "beta", "is_causal",
    }
    if len(variants) != 5000 or not required.issubset(variants.columns):
        raise ValueError("Variant table must contain 5000 rows and required columns.")
    if variants[list(required)].isna().any().any():
        raise ValueError("Variant table contains missing values.")

    identifiers = variants["variant_id"].tolist()
    if (
        any(
            not isinstance(value, str)
            or not value
            or any(character.isspace() for character in value)
            for value in identifiers
        )
        or len(set(identifiers)) != 5000
    ):
        raise ValueError("Variant identifiers must be valid and unique.")

    for column in ("chromosome", "position"):
        if not pd.api.types.is_integer_dtype(variants[column]):
            raise ValueError(f"Variant {column} must have integer dtype.")

    if (
        not variants["chromosome"].between(1, 38).all()
        or not variants["position"].gt(0).all()
        or variants.duplicated(["chromosome", "position"]).any()
    ):
        raise ValueError("Variant coordinates are invalid or duplicated.")

    if (
        not variants["counted_allele"].eq("A").all()
        or not variants["other_allele"].eq("G").all()
    ):
        raise ValueError("Variant alleles must use A-counting and G as the other allele.")

    for column in ("allele_frequency", "beta"):
        values = variants[column]
        if (
            not pd.api.types.is_numeric_dtype(values)
            or pd.api.types.is_bool_dtype(values)
            or not np.isfinite(values.to_numpy()).all()
        ):
            raise ValueError(f"Variant {column} must contain finite numeric values.")

    if not variants["allele_frequency"].between(
        0, 1, inclusive="neither"
    ).all():
        raise ValueError("Variant frequencies must lie strictly between 0 and 1.")
    if not pd.api.types.is_bool_dtype(variants["is_causal"]):
        raise ValueError("Variant causal labels must have Boolean dtype.")

    expected_causal = {
        "causal001": (1, 66000, 0.10, 0.20),
        "causal002": (2, 66000, 0.10, 0.35),
        "causal003": (3, 66000, 0.30, 0.20),
        "causal004": (4, 66000, 0.30, 0.35),
    }
    causal = variants.loc[variants["is_causal"]]
    observed_causal = {
        row.variant_id: (
            row.chromosome, row.position, row.allele_frequency, row.beta
        )
        for row in causal.itertuples(index=False)
    }
    if observed_causal != expected_causal:
        raise ValueError("Variant table does not match the four causal specifications.")
    if not variants.loc[~variants["is_causal"], "beta"].eq(0).all():
        raise ValueError("Null variants must have zero effects.")

    resolved_executables = {}
    for name, executable in (("plink", plink), ("plink2", plink2)):
        resolved = shutil.which(str(executable))
        if resolved is None:
            raise FileNotFoundError(f"{name} executable not found: {executable}")
        resolved_executables[name] = str(Path(resolved).resolve())

    import platform
    import subprocess
    from datetime import datetime, timezone
    from importlib.metadata import version

    from interaction_simulation.gwas.cohort import simulate_cohort
    from interaction_simulation.qc.export import write_ped_map

    repo_root = Path(__file__).resolve().parents[2]

    def git_query(arguments):
        return subprocess.run(
            ["git", *arguments],
            cwd=repo_root,
            check=True,
            capture_output=True,
            text=True,
        ).stdout.strip()

    git_record = {
        "commit": git_query(["rev-parse", "HEAD"]),
        "status": git_query(["status", "--porcelain"]).splitlines(),
    }
    tool_versions = {}
    for name, executable in resolved_executables.items():
        result = subprocess.run(
            [executable, "--version"],
            check=True, capture_output=True, text=True,
        )
        tool_versions[name] = (result.stdout or result.stderr).strip()

    n_samples = int(n_samples)
    repetition = int(repetition)
    master_seed = int(master_seed)
    stream_key = [1, n_samples, repetition]
    rng = np.random.default_rng(
        np.random.SeedSequence(master_seed, spawn_key=tuple(stream_key))
    )
    cohort = simulate_cohort(variants, n_samples, rng, residual_sd=1.0)

    output_dir = output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=False)
    prefix = output_dir / "cohort"
    binary_prefix = output_dir / "cohort_binary"
    scan_prefix = output_dir / "scan"

    write_ped_map(
        cohort["genotypes"],
        cohort["sample_ids"],
        cohort["variant_ids"],
        prefix,
        chromosomes=variants["chromosome"].to_numpy(),
        positions=variants["position"].to_numpy(),
    )
    phenotype_path = output_dir / "phenotypes.tsv"
    cohort["phenotypes"][["FID", "IID", "Y"]].to_csv(
        phenotype_path, sep="\t", index=False
    )
    cohort["phenotypes"].to_csv(
        output_dir / "phenotype_components.tsv", sep="\t", index=False
    )
    np.save(
        output_dir / "genotypes.npy",
        cohort["genotypes"],
        allow_pickle=False,
    )

    commands = [
        [
            resolved_executables["plink"],
            "--file", str(prefix),
            "--dog", "--make-bed",
            "--out", str(binary_prefix),
        ],
        [
            resolved_executables["plink2"],
            "--bfile", str(binary_prefix),
            "--dog",
            "--pheno", str(phenotype_path),
            "--pheno-name", "Y",
            "--glm", "allow-no-covars",
            "--out", str(scan_prefix),
        ],
    ]

    for index, command in enumerate(commands, start=1):
        # Persist console output even when the command fails.
        with (output_dir / f"command_{index}.stdout.txt").open("w") as stdout:
            with (output_dir / f"command_{index}.stderr.txt").open("w") as stderr:
                subprocess.run(
                    command, check=True, text=True,
                    stdout=stdout, stderr=stderr,
                )

    expected_ids = [
        (sample, sample) for sample in cohort["sample_ids"]
    ]
    fam_rows = [
        line.split()
        for line in Path(f"{binary_prefix}.fam").read_text().splitlines()
        if line.strip()
    ]
    if any(len(row) != 6 for row in fam_rows):
        raise ValueError("Invalid binary sample-file format.")
    if [tuple(row[:2]) for row in fam_rows] != expected_ids:
        raise ValueError("Binary sample identifiers or order differ.")

    phenotypes = pd.read_csv(phenotype_path, sep="\t")
    if list(
        phenotypes[["FID", "IID"]].itertuples(index=False, name=None)
    ) != expected_ids:
        raise ValueError("Phenotype identifiers or order differ.")

    result_path = Path(f"{scan_prefix}.Y.glm.linear")
    results = pd.read_csv(result_path, sep=r"\s+")
    required_results = {
        "#CHROM", "POS", "ID", "A1", "TEST",
        "OBS_CT", "BETA", "SE", "P", "ERRCODE",
    }
    if not required_results.issubset(results.columns):
        raise ValueError("Association results lack required columns.")
    if len(results) != 5000 or not results["TEST"].eq("ADD").all():
        raise ValueError("Expected exactly 5000 additive results.")
    if (
        not results["ID"].is_unique
        or set(results["ID"]) != set(variants["variant_id"])
    ):
        raise ValueError("Association variant identifiers differ.")
    if not results["OBS_CT"].eq(n_samples).all():
        raise ValueError("Unexpected association sample counts.")
    if not results["ERRCODE"].eq(".").all():
        raise ValueError("Association results contain fit errors.")
    if not results["A1"].isin(["A", "G"]).all():
        raise ValueError("Unexpected tested alleles.")

    numeric = results[["BETA", "SE", "P"]].apply(
        pd.to_numeric, errors="raise"
    )
    if (
        not np.isfinite(numeric.to_numpy()).all()
        or not numeric["SE"].gt(0).all()
        or not numeric["P"].between(0, 1).all()
    ):
        raise ValueError("Invalid association regression statistics.")

    aligned = results.set_index("ID").loc[variants["variant_id"]]
    if (
        not np.array_equal(
            aligned["#CHROM"].to_numpy(), variants["chromosome"].to_numpy()
        )
        or not np.array_equal(
            aligned["POS"].to_numpy(), variants["position"].to_numpy()
        )
    ):
        raise ValueError("Association coordinates differ from the specification.")

    def file_sha256(path):
        digest = hashlib.sha256()
        with path.open("rb") as handle:
            for block in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(block)
        return digest.hexdigest()

    manifest = {
        "status": "complete",
        "n_samples": n_samples,
        "n_variants": len(variants),
        "master_seed": master_seed,
        "repetition": repetition,
        "stream_key": stream_key,
        "residual_sd": 1.0,
        "variant_file": str(variant_path.resolve()),
        "variant_sha256": actual_checksum,
        "git": git_record,
        "software_versions": {
            "python": platform.python_version(),
            "numpy": version("numpy"),
            "pandas": version("pandas"),
        },
        "tool_versions": tool_versions,
        "commands": commands,
        "validation": {
            "sample_alignment": "passed",
            "association_results": "passed",
        },
        "output_sha256": {
            str(path.relative_to(output_dir)): file_sha256(path)
            for path in sorted(output_dir.iterdir())
            if path.is_file()
        },
        "completed_at_utc": datetime.now(timezone.utc).isoformat(),
    }
    # Prepare JSON before opening the completion record.
    manifest_text = json.dumps(manifest, indent=2) + "\n"
    with (output_dir / "completion.json").open("x") as handle:
        handle.write(manifest_text)

    return manifest
