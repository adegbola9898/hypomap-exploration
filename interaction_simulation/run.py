"""Run the predefined interaction simulation batches."""

import hashlib
import json
import platform
import subprocess
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd

from interaction_simulation.models import fit_models
from interaction_simulation.simulation import simulate_dataset


def run_batch(output_dir, *, stage="pilot"):
    """Run a pilot or final batch and return its completion manifest."""
    if not isinstance(stage, str) or stage not in ("pilot", "final"):
        raise ValueError("stage must be 'pilot' or 'final'.")

    output = Path(output_dir)
    if output.exists() or output.is_symlink():
        raise FileExistsError(f"Output already exists: {output}")

    stage_id, repetitions = (0, 20) if stage == "pilot" else (1, 1000)
    master_seed = 20261121
    effects = ["intact", "neutered", "interaction"]
    settings = {}
    truths = {}
    for scenario, n0, n1, interaction in (
        ("A", 200, 2000, 0.0),
        ("B", 2000, 2000, 0.20),
        ("C", 200, 200, 0.20),
    ):
        settings[scenario] = {
            "n_intact": n0,
            "n_neutered": n1,
            "allele_frequency": 0.30,
            "intercept": 0.0,
            "beta_g": 0.15,
            "beta_n": 0.30,
            "beta_gn": interaction,
            "residual_sd": 1.0,
        }
        truths[scenario] = [0.15, 0.15 + interaction, interaction]

    repo = Path(__file__).resolve().parents[1]

    def git_output(*arguments):
        return subprocess.run(
            ["git", *arguments],
            cwd=repo, check=True, capture_output=True, text=True,
        ).stdout.strip()

    provenance = {
        "stage": stage,
        "stage_id": stage_id,
        "master_seed": master_seed,
        "repetitions_per_scenario": repetitions,
        "scenario_ids": {"A": 0, "B": 1, "C": 2},
        "stream_scheme": "(stage_id, scenario_id, repetition)",
        "settings": settings,
        "git": {
            "commit": git_output("rev-parse", "HEAD"),
            "status": git_output(
                "status", "--porcelain", "--untracked-files=all"
            ).splitlines(),
        },
        "software_versions": {
            "python": platform.python_version(),
            **{
                name: version(name)
                for name in ("numpy", "pandas", "scipy", "statsmodels")
            },
        },
        "started_at_utc": datetime.now(timezone.utc).isoformat(),
    }

    def write_json(name, record):
        with (output / name).open("x", encoding="utf-8") as handle:
            json.dump(record, handle, indent=2, allow_nan=False)
            handle.write("\n")

    output.mkdir(parents=True, exist_ok=False)
    write_json("started.json", provenance)
    records = []
    scenario = None
    repetition = None
    stream_key = None

    try:
        for scenario_id, scenario in enumerate(("A", "B", "C")):
            config = settings[scenario]
            expected_n = [
                config["n_intact"],
                config["n_neutered"],
                config["n_intact"] + config["n_neutered"],
            ]

            for repetition in range(repetitions):
                stream_key = [stage_id, scenario_id, repetition]
                rng = np.random.default_rng(
                    np.random.SeedSequence(
                        master_seed, spawn_key=tuple(stream_key)
                    )
                )
                table = simulate_dataset(config, rng)
                result = fit_models(table)

                if result.effect.tolist() != effects:
                    raise ValueError("Unexpected model rows or order.")
                if result.n.tolist() != expected_n:
                    raise ValueError("Unexpected model sample counts.")

                numeric = result[[
                    "estimate", "standard_error", "ci_lower",
                    "ci_upper", "p_value",
                ]].to_numpy(dtype=float)
                if not np.isfinite(numeric).all():
                    raise ValueError("Nonfinite inference output.")
                if (
                    not result.standard_error.gt(0).all()
                    or not result.p_value.between(0, 1).all()
                    or not result.ci_lower.le(result.estimate).all()
                    or not result.ci_upper.ge(result.estimate).all()
                ):
                    raise ValueError("Invalid inference output.")

                expected_frequencies = [
                    table.loc[table.N == label, "G"].mean() / 2
                    for label in (0, 1)
                ]
                np.testing.assert_allclose(
                    result.allele_frequency.iloc[:2],
                    expected_frequencies,
                    rtol=1e-12, atol=1e-12,
                )
                if not pd.isna(result.allele_frequency.iloc[2]):
                    raise ValueError("Interaction frequency must be missing.")

                np.testing.assert_allclose(
                    result.estimate.iloc[2],
                    result.estimate.iloc[1] - result.estimate.iloc[0],
                    rtol=1e-8, atol=1e-10,
                )

                result = result.copy()
                result["stage"] = stage
                result["scenario"] = scenario
                result["repetition"] = repetition
                result["true_effect"] = truths[scenario]
                records.append(result)

        results = pd.concat(records, ignore_index=True)
        keys = ["scenario", "repetition", "effect"]
        expected_keys = {
            (label, index, effect)
            for label in ("A", "B", "C")
            for index in range(repetitions)
            for effect in effects
        }
        observed_keys = set(
            results[keys].itertuples(index=False, name=None)
        )
        if results.duplicated(keys).any() or observed_keys != expected_keys:
            raise ValueError("Batch contains missing or duplicate model records.")

        path = output / "results.tsv"
        results.to_csv(path, sep="\t", index=False)
        manifest = {
            **provenance,
            "status": "complete",
            "n_runs": 3 * repetitions,
            "n_rows": len(results),
            "validation": {
                "model_outputs": "passed",
                "sample_counts": "passed",
                "allele_frequencies": "passed",
                "slope_difference": "passed",
                "completeness": "passed",
            },
            "results_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "completed_at_utc": datetime.now(timezone.utc).isoformat(),
        }
        write_json("completion.json", manifest)
        return manifest

    except Exception as error:
        failure = {
            **provenance,
            "status": "failed",
            "scenario": scenario,
            "repetition": repetition,
            "stream_key": stream_key,
            "completed_model_rows": sum(len(frame) for frame in records),
            "error": f"{type(error).__name__}: {error}",
            "failed_at_utc": datetime.now(timezone.utc).isoformat(),
        }
        if records:
            pd.concat(records, ignore_index=True).to_csv(
                output / "partial_results.tsv", sep="\t", index=False
            )
        write_json("failure.json", failure)
        raise RuntimeError(
            f"{stage} batch failed at scenario {scenario}, "
            f"repetition {repetition}; see {output / 'failure.json'}"
        ) from error
