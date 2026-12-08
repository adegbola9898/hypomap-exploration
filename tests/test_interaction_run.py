import hashlib
import json

import numpy as np
import pandas as pd
import pytest

import interaction_simulation.run as runner
from interaction_simulation.models import fit_models
from interaction_simulation.simulation import simulate_dataset


@pytest.mark.parametrize("stage", ["unknown", "", 0, True, None])
def test_invalid_stage_creates_no_output(tmp_path, stage):
    output = tmp_path / "batch"
    with pytest.raises(ValueError):
        runner.run_batch(output, stage=stage)
    assert not output.exists()


def test_existing_directory_is_preserved(tmp_path):
    output = tmp_path / "batch"
    output.mkdir()
    sentinel = output / "keep.txt"
    sentinel.write_text("preserve me")

    with pytest.raises(FileExistsError):
        runner.run_batch(output)

    assert sentinel.read_text() == "preserve me"
    assert list(output.iterdir()) == [sentinel]


def test_pilot_records_all_runs_and_reproduces_fixed_stream(tmp_path):
    output = tmp_path / "pilot"
    returned = runner.run_batch(output, stage="pilot")

    manifest = json.loads((output / "completion.json").read_text())
    assert returned == manifest
    assert manifest["status"] == "complete"
    assert manifest["stage"] == "pilot"
    assert manifest["stage_id"] == 0
    assert manifest["master_seed"] == 20261121
    assert manifest["repetitions_per_scenario"] == 20
    assert manifest["n_runs"] == 60
    assert manifest["n_rows"] == 180
    assert manifest["git"]["commit"]
    assert "status" in manifest["git"]
    assert {"python", "numpy", "pandas", "statsmodels"} <= set(
        manifest["software_versions"]
    )
    assert set(manifest["settings"]) == {"A", "B", "C"}

    path = output / "results.tsv"
    assert manifest["results_sha256"] == hashlib.sha256(
        path.read_bytes()
    ).hexdigest()
    assert not (output / "failure.json").exists()

    results = pd.read_csv(path, sep="\t")
    assert len(results) == 180
    assert results.stage.eq("pilot").all()
    keys = ["scenario", "repetition", "effect"]
    assert not results.duplicated(keys).any()

    expected_keys = {
        (scenario, repetition, effect)
        for scenario in ("A", "B", "C")
        for repetition in range(20)
        for effect in ("intact", "neutered", "interaction")
    }
    assert set(results[keys].itertuples(index=False, name=None)) == expected_keys

    sizes = {"A": (200, 2000), "B": (2000, 2000), "C": (200, 200)}
    truths = {
        "A": (0.15, 0.15, 0.0),
        "B": (0.15, 0.35, 0.20),
        "C": (0.15, 0.35, 0.20),
    }
    effects = ["intact", "neutered", "interaction"]
    for (scenario, repetition), rows in results.groupby(
        ["scenario", "repetition"]
    ):
        ordered = rows.set_index("effect").loc[effects]
        intact, neutered = sizes[scenario]
        assert ordered.n.tolist() == [intact, neutered, intact + neutered]
        np.testing.assert_allclose(ordered.true_effect, truths[scenario])
        assert ordered.loc["interaction", "estimate"] == pytest.approx(
            ordered.loc["neutered", "estimate"]
            - ordered.loc["intact", "estimate"],
            rel=1e-8, abs=1e-10,
        )

    # Independently reconstruct scenario A, pilot repetition 0.
    settings = {
        "n_intact": 200,
        "n_neutered": 2000,
        "allele_frequency": 0.30,
        "intercept": 0.0,
        "beta_g": 0.15,
        "beta_n": 0.30,
        "beta_gn": 0.0,
        "residual_sd": 1.0,
    }
    rng = np.random.default_rng(
        np.random.SeedSequence(20261121, spawn_key=(0, 0, 0))
    )
    expected = fit_models(simulate_dataset(settings, rng))
    actual = results.loc[
        results.scenario.eq("A") & results.repetition.eq(0),
        expected.columns,
    ].reset_index(drop=True)
    pd.testing.assert_frame_equal(
        actual, expected, check_exact=False, rtol=1e-10, atol=1e-12
    )


def test_fit_failure_is_recorded_without_completion(tmp_path, monkeypatch):
    output = tmp_path / "failed"

    def fail_fit(table):
        raise ValueError("Deliberate test failure")

    monkeypatch.setattr(runner, "fit_models", fail_fit, raising=False)

    with pytest.raises(RuntimeError, match="A"):
        runner.run_batch(output, stage="pilot")

    assert not (output / "completion.json").exists()
    failure = json.loads((output / "failure.json").read_text())
    assert failure["status"] == "failed"
    assert failure["stage"] == "pilot"
    assert failure["scenario"] == "A"
    assert failure["repetition"] == 0
    assert failure["stream_key"] == [0, 0, 0]
    assert "Deliberate test failure" in failure["error"]
