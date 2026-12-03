import pytest

from interaction_simulation.gwas.run import run_cohort


@pytest.mark.parametrize(
    "overrides",
    [
        {"n_samples": 0},
        {"n_samples": 1000},
        {"n_samples": True},
        {"n_samples": 500.0},
        {"repetition": -1},
        {"repetition": 100},
        {"repetition": True},
        {"repetition": 0.5},
        {"master_seed": -1},
        {"master_seed": True},
        {"master_seed": 1.5},
    ],
)
def test_invalid_settings_create_no_output(tmp_path, overrides):
    settings = {
        "n_samples": 500,
        "repetition": 0,
        "master_seed": 20261202,
    }
    settings.update(overrides)
    output = tmp_path / "cohort"

    with pytest.raises(ValueError):
        run_cohort(
            tmp_path / "not_read_for_invalid_settings.tsv",
            output,
            **settings,
        )

    assert not output.exists()


def test_existing_output_directory_is_preserved(tmp_path):
    output = tmp_path / "cohort"
    output.mkdir()
    marker = output / "keep.txt"
    marker.write_text("Existing results.\n")

    with pytest.raises(FileExistsError):
        run_cohort(
            tmp_path / "not_read_for_existing_output.tsv",
            output,
            n_samples=500,
            repetition=0,
        )

    assert marker.read_text() == "Existing results.\n"
    assert list(output.iterdir()) == [marker]


def test_checksum_mismatch_creates_no_output(tmp_path, monkeypatch):
    import hashlib
    import json
    import subprocess

    variant_path = tmp_path / "variants.tsv"
    original = b"original variant specification\n"
    variant_path.write_bytes(original)

    manifest = {
        "sha256": {
            "interaction_simulation/gwas/evidence/variants.tsv":
                hashlib.sha256(original).hexdigest()
        }
    }
    (tmp_path / "n500_rep000_generation.json").write_text(
        json.dumps(manifest)
    )

    # Change the file after recording its identity.
    variant_path.write_bytes(b"altered variant specification\n")

    def unexpected_command(*args, **kwargs):
        raise AssertionError("External command called before checksum validation")

    monkeypatch.setattr(subprocess, "run", unexpected_command)

    output = tmp_path / "cohort"
    with pytest.raises(ValueError, match="(?i)checksum"):
        run_cohort(
            variant_path, output, n_samples=500, repetition=1
        )

    assert not output.exists()


def test_missing_reference_manifest_creates_no_output(tmp_path):
    variant_path = tmp_path / "variants.tsv"
    variant_path.write_text("placeholder\n")
    output = tmp_path / "cohort"

    with pytest.raises(FileNotFoundError):
        run_cohort(
            variant_path, output, n_samples=500, repetition=1
        )

    assert not output.exists()


def test_checksum_mismatch_creates_no_output(tmp_path, monkeypatch):
    import hashlib
    import json
    import subprocess

    variant_path = tmp_path / "variants.tsv"
    original = b"original variant specification\n"
    variant_path.write_bytes(original)

    manifest = {
        "sha256": {
            "interaction_simulation/gwas/evidence/variants.tsv":
                hashlib.sha256(original).hexdigest()
        }
    }
    (tmp_path / "n500_rep000_generation.json").write_text(
        json.dumps(manifest)
    )

    # Change the file after recording its identity.
    variant_path.write_bytes(b"altered variant specification\n")

    def unexpected_command(*args, **kwargs):
        raise AssertionError("External command called before checksum validation")

    monkeypatch.setattr(subprocess, "run", unexpected_command)

    output = tmp_path / "cohort"
    with pytest.raises(ValueError, match="(?i)checksum"):
        run_cohort(
            variant_path, output, n_samples=500, repetition=1
        )

    assert not output.exists()


def test_missing_reference_manifest_creates_no_output(tmp_path):
    variant_path = tmp_path / "variants.tsv"
    variant_path.write_text("placeholder\n")
    output = tmp_path / "cohort"

    with pytest.raises(FileNotFoundError):
        run_cohort(
            variant_path, output, n_samples=500, repetition=1
        )

    assert not output.exists()


@pytest.fixture
def verified_variant_file(tmp_path):
    import hashlib
    import json
    import numpy as np

    from interaction_simulation.gwas.variants import build_variant_table

    def write_table(change=None):
        seed = np.random.SeedSequence(20261202, spawn_key=(0,))
        table = build_variant_table(np.random.default_rng(seed))
        if change is not None:
            table = change(table)

        path = tmp_path / "variants.tsv"
        table.to_csv(path, sep="\t", index=False)

        manifest = {
            "sha256": {
                "interaction_simulation/gwas/evidence/variants.tsv":
                    hashlib.sha256(path.read_bytes()).hexdigest()
            }
        }
        (tmp_path / "n500_rep000_generation.json").write_text(
            json.dumps(manifest)
        )
        return path

    return write_table


@pytest.mark.parametrize(
    "problem", ["wrong_row_count", "duplicate_id", "wrong_causal_effect"]
)
def test_rejects_invalid_verified_table(
    tmp_path, verified_variant_file, problem
):
    def change(table):
        if problem == "wrong_row_count":
            return table.iloc[:-1].copy()
        if problem == "duplicate_id":
            table.loc[1, "variant_id"] = table.loc[0, "variant_id"]
        else:
            table.loc[table.variant_id == "causal001", "beta"] = 0.99
        return table

    variant_path = verified_variant_file(change)
    output = tmp_path / "cohort"

    with pytest.raises(ValueError, match="(?i)variant"):
        run_cohort(
            variant_path, output, n_samples=500, repetition=1
        )

    assert not output.exists()


def test_missing_executable_creates_no_output(
    tmp_path, verified_variant_file
):
    variant_path = verified_variant_file()
    output = tmp_path / "cohort"
    missing_executable = str(tmp_path / "nonexistent_plink")

    with pytest.raises(FileNotFoundError, match="(?i)plink"):
        run_cohort(
            variant_path,
            output,
            n_samples=500,
            repetition=1,
            plink=missing_executable,
            plink2=missing_executable,
        )

    assert not output.exists()


def test_plink_failure_retains_log_without_completion(
    tmp_path, verified_variant_file, monkeypatch
):
    from pathlib import Path
    import subprocess

    import interaction_simulation.gwas.run as runner

    variant_path = verified_variant_file()
    output = tmp_path / "cohort"
    commands = []

    real_run = subprocess.run
    real_which = runner.shutil.which

    def fake_which(executable):
        if executable in ("plink", "plink2"):
            return str(tmp_path / executable)
        return real_which(executable)

    def fake_run(args, **kwargs):
        assert isinstance(args, list), "Commands must use argument lists."
        executable = Path(args[0]).name

        # Allow real Git provenance queries in the test repository.
        if executable == "git":
            return real_run(args, **kwargs)

        assert executable in ("plink", "plink2")
        assert kwargs.get("check") is True
        assert not kwargs.get("shell", False)

        if "--version" in args:
            return subprocess.CompletedProcess(
                args, 0, stdout=f"{executable} test version\n", stderr=""
            )

        commands.append(args)
        assert executable == "plink"
        assert "--make-bed" in args
        assert "--dog" in args

        prefix = Path(args[args.index("--out") + 1])
        prefix.parent.mkdir(parents=True, exist_ok=True)
        prefix.with_suffix(".log").write_text(
            "Simulated PLINK conversion failure.\n"
        )
        raise subprocess.CalledProcessError(
            1, args, stderr="Simulated conversion failure."
        )

    monkeypatch.setattr(runner.shutil, "which", fake_which)
    monkeypatch.setattr(subprocess, "run", fake_run)

    with pytest.raises(subprocess.CalledProcessError):
        runner.run_cohort(
            variant_path, output, n_samples=500, repetition=1
        )

    assert len(commands) == 1, "Association must not run after conversion fails."
    assert not (output / "completion.json").exists()
    logs = list(output.glob("*.log"))
    assert logs, "The failed command's diagnostic log should remain."
    assert any(
        "Simulated PLINK conversion failure." in path.read_text()
        for path in logs
    )


@pytest.mark.parametrize(
    "problem", [None, "fit_error", "missing_variant", "wrong_coordinate",
                "sample_order"]
)
def test_successful_run_writes_completion(
    tmp_path, verified_variant_file, monkeypatch, problem
):
    import hashlib
    import json
    from pathlib import Path
    import subprocess

    import pandas as pd
    import interaction_simulation.gwas.run as runner

    variant_path = verified_variant_file()
    variants = pd.read_csv(variant_path, sep="\t")
    output = tmp_path / "cohort"
    commands = []

    real_run = subprocess.run
    real_which = runner.shutil.which

    def fake_which(executable):
        if executable in ("plink", "plink2"):
            return str(tmp_path / executable)
        return real_which(executable)

    def fake_run(args, **kwargs):
        assert isinstance(args, list)
        executable = Path(args[0]).name

        if executable == "git":
            return real_run(args, **kwargs)

        assert executable in ("plink", "plink2")
        assert kwargs.get("check") is True
        assert not kwargs.get("shell", False)

        if "--version" in args:
            return subprocess.CompletedProcess(
                args, 0, stdout=f"{executable} test version\n", stderr=""
            )

        commands.append(args)
        assert "--dog" in args
        prefix = Path(args[args.index("--out") + 1])
        prefix.parent.mkdir(parents=True, exist_ok=True)
        Path(f"{prefix}.log").write_text("Simulated command completed.\n")

        if executable == "plink":
            assert "--make-bed" in args
            source = Path(args[args.index("--file") + 1])
            ped_rows = [
                line.split()
                for line in Path(f"{source}.ped").read_text().splitlines()
            ]
            assert len(ped_rows) == 500
            assert all(len(row) == 6 + 2 * 5000 for row in ped_rows)

            fam_rows = (
                list(reversed(ped_rows)) if problem == "sample_order"
                else ped_rows
            )
            Path(f"{prefix}.fam").write_text(
                "".join(" ".join(row[:6]) + "\n" for row in fam_rows)
            )
            map_rows = [
                line.split()
                for line in Path(f"{source}.map").read_text().splitlines()
            ]
            Path(f"{prefix}.bim").write_text(
                "".join(" ".join(row + ["A", "G"]) + "\n" for row in map_rows)
            )
            # Placeholder only: this test does not decode BED files.
            Path(f"{prefix}.bed").write_bytes(b"TEST_ONLY")
        else:
            assert "--glm" in args
            assert "allow-no-covars" in args
            assert args[args.index("--pheno-name") + 1] == "Y"

            phenotypes = pd.read_csv(
                args[args.index("--pheno") + 1], sep="\t"
            )
            assert phenotypes.columns.tolist() == ["FID", "IID", "Y"]
            assert len(phenotypes) == 500

            report = pd.DataFrame({
                "#CHROM": variants.chromosome,
                "POS": variants.position,
                "ID": variants.variant_id,
                "A1": "A",
                "TEST": "ADD",
                "OBS_CT": 500,
                "BETA": 0.0,
                "SE": 0.1,
                "P": 1.0,
                "ERRCODE": ".",
            })
            if problem == "fit_error":
                report.loc[0, "ERRCODE"] = "CONST_OMITTED_ALLELE"
            elif problem == "missing_variant":
                report = report.iloc[:-1].copy()
            elif problem == "wrong_coordinate":
                report.loc[0, "POS"] += 1

            report.to_csv(
                f"{prefix}.Y.glm.linear", sep="\t", index=False
            )

        return subprocess.CompletedProcess(
            args, 0, stdout="Simulated success\n", stderr=""
        )

    monkeypatch.setattr(runner.shutil, "which", fake_which)
    monkeypatch.setattr(subprocess, "run", fake_run)

    if problem is not None:
        expected_messages = {
            "fit_error": "fit errors",
            "missing_variant": "5000 additive",
            "wrong_coordinate": "coordinates",
            "sample_order": "sample identifiers",
        }
        with pytest.raises(ValueError, match=expected_messages[problem]):
            runner.run_cohort(
                variant_path, output, n_samples=500, repetition=1
            )
        assert not (output / "completion.json").exists()
        assert list(output.glob("*.log"))
        return

    returned = runner.run_cohort(
        variant_path, output, n_samples=500, repetition=1
    )

    manifest = json.loads((output / "completion.json").read_text())
    assert returned == manifest
    assert manifest["status"] == "complete"
    assert manifest["n_samples"] == 500
    assert manifest["n_variants"] == 5000
    assert manifest["master_seed"] == 20261202
    assert manifest["repetition"] == 1
    assert manifest["stream_key"] == [1, 500, 1]
    assert manifest["variant_sha256"] == hashlib.sha256(
        variant_path.read_bytes()
    ).hexdigest()

    assert len(commands) == 2
    assert [Path(command[0]).name for command in commands] == [
        "plink", "plink2"
    ]
    assert manifest["commands"] == commands
    assert manifest["git"]["commit"]
    assert "status" in manifest["git"]
    assert {"python", "numpy", "pandas"} <= set(manifest["software_versions"])
    assert set(manifest["tool_versions"]) == {"plink", "plink2"}

    # Manifest hashes use paths relative to this cohort's directory.
    hashes = manifest["output_sha256"]
    assert any(name.endswith(".Y.glm.linear") for name in hashes)
    assert any(name.endswith(".ped") for name in hashes)
    assert any(name.endswith(".map") for name in hashes)
    assert any(name.endswith(".log") for name in hashes)

    for relative_path, expected_hash in hashes.items():
        path = (output / relative_path).resolve()
        assert path.is_relative_to(output.resolve())
        assert hashlib.sha256(path.read_bytes()).hexdigest() == expected_hash
