# Reproducing the simulation study

Run commands from the repository root.

## Environment
Install the locked Python environment:

    uv sync --locked

Check the implementation:

    uv run python -m pytest -q --tb=short

The closeout test run passed 270 tests.
Exact software versions and source commits are recorded in the
generation and execution manifests.

PLINK is required only when regenerating association scans.
Recorded builds:
- PLINK v1.9.1, 11 November 2026.
- PLINK v2.0.0-b.1.4LM, 7 November 2026.

See plink_installation.json for installation provenance.

## Rebuild the four principal figures from committed evidence
These commands use saved results; they do not regenerate cohorts
or execute PLINK:

    uv run python -m interaction_simulation.gwas.plot_teaching_scan
    uv run python -m interaction_simulation.gwas.plot_power
    uv run python -m interaction_simulation.plot_teaching
    uv run python -m interaction_simulation.plot_repeated

Outputs:
- gwas/figures/n2000_rep000_manhattan_qq.png and .pdf
- gwas/figures/phase_a_power.png and .pdf
- figures/phase_b_teaching.png and .pdf
- figures/phase_b_repeated.png and .pdf

Plotting overwrites the corresponding figure files.
PDF metadata and rendering can differ between environments.
Scientific agreement should be assessed from the underlying tables
and numerical checks, not solely from figure-file hashes.

## Verify the Phase B summary without modifying evidence

    uv run python - <<'PY'
    import hashlib
    import json
    from pathlib import Path
    import pandas as pd
    from interaction_simulation.summaries import summarise_results

    root = Path("interaction_simulation/evidence/final")
    manifest = json.loads((root / "completion.json").read_text())
    source = root / "results.tsv"
    assert hashlib.sha256(source.read_bytes()).hexdigest() == manifest["results_sha256"]

    computed = summarise_results(
        pd.read_csv(source, sep="\t"), repetitions=1000
    )
    saved = pd.read_csv(root / "scenario_summary.tsv", sep="\t")
    pd.testing.assert_frame_equal(
        computed, saved, check_exact=False, rtol=1e-10, atol=1e-12
    )
    print("Phase B summary reproduction: PASS")
    PY

## Regenerate Phase B in fresh directories
This is optional reproduction, not additional study repetitions.
The runners refuse to overwrite existing output directories.

    uv run python - <<'PY'
    from interaction_simulation.run import run_batch

    run_batch("tmp/interaction_reproduction/pilot", stage="pilot")
    run_batch("tmp/interaction_reproduction/final", stage="final")
    PY

The pilot has 20 repetitions per scenario; the final batch has 1,000.
Pilot and final streams are separate.

Compare regenerated final model records with the committed records
using numerical tolerance rather than requiring identical manifest
bytes. Execution timestamps and source commits will differ.
Do not mix reproduction runs into the original analysis.

## Regenerate a Phase A cohort
Use the committed fixed variant specification:

    uv run python - <<'PY'
    from interaction_simulation.gwas.run import run_cohort

    run_cohort(
        "interaction_simulation/gwas/evidence/variants.tsv",
        "tmp/gwas_reproduction/n500_rep000",
        n_samples=500,
        repetition=0,
    )
    PY

To reproduce the complete predefined experiment, use sample sizes
500 and 2000 and repetition indices 0-99, each once, with distinct
fresh output directories. Do not add these runs to the original
summary as additional repetitions.

Phase A settings, validation and summary definitions are documented
in gwas/README.md. Committed final summary inputs and provenance are
under gwas/evidence/final/.

The original n500_rep000 scan has separate manual generation and
verification records; the other runs use runner completion manifests.

## Teaching-panel regeneration
The six teaching scans use final repetition 0 from scenarios A, B and C.

1. Reconstruct each cohort with simulate_dataset using the settings
   in evidence/final/completion.json and SeedSequence:
   master seed 20261121, spawn_key=(1, scenario_id, 0).
2. Compare fit_models output with the corresponding saved final rows.
3. Call build_teaching_panel(table, scenario_id=scenario_id).
4. Split by N and export with write_ped_map, preserving sample,
   variant and coordinate order. Write FID/IID/Y phenotype files.
5. Run the commands recorded in evidence/teaching/scan_execution.json,
   substituting fresh input and output paths.
6. Validate all scan rows and compare target001 with the saved Python
   group regressions after aligning the tested allele to A.

Scenario IDs are A=0, B=1 and C=2.
The builder defines the separate null-frequency and null-genotype streams.
The exact export and validation sequence was performed interactively;
it is not packaged as a single teaching-scan runner.

Selected files and their checksums are listed in
evidence/teaching/preserved_files.json.
The execution manifest also records individual-level temporary files
which are intentionally not committed.

## Interpretation and stopping boundary
Read final_findings.md alongside the figures.
Scientific settings and stopping rules are in analysis_plan.md;
historical decisions are in plan_amendment.md.

The planned analysis is complete. Reproduction verifies existing
results; it does not extend the sample sizes, repetition counts,
scenario set or scope.
