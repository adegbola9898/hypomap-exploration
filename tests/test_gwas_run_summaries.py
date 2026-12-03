import pandas as pd
import pytest

from interaction_simulation.gwas.summarise_runs import (
    build_summaries,
    summarise_null,
)


def test_null_uncertainty_uses_between_scan_variation():
    result = summarise_null([0, 2], n_null=10)
    assert result["mean_null_fraction"] == pytest.approx(0.1)
    assert result["null_fraction_mcse"] == pytest.approx(0.1)
    assert result["any_null_proportion"] == pytest.approx(0.5)
    assert result["any_null_successes"] == 1


def test_missing_run_is_rejected_before_summarising():
    scans = pd.DataFrame({
        "n_samples": [500],
        "repetition": [0],
    })
    with pytest.raises(ValueError, match="scan repetitions"):
        build_summaries(pd.DataFrame(), scans, repetitions=5)
