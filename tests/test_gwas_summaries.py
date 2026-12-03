import pytest

from interaction_simulation.gwas.summaries import summarise_proportion


def test_half_successes():
    result = summarise_proportion(50, 100)

    assert result["successes"] == 50
    assert result["repetitions"] == 100
    assert result["proportion"] == pytest.approx(0.5)
    assert result["mcse"] == pytest.approx(0.05)
    assert result["ci_lower"] == pytest.approx(0.40383153, abs=1e-7)
    assert result["ci_upper"] == pytest.approx(0.59616847, abs=1e-7)


@pytest.mark.parametrize(
    "successes,lower,upper",
    [
        (0, 0.0, 0.03699350),
        (100, 0.96300650, 1.0),
    ],
)
def test_endpoint_rates_retain_interval_uncertainty(successes, lower, upper):
    result = summarise_proportion(successes, 100)

    assert result["proportion"] == successes / 100
    assert result["mcse"] == 0
    assert result["ci_lower"] == pytest.approx(lower, abs=1e-7)
    assert result["ci_upper"] == pytest.approx(upper, abs=1e-7)
    assert 0 <= result["ci_lower"] < result["ci_upper"] <= 1


@pytest.mark.parametrize(
    "successes,repetitions",
    [
        (-1, 100),
        (101, 100),
        (0, 0),
        (0, -1),
        (True, 100),
        (0, True),
        (1.5, 100),
        (1, 100.0),
    ],
)
def test_invalid_counts_are_rejected(successes, repetitions):
    with pytest.raises(ValueError):
        summarise_proportion(successes, repetitions)
