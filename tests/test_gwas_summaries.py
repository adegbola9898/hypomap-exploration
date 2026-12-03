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


def test_effect_bias_and_t_interval_coverage():
    import numpy as np
    from interaction_simulation.gwas.summaries import summarise_effect

    estimates = np.array([0.0, 2.0])
    standard_errors = np.array([0.1, 0.1])
    observation_counts = np.array([3, 3])

    result = summarise_effect(
        estimates, standard_errors, observation_counts, true_effect=0.0
    )

    assert result["repetitions"] == 2
    assert result["mean_estimate"] == pytest.approx(1.0)
    assert result["bias"] == pytest.approx(1.0)
    assert result["bias_mcse"] == pytest.approx(1.0)

    half_width = 1.2706204736
    np.testing.assert_allclose(
        result["ci_lower"], [-half_width, 2.0 - half_width],
        atol=1e-8, rtol=0,
    )
    np.testing.assert_allclose(
        result["ci_upper"], [half_width, 2.0 + half_width],
        atol=1e-8, rtol=0,
    )
    np.testing.assert_array_equal(result["covered"], [True, False])
    assert result["coverage"] == summarise_proportion(1, 2)

    np.testing.assert_array_equal(estimates, [0.0, 2.0])
    np.testing.assert_array_equal(standard_errors, [0.1, 0.1])
    np.testing.assert_array_equal(observation_counts, [3, 3])


def test_effect_coverage_includes_both_boundaries():
    from scipy.stats import t
    from interaction_simulation.gwas.summaries import summarise_effect

    half_width = float(t.ppf(0.975, df=8)) * 0.1
    result = summarise_effect(
        [-half_width, half_width],
        [0.1, 0.1],
        [10, 10],
        true_effect=0.0,
    )

    assert result["covered"].tolist() == [True, True]
    assert result["coverage"]["successes"] == 2


@pytest.mark.parametrize(
    "estimates,standard_errors,observation_counts,true_effect",
    [
        ([], [], [], 0.0),
        ([0.1], [0.1], [10], 0.0),
        ([0.1, 0.2], [0.1], [10, 10], 0.0),
        ([[0.1, 0.2]], [0.1, 0.1], [10, 10], 0.0),
        ([float("nan"), 0.2], [0.1, 0.1], [10, 10], 0.0),
        ([True, 0.2], [0.1, 0.1], [10, 10], 0.0),
        (["0.1", 0.2], [0.1, 0.1], [10, 10], 0.0),
        ([0.1, 0.2], [0.0, 0.1], [10, 10], 0.0),
        ([0.1, 0.2], [-0.1, 0.1], [10, 10], 0.0),
        ([0.1, 0.2], [float("inf"), 0.1], [10, 10], 0.0),
        ([0.1, 0.2], [True, 0.1], [10, 10], 0.0),
        ([0.1, 0.2], [0.1, 0.1], [2, 2], 0.0),
        ([0.1, 0.2], [0.1, 0.1], [10, 11], 0.0),
        ([0.1, 0.2], [0.1, 0.1], [10.0, 10.0], 0.0),
        ([0.1, 0.2], [0.1, 0.1], [True, True], 0.0),
        ([0.1, 0.2], [0.1, 0.1], [10, 10], float("nan")),
        ([0.1, 0.2], [0.1, 0.1], [10, 10], True),
        ([0.1, 0.2], [0.1, 0.1], [10, 10], "0.0"),
    ],
)
def test_effect_summary_rejects_invalid_inputs(
    estimates, standard_errors, observation_counts, true_effect
):
    from interaction_simulation.gwas.summaries import summarise_effect

    with pytest.raises(ValueError):
        summarise_effect(
            estimates, standard_errors, observation_counts,
            true_effect=true_effect,
        )
