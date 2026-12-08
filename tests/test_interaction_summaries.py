import numpy as np
import pandas as pd
import pytest

from interaction_simulation.summaries import summarise_results


@pytest.fixture
def records():
    rows = []
    # Strict p < 0.05: equality must not count as rejection.
    p_values = {
        "intact": [0.01, 0.05, 0.01, 0.50],
        "neutered": [0.50, 0.01, 0.01, 0.50],
        "interaction": [0.01, 0.50, 0.05, 0.01],
    }
    sizes = {"A": (200, 2000), "B": (2000, 2000), "C": (200, 200)}
    for scenario in ("A", "B", "C"):
        truth = 0.0 if scenario == "A" else 0.20
        for repetition, offset in enumerate([-0.1, 0.0, 0.1, 0.2]):
            interaction_estimate = truth + offset
            for effect in ("intact", "neutered", "interaction"):
                n0, n1 = sizes[scenario]
                if effect == "interaction":
                    estimate = interaction_estimate
                    true_effect = truth
                    n = n0 + n1
                    # Includes lower-bound equality, upper-bound equality,
                    # one miss and one interior coverage: 3/4 covered.
                    lower, upper = [
                        (truth - 0.2, truth),
                        (truth, truth + 0.1),
                        (truth + 0.05, truth + 0.15),
                        (truth - 0.1, truth + 0.3),
                    ][repetition]
                else:
                    estimate = (
                        0.15 if effect == "intact"
                        else 0.15 + interaction_estimate
                    )
                    true_effect = 0.15 if effect == "intact" else 0.15 + truth
                    n = n0 if effect == "intact" else n1
                    lower, upper = estimate - 0.3, estimate + 0.3

                rows.append({
                    "stage": "final",
                    "scenario": scenario,
                    "repetition": repetition,
                    "effect": effect,
                    "estimate": estimate,
                    "standard_error": 0.1,
                    "ci_lower": lower,
                    "ci_upper": upper,
                    "p_value": p_values[effect][repetition],
                    "n": n,
                    "true_effect": true_effect,
                })
    # Hand-defined inputs test aggregation, not regression fitting.
    return pd.DataFrame(rows)


def test_rejection_bias_and_saved_interval_coverage(records):
    before = records.copy(deep=True)
    result = summarise_results(records, repetitions=4)
    assert result.scenario.tolist() == ["A", "B", "C"]

    for row in result.itertuples(index=False):
        for prefix in ("intact", "neutered", "discordant", "interaction"):
            assert getattr(row, f"{prefix}_successes") == 2
            assert getattr(row, f"{prefix}_repetitions") == 4
            assert getattr(row, f"{prefix}_proportion") == 0.5
            assert getattr(row, f"{prefix}_mcse") == pytest.approx(0.25)
            assert getattr(row, f"{prefix}_ci_lower") < 0.5
            assert getattr(row, f"{prefix}_ci_upper") > 0.5

        assert row.coverage_successes == 3
        assert row.coverage_proportion == 0.75
        assert row.interaction_bias == pytest.approx(0.05)
        truth = 0.0 if row.scenario == "A" else 0.20
        assert row.mean_interaction == pytest.approx(truth + 0.05)
        assert row.bias_mcse == pytest.approx(
            np.std([-0.1, 0.0, 0.1, 0.2], ddof=1) / np.sqrt(4)
        )

    pd.testing.assert_frame_equal(records, before)


def test_row_order_does_not_change_summary(records):
    expected = summarise_results(records, repetitions=4)
    shuffled = records.sample(frac=1, random_state=31)
    pd.testing.assert_frame_equal(
        summarise_results(shuffled, repetitions=4), expected
    )


@pytest.mark.parametrize("problem", [
    "missing_row", "duplicate_row", "missing_scenario",
    "wrong_repetition", "mixed_stage", "wrong_truth",
    "wrong_sample_count", "invalid_p", "nonfinite_estimate",
    "reversed_interval",
])
def test_invalid_records_are_rejected(records, problem):
    invalid = records.copy()
    if problem == "missing_row":
        invalid = invalid.iloc[1:]
    elif problem == "duplicate_row":
        invalid = pd.concat([invalid, invalid.iloc[[0]]])
    elif problem == "missing_scenario":
        invalid = invalid.loc[invalid.scenario != "C"]
    elif problem == "wrong_repetition":
        invalid.loc[0, "repetition"] = 4
    elif problem == "mixed_stage":
        invalid.loc[0, "stage"] = "pilot"
    elif problem == "wrong_truth":
        invalid.loc[0, "true_effect"] = 0.9
    elif problem == "wrong_sample_count":
        invalid.loc[0, "n"] = 199
    elif problem == "invalid_p":
        invalid.loc[0, "p_value"] = 1.1
    elif problem == "nonfinite_estimate":
        invalid.loc[0, "estimate"] = np.inf
    elif problem == "reversed_interval":
        invalid.loc[0, "ci_lower"] = 10.0

    with pytest.raises(ValueError):
        summarise_results(invalid, repetitions=4)
