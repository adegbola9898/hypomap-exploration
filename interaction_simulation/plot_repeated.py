"""Plot discordant significance and formal interaction rejection."""

import hashlib
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

from interaction_simulation.summaries import summarise_results


def main():
    base = Path(__file__).resolve().parent
    evidence = base / "evidence" / "final"
    source = evidence / "results.tsv"
    manifest = json.loads((evidence / "completion.json").read_text())

    if (
        manifest["status"] != "complete"
        or manifest["stage"] != "final"
        or manifest["repetitions_per_scenario"] != 1000
    ):
        raise ValueError("Expected completed final simulation batch.")
    if hashlib.sha256(source.read_bytes()).hexdigest() != manifest["results_sha256"]:
        raise ValueError("Results checksum mismatch.")

    computed = summarise_results(
        pd.read_csv(source, sep="\t"), repetitions=1000
    )
    saved = pd.read_csv(evidence / "scenario_summary.tsv", sep="\t")
    pd.testing.assert_frame_equal(
        saved, computed, check_exact=False, rtol=1e-10, atol=1e-12
    )
    summary = saved.set_index("scenario").loc[["A", "B", "C"]]

    fig, ax = plt.subplots(figsize=(10, 6))
    x = np.arange(3)
    for prefix, offset, color, marker, label in (
        (
            "discordant", -0.12, "#376784", "o",
            "Association significant in exactly one group",
        ),
        (
            "interaction", 0.12, "#D55E00", "s",
            "Formal interaction test significant",
        ),
    ):
        values = summary[f"{prefix}_proportion"].to_numpy()
        lower = summary[f"{prefix}_ci_lower"].to_numpy()
        upper = summary[f"{prefix}_ci_upper"].to_numpy()
        ax.errorbar(
            x + offset, values,
            yerr=np.vstack([values - lower, upper - values]),
            fmt=marker, color=color, markersize=7,
            capsize=5, linewidth=1.5, label=label,
        )

    ax.set_xticks(x, [
        "A: Same effects\nn = 200 / 2,000\nTrue interaction = 0",
        "B: Different effects\nn = 2,000 / 2,000\nTrue interaction = 0.20",
        "C: Different effects\nn = 200 / 200\nTrue interaction = 0.20",
    ])
    ax.set_xlim(-0.5, 2.5)
    ax.set_ylim(-0.03, 1.04)
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.set_ylabel("Proportion of repetitions")
    ax.set_title("Discordant significance is not a test of effect differences")
    ax.grid(axis="y", alpha=0.25)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(
        loc="lower center", bbox_to_anchor=(0.5, 1.10),
        frameon=False, fontsize=9,
    )

    fig.text(
        0.10, 0.045,
        "1,000 repetitions per scenario; two-sided p < 0.05. "
        "Error bars: 95% Wilson intervals.\n"
        "Sample sizes are intact / neutered. Interaction rejection "
        "is a false positive in A and detection power in B and C.",
        fontsize=9, color="0.3",
    )
    fig.subplots_adjust(left=0.10, right=0.98, bottom=0.25, top=0.78)

    destination = base / "figures"
    destination.mkdir(parents=True, exist_ok=True)
    for extension in ("png", "pdf"):
        path = destination / f"phase_b_repeated.{extension}"
        fig.savefig(path, dpi=200, bbox_inches="tight")
        print("Saved:", path)
    plt.close(fig)


if __name__ == "__main__":
    main()
