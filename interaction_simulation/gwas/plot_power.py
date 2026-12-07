"""Plot scan-wide detection rates from the completed Phase A analysis."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd


def main():
    root = Path(__file__).resolve().parents[2]
    source = (
        root / "interaction_simulation/gwas/evidence/final/"
        "final_effect_summary.tsv"
    )
    output = root / "interaction_simulation/gwas/figures"
    table = pd.read_csv(source, sep="\t")
    table = table.loc[table.threshold == "scan_wide"].copy()

    order = ["causal001", "causal002", "causal003", "causal004"]
    assert len(table) == 8
    assert not table.duplicated(["n_samples", "variant_id"]).any()
    assert set(table.n_samples) == {500, 2000}
    assert set(table.variant_id) == set(order)
    assert table.repetitions.eq(100).all()
    assert table.alpha.eq(1e-5).all()

    for column in ("power_proportion", "power_ci_lower", "power_ci_upper"):
        assert np.isfinite(table[column]).all()
        assert table[column].between(0, 1).all()
    assert (table.power_ci_lower <= table.power_proportion).all()
    assert (table.power_proportion <= table.power_ci_upper).all()

    fig, ax = plt.subplots(figsize=(10, 6))
    x = np.arange(4)

    for n, offset, colour, marker in (
        (500, -0.12, "#376784", "o"),
        (2000, 0.12, "#D55E00", "s"),
    ):
        group = table.loc[table.n_samples == n].set_index("variant_id").loc[order]
        power = group.power_proportion.to_numpy()
        lower = group.power_ci_lower.to_numpy()
        upper = group.power_ci_upper.to_numpy()

        ax.errorbar(
            x + offset, power,
            yerr=np.vstack([power - lower, upper - power]),
            fmt=marker, color=colour, markersize=7,
            capsize=5, linewidth=1.5,
            label=f"n = {n:,}",
        )

    ax.set_xticks(x)
    ax.set_xticklabels([
        "causal001\nFrequency 0.10\nEffect 0.20",
        "causal002\nFrequency 0.10\nEffect 0.35",
        "causal003\nFrequency 0.30\nEffect 0.20",
        "causal004\nFrequency 0.30\nEffect 0.35",
    ])
    ax.set_xlim(-0.5, 3.5)
    ax.set_ylim(-0.04, 1.04)
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=1))
    ax.set_ylabel("Estimated scan-wide detection probability")
    ax.set_title(
        "Larger samples improve detection without changing genetic effects",
        loc="left", fontsize=13,
    )
    ax.grid(axis="y", alpha=0.2)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, loc="upper left")

    fig.text(
        0.09, 0.025,
        "100 repetitions per sample size; p < 0.00001. "
        "Error bars: 95% Wilson intervals for simulation uncertainty.\n"
        "Independent synthetic variants; effects are per copy of allele A. "
        "100/100 detections does not establish certain detection.",
        fontsize=9, color="#444444",
    )
    fig.tight_layout(rect=(0, 0.12, 1, 1))

    output.mkdir(parents=True, exist_ok=True)
    for extension in ("png", "pdf"):
        path = output / f"phase_a_power.{extension}"
        fig.savefig(path, dpi=200)
        print("Saved:", path.relative_to(root))
    plt.close(fig)


if __name__ == "__main__":
    main()
