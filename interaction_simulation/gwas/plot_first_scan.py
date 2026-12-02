"""Plot the first verified scan of independent simulated variants."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def main():
    root = Path(__file__).resolve().parents[2]
    evidence = root / "interaction_simulation/gwas/evidence"
    output = root / "interaction_simulation/gwas/figures"

    variants = pd.read_csv(evidence / "variants.tsv", sep="\t")
    scan = pd.read_csv(
        evidence / "n500_rep000/scan.Y.glm.linear", sep=r"\s+"
    )
    scan = scan.loc[scan["TEST"] == "ADD"].copy()

    assert len(scan) == 5000 and scan["ID"].is_unique
    assert set(scan["ID"]) == set(variants["variant_id"])
    assert scan["ERRCODE"].eq(".").all()
    assert scan["OBS_CT"].eq(500).all()
    assert np.isfinite(scan["P"]).all()
    assert scan["P"].between(0, 1, inclusive="right").all()

    table = variants.merge(
        scan[["ID", "#CHROM", "POS", "P"]],
        left_on="variant_id",
        right_on="ID",
        validate="one_to_one",
    )
    assert table["chromosome"].eq(table["#CHROM"]).all()
    assert table["position"].eq(table["POS"]).all()
    table = table.sort_values(["chromosome", "position"]).copy()
    table["minus_log10_p"] = -np.log10(table["P"])

    # Add a small visual gap between synthetic chromosomes.
    offset = 0
    ticks = []
    for chromosome in range(1, 39):
        mask = table["chromosome"].eq(chromosome)
        positions = table.loc[mask, "position"]
        table.loc[mask, "plot_position"] = positions + offset
        ticks.append(offset + (positions.min() + positions.max()) / 2)
        offset += int(positions.max()) + 10000

    threshold = 0.05 / len(table)
    table["scan_wide_significant"] = table["P"] < threshold

    fig, ax = plt.subplots(figsize=(15, 6))
    colours = ["#637D96", "#AFBBC6"]

    for chromosome in range(1, 39):
        subset = table.loc[table["chromosome"].eq(chromosome)]
        ax.scatter(
            subset["plot_position"], subset["minus_log10_p"],
            s=10, color=colours[(chromosome - 1) % 2],
            alpha=0.8, linewidths=0, rasterized=True,
        )

    causal = table.loc[table["is_causal"]].copy()
    ax.scatter(
        causal["plot_position"], causal["minus_log10_p"],
        s=65, marker="D", color="#D55E00",
        edgecolor="white", linewidth=0.7, zorder=4,
        label="Known simulated causal variant",
    )

    label_offsets = {
        "causal001": (8, 12),
        "causal002": (8, -28),
        "causal003": (12, 18),
        "causal004": (12, 12),
    }
    for row in causal.itertuples():
        ax.annotate(
            row.variant_id,
            (row.plot_position, row.minus_log10_p),
            xytext=label_offsets[row.variant_id],
            textcoords="offset points",
            fontsize=9, color="#A84300",
            arrowprops={"arrowstyle": "-", "color": "#A84300", "lw": 0.6},
        )

    ax.axhline(
        -np.log10(threshold), color="#333333",
        linestyle="--", linewidth=1,
        label="Scan-wide threshold: p < 0.00001",
    )
    ax.set_xticks(ticks)
    ax.set_xticklabels(range(1, 39), fontsize=8)
    ax.set_xlabel("Synthetic canine chromosome")
    ax.set_ylabel("−log₁₀(p-value)")
    ax.set_title(
        "First simulated GWAS: 500 individuals, 5,000 independent variants",
        loc="left", fontsize=13,
    )
    ax.set_ylim(0, max(table["minus_log10_p"].max(), 5) + 1.2)
    ax.margins(x=0.01)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(loc="upper right", frameon=False, fontsize=9)
    fig.text(
        0.07, 0.025,
        "Repetition 0, selected in advance. Synthetic coordinates; "
        "no LD was simulated. High points are not fine-mapped loci.",
        fontsize=9, color="#444444",
    )
    fig.tight_layout(rect=(0, 0.06, 1, 1))

    output.mkdir(parents=True, exist_ok=True)
    for extension in ("png", "pdf"):
        path = output / f"n500_rep000_manhattan.{extension}"
        fig.savefig(path, dpi=200)
        print("Saved:", path.relative_to(root))
    plt.close(fig)

    columns = ["variant_id", "chromosome", "position", "P",
               "is_causal", "scan_wide_significant"]
    print("\nKnown causal variants:")
    print(causal[columns].to_string(index=False))

    hits = table.loc[table["scan_wide_significant"]]
    print("\nScan-wide significant causal variants:", int(hits.is_causal.sum()))
    print("Scan-wide significant null variants:", int((~hits.is_causal).sum()))
    print("\nTen smallest p-values:")
    print(table.nsmallest(10, "P")[columns].to_string(index=False))


if __name__ == "__main__":
    main()
