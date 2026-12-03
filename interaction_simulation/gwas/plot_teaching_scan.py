"""Manhattan and null-only QQ panels for the predefined teaching scan."""

import hashlib
import json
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
    scan_path = evidence / "n2000_rep000/scan.Y.glm.linear"
    variant_path = evidence / "variants.tsv"
    manifest = json.loads(
        (evidence / "pilot/n2000_rep000_completion.json").read_text()
    )

    assert hashlib.sha256(scan_path.read_bytes()).hexdigest() == (
        manifest["output_sha256"]["scan.Y.glm.linear"]
    )
    assert hashlib.sha256(variant_path.read_bytes()).hexdigest() == (
        manifest["variant_sha256"]
    )

    variants = pd.read_csv(variant_path, sep="\t")
    scan = pd.read_csv(scan_path, sep=r"\s+")
    assert len(scan) == 5000 and scan.ID.is_unique
    assert set(scan.ID) == set(variants.variant_id)
    assert scan.TEST.eq("ADD").all()
    assert scan.OBS_CT.eq(2000).all()
    assert scan.ERRCODE.eq(".").all()
    assert np.isfinite(scan.P).all()
    assert scan.P.between(0, 1, inclusive="right").all()

    table = variants.merge(
        scan[["ID", "#CHROM", "POS", "P"]],
        left_on="variant_id", right_on="ID", validate="one_to_one",
    ).sort_values(["chromosome", "position"])
    assert table.chromosome.eq(table["#CHROM"]).all()
    assert table.position.eq(table.POS).all()
    assert table.is_causal.sum() == 4
    table["logp"] = -np.log10(table.P)

    offset = 0
    ticks = []
    for chromosome in range(1, 39):
        mask = table.chromosome.eq(chromosome)
        positions = table.loc[mask, "position"]
        table.loc[mask, "x"] = positions + offset
        ticks.append(offset + (positions.min() + positions.max()) / 2)
        offset += int(positions.max()) + 10000

    null = table.loc[~table.is_causal].sort_values("P")
    assert len(null) == 4996
    ranks = np.arange(1, len(null) + 1)
    qq = pd.DataFrame({
        "variant_id": null.variant_id.to_numpy(),
        "rank": ranks,
        "expected_p": ranks / (len(null) + 1),
        "observed_p": null.P.to_numpy(),
    })
    qq["expected_logp"] = -np.log10(qq.expected_p)
    qq["observed_logp"] = -np.log10(qq.observed_p)

    fig, (ax, qq_ax) = plt.subplots(
        1, 2, figsize=(17, 6),
        gridspec_kw={"width_ratios": [2.5, 1]},
    )

    for chromosome in range(1, 39):
        subset = table.loc[table.chromosome.eq(chromosome)]
        ax.scatter(
            subset.x, subset.logp, s=9,
            color=["#637D96", "#AFBBC6"][(chromosome - 1) % 2],
            alpha=0.8, linewidths=0, rasterized=True,
        )

    causal = table.loc[table.is_causal]
    ax.scatter(
        causal.x, causal.logp, marker="D", s=55,
        color="#D55E00", edgecolor="white", linewidth=0.6,
        zorder=4, label="Known causal variant",
    )

    for row in causal.itertuples():
        ax.annotate(
            row.variant_id,
            xy=(row.x, row.logp),
            xytext=(10, -18) if row.variant_id == "causal001" else (10, 8),
            textcoords="offset points",
            fontsize=9, color="#A84300",
            arrowprops={"arrowstyle": "-", "color": "#A84300", "lw": 0.7},
        )

    ax.axhline(
        5, color="#333333", linestyle="--", linewidth=1,
        label="Scan-wide p = 0.00001",
    )
    ax.set_xticks(ticks)
    ax.set_xticklabels(range(1, 39), fontsize=7)
    ax.set_xlabel("Synthetic canine chromosome")
    ax.set_ylabel("−log₁₀(p-value)")
    ax.set_title("A  Association results", loc="left")
    ax.set_ylim(0, max(5, table.logp.max()) * 1.25)
    ax.margins(x=0.01)
    ax.legend(loc="upper right", frameon=False, fontsize=8)

    qq_ax.scatter(
        qq.expected_logp, qq.observed_logp,
        s=12, color="#376784", alpha=0.75,
        linewidths=0, rasterized=True,
    )
    limit = max(qq.expected_logp.max(), qq.observed_logp.max()) * 1.05
    qq_ax.plot([0, limit], [0, limit], "--", color="#333333", linewidth=1)
    qq_ax.set_xlim(0, limit)
    qq_ax.set_ylim(0, limit)
    qq_ax.set_aspect("equal", adjustable="box")
    qq_ax.set_xlabel("Expected −log₁₀(p)")
    qq_ax.set_ylabel("Observed −log₁₀(p)")
    qq_ax.set_title("B  QQ: 4,996 known null variants", loc="left")

    for panel in (ax, qq_ax):
        panel.spines[["top", "right"]].set_visible(False)

    fig.suptitle(
        "Simulated GWAS: 2,000 individuals, 5,000 independent variants",
        fontsize=14, y=0.98,
    )
    fig.text(
        0.06, 0.025,
        "Predefined repetition 0. Synthetic coordinates; no LD simulated. "
        "QQ reference uses i/(m+1); no confidence envelope.",
        fontsize=9, color="#444444",
    )
    fig.tight_layout(rect=(0, 0.07, 1, 0.94))

    output.mkdir(parents=True, exist_ok=True)
    for extension in ("png", "pdf"):
        path = output / f"n2000_rep000_manhattan_qq.{extension}"
        fig.savefig(path, dpi=200)
        print("Saved:", path.relative_to(root))
    plt.close(fig)

    qq.to_csv(
        output / "n2000_rep000_qq_coordinates.tsv", sep="\t", index=False
    )
    print("\nCausal variants:")
    print(causal[["variant_id", "P"]].to_string(index=False))
    print("\nNull variants in QQ plot:", len(qq))


if __name__ == "__main__":
    main()
