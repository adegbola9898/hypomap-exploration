"""Plot predefined group GWAS scans and target-effect intervals."""

import hashlib
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


def main():
    base = Path(__file__).resolve().parent
    teaching = base / "evidence" / "teaching"
    final = base / "evidence" / "final"

    preserved = json.loads((teaching / "preserved_files.json").read_text())
    for relative, expected in preserved["sha256"].items():
        actual = hashlib.sha256((teaching / relative).read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f"Evidence checksum mismatch: {relative}")

    manifest = json.loads((final / "completion.json").read_text())
    source = final / "results.tsv"
    if hashlib.sha256(source.read_bytes()).hexdigest() != manifest["results_sha256"]:
        raise ValueError("Final model-results checksum mismatch.")

    generation = json.loads((teaching / "generation.json").read_text())
    if generation["source_results_sha256"] != manifest["results_sha256"]:
        raise ValueError("Teaching scans reference different final results.")

    models = pd.read_csv(source, sep="\t")
    models = models.loc[models.repetition.eq(0)].copy()
    variants = pd.read_csv(teaching / "variants.tsv", sep="\t")

    # Cumulative synthetic genomic coordinates, with a gap between chromosomes.
    offsets = {}
    ticks = []
    cursor = 0
    for chromosome in range(1, 39):
        length = int(
            variants.loc[variants.chromosome.eq(chromosome), "position"].max()
        )
        offsets[chromosome] = cursor
        ticks.append(cursor + length / 2)
        cursor += length + 10000

    scans = {}
    maximum = 5.0
    for scenario in ("A", "B", "C"):
        for group in ("intact", "neutered"):
            report = pd.read_csv(
                teaching / f"{scenario}_{group}" / "scan.Y.glm.linear",
                sep=r"\s+",
            )
            joined = variants.merge(
                report, left_on="variant_id", right_on="ID",
                validate="one_to_one",
            )
            if len(joined) != 5000:
                raise ValueError("Incomplete scan.")
            if (
                not joined.TEST.eq("ADD").all()
                or not joined.P.between(0, 1).all()
                or not np.isfinite(joined.P).all()
            ):
                raise ValueError("Invalid association results.")

            joined["x"] = (
                joined.chromosome.map(offsets) + joined.position
            )
            joined["logp"] = -np.log10(
                joined.P.clip(lower=np.nextafter(0.0, 1.0))
            )
            maximum = max(maximum, float(joined.logp.max()))
            scans[(scenario, group)] = joined

    ymax = maximum * 1.10
    colors = {"intact": "#376784", "neutered": "#D55E00",
              "interaction": "#76528B"}
    scenario_titles = {
        "A": "A: Same effects, unequal samples",
        "B": "B: Different effects, larger samples",
        "C": "C: Different effects, smaller samples",
    }

    fig, axes = plt.subplots(
        3, 3, figsize=(17, 11),
        gridspec_kw={"width_ratios": [1.25, 1.25, 1]},
    )
    interval_min = min(-0.05, float(models.ci_lower.min()) - 0.05)
    interval_max = float(models.ci_upper.max()) + 0.05

    for row_index, scenario in enumerate(("A", "B", "C")):
        fits = models.loc[models.scenario.eq(scenario)].set_index("effect")
        for column, group in enumerate(("intact", "neutered")):
            ax = axes[row_index, column]
            scan = scans[(scenario, group)]
            null = scan.loc[~scan.is_target]
            point_colors = np.where(
                null.chromosome.to_numpy() % 2 == 0, "#B9C7D3", "#708DA5"
            )
            ax.scatter(
                null.x, null.logp, c=point_colors, s=5,
                alpha=0.75, linewidths=0, rasterized=True,
            )
            target = scan.loc[scan.is_target]
            ax.scatter(
                target.x, target.logp, marker="D",
                color="#D55E00", s=36, zorder=4,
            )
            ax.axhline(5, color="0.35", linestyle="--", linewidth=1)
            ax.set_ylim(-0.15, ymax)
            ax.set_xlim(0, cursor)
            shown = [1, 5, 10, 15, 20, 25, 30, 35, 38]
            ax.set_xticks(
                [ticks[index - 1] for index in shown], shown
            )
            ax.set_title(
                f"{scenario} — {group.capitalize()}, n = {int(fits.loc[group, 'n']):,}",
                fontsize=11,
            )
            if column == 0:
                ax.set_ylabel("−log₁₀(p)")
            if row_index == 2:
                ax.set_xlabel("Synthetic canine chromosome")
            ax.spines[["top", "right"]].set_visible(False)

        ax = axes[row_index, 2]
        for y, effect in zip([2, 1, 0], ["intact", "neutered", "interaction"]):
            fit = fits.loc[effect]
            ax.errorbar(
                fit.estimate, y,
                xerr=np.array([
                    [fit.estimate - fit.ci_lower],
                    [fit.ci_upper - fit.estimate],
                ]),
                fmt="o", color=colors[effect], capsize=4, markersize=5,
            )
            ax.scatter(
                fit.true_effect, y, marker="x", color="black",
                s=45, linewidths=1.5, zorder=5,
            )
        ax.axvline(0, color="0.6", linewidth=1, linestyle=":")
        ax.set_yticks([2, 1, 0], ["Intact", "Neutered", "Interaction"])
        ax.set_ylim(-0.65, 2.65)
        ax.set_xlim(interval_min, interval_max)
        ax.set_title(scenario_titles[scenario], fontsize=10)
        ax.text(
            0.03, 0.96,
            f"Interaction p = {fits.loc['interaction', 'p_value']:.3g}",
            transform=ax.transAxes, va="top", fontsize=9,
        )
        if row_index == 2:
            ax.set_xlabel("Effect per A allele; interaction = slope difference")
        ax.spines[["top", "right"]].set_visible(False)

    handles = [
        Line2D([], [], marker="D", color="#D55E00", linestyle="none",
               label="Designated target variant"),
        Line2D([], [], color="0.35", linestyle="--",
               label="Scan-wide p = 0.00001"),
        Line2D([], [], marker="o", color="0.35",
               label="Estimate and ordinary 95% CI"),
        Line2D([], [], marker="x", color="black", linestyle="none",
               label="Generating effect"),
    ]
    fig.suptitle(
        "Group association signals and formal effect differences",
        fontsize=17, y=0.98,
    )
    fig.legend(
        handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.95),
        ncol=4, frameon=False, fontsize=10,
    )
    fig.text(
        0.06, 0.035,
        "Predefined final repetition 0 in each scenario. "
        "Target genotypes and phenotypes preserved; 4,999 independent null variants added.\n"
        "Manhattan panels share a vertical scale. Interaction inference uses the combined Python model "
        "and the predefined single-target p < 0.05 threshold.\n"
        "Synthetic coordinates; no LD or real canine loci. These examples do not estimate power.",
        fontsize=10, color="0.3",
    )
    fig.subplots_adjust(
        left=0.06, right=0.98, bottom=0.15, top=0.86,
        hspace=0.45, wspace=0.35,
    )

    destination = base / "figures"
    destination.mkdir(parents=True, exist_ok=True)
    for extension in ("png", "pdf"):
        path = destination / f"phase_b_teaching.{extension}"
        fig.savefig(path, dpi=200, bbox_inches="tight")
        print("Saved:", path)
    plt.close(fig)


if __name__ == "__main__":
    main()
