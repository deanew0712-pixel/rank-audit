from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "reports/bib_methodology_audit/figures"

COLORS = {
    "ink": "#24313A",
    "epdri": "#356B8C",
    "drug": "#D28B31",
    "cross": "#4F8A63",
    "interaction": "#A6574E",
    "muted": "#8A959C",
    "light": "#EEF2F3",
}


def save_figure(fig: plt.Figure, stem: str) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / f"{stem}.png", dpi=600, bbox_inches="tight", facecolor="white")
    fig.savefig(OUT / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def workflow_figure() -> None:
    fig, ax = plt.subplots(figsize=(13.5, 5.4))
    ax.set_xlim(0, 12)
    ax.set_ylim(0, 5.4)
    ax.axis("off")

    stages = [
        (0.20, 3.1, 2.05, 1.35, "1  Label audit", "Freeze sources; identity QC;\nmodel-level independence"),
        (2.55, 3.1, 2.05, 1.35, "2  Strong baseline", "Drug identity; rank\ntransport; OncoKB"),
        (4.90, 3.1, 2.05, 1.35, "3  Increment test", "Whole-model holdout;\ndrug + genotype"),
        (7.25, 3.1, 2.05, 1.35, "4  Escalation gate", "Frozen ESM sensitivity;\nBoltz if identifiable"),
        (9.60, 3.1, 2.05, 1.35, "5  Evidence lifecycle", "Isogenic programmes;\nversioned conflicts"),
    ]
    for index, (x, y, w, h, title, body) in enumerate(stages):
        color = [COLORS["epdri"], COLORS["drug"], COLORS["interaction"], COLORS["cross"], COLORS["ink"]][index]
        box = FancyBboxPatch(
            (x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.05",
            linewidth=1.6, edgecolor=color, facecolor="white"
        )
        ax.add_patch(box)
        ax.text(x + 0.16, y + h - 0.30, title, fontsize=10.2, fontweight="bold", color=color, va="top")
        ax.text(x + 0.16, y + h - 0.67, body, fontsize=8.2, color=COLORS["ink"], va="top", linespacing=1.35)
        if index < len(stages) - 1:
            ax.add_patch(FancyArrowPatch((x + w + 0.08, y + h / 2), (x + w + 0.38, y + h / 2), arrowstyle="-|>", mutation_scale=14, linewidth=1.2, color=COLORS["muted"]))

    ax.text(0.4, 2.45, "Staged interpretation gates", fontsize=12, fontweight="bold", color=COLORS["ink"])
    gates = [
        (0.4, "Coverage", "Enough models and matched drugs\nto run; not proof of performance"),
        (3.35, "Increment", "Effect and interval beyond drug identity;\nnon-detection is not equivalence"),
        (6.55, "Portability", "Train drug ranks in one screen;\ntest them in the other"),
        (9.2, "Falsification", "Retain coherent conflicts;\nquarantine rather than overwrite"),
    ]
    for x, title, body in gates:
        ax.text(x, 1.92, title, fontsize=10.5, fontweight="bold", color=COLORS["ink"])
        ax.text(x, 1.62, body, fontsize=8.8, color=COLORS["ink"], va="top", linespacing=1.28)

    ax.add_patch(FancyBboxPatch((0.4, 0.27), 11.1, 0.63, boxstyle="round,pad=0.02,rounding_size=0.04", linewidth=0, facecolor=COLORS["light"]))
    ax.text(0.65, 0.585, "Case study boundary", fontsize=10.2, fontweight="bold", color=COLORS["ink"], va="center")
    ax.text(2.85, 0.585, "EGFR-mutant models and 4-5 TKIs; no patient outcome used for model selection, stopping, or significance testing", fontsize=9.5, color=COLORS["ink"], va="center")
    save_figure(fig, "Figure_1_audit_workflow")


def results_figure() -> None:
    gdsc_summary = pd.read_csv(ROOT / "reports/bib_orthogonal_signal/gdsc2_external_validation/gdsc2_metric_summary.csv")
    prism_summary = pd.read_csv(ROOT / "reports/bib_orthogonal_signal/prism_external_validation/prism_metric_summary.csv")
    cross = pd.read_csv(ROOT / "reports/bib_methodology_audit/cross_screen_drug_identity/cross_screen_metric_summary.csv")
    increment = pd.read_csv(ROOT / "reports/bib_methodology_audit/genotype_incremental/incremental_metric_summary.csv")
    fur = pd.read_csv(ROOT / "reports/bib_orthogonal_signal/furmonertinib_temporal_stress_test/furmonertinib_pairwise_construct_audit.csv")

    fig, axes = plt.subplots(2, 2, figsize=(11.8, 9.2))
    ax_a, ax_b, ax_c, ax_d = axes.flatten()

    # A: full-panel within-screen comparison.
    rows = []
    for screen, table, mean_col, low_col, high_col in [
        ("GDSC2", gdsc_summary.query("endpoint == 'LN_IC50' and metric == 'spearman'"), "point_mean", "ci95_lower", "ci95_upper"),
        ("PRISM", prism_summary, "mean_spearman", "ci95_lower", "ci95_upper"),
    ]:
        for method in ["epdri_class_prior", "loo_global_drug"]:
            row = table.loc[table["method"].eq(method)].iloc[0]
            rows.append((screen, method, row[mean_col], row[low_col], row[high_col]))
    x = np.arange(2)
    width = 0.34
    for offset, method, label, color in [
        (-width / 2, "epdri_class_prior", "Frozen EPDRI", COLORS["epdri"]),
        (width / 2, "loo_global_drug", "Drug identity", COLORS["drug"]),
    ]:
        values = [next(item for item in rows if item[0] == screen and item[1] == method) for screen in ["GDSC2", "PRISM"]]
        means = np.array([item[2] for item in values])
        lower = means - np.array([item[3] for item in values])
        upper = np.array([item[4] for item in values]) - means
        ax_a.bar(x + offset, means, width, color=color, label=label)
        ax_a.errorbar(x + offset, means, yerr=[lower, upper], fmt="none", ecolor=COLORS["ink"], capsize=3, linewidth=1)
    ax_a.set_xticks(x, ["GDSC2\n4 TKIs", "PRISM\n5 TKIs"])
    ax_a.set_ylabel("Mean within-model Spearman")
    ax_a.set_ylim(-0.05, 1.02)
    ax_a.legend(frameon=False, fontsize=9, loc="upper right")
    ax_a.set_title("A  Within-screen ranking", loc="left", fontweight="bold")

    # B: common-drug cross-screen transport.
    methods = ["within_screen_drug_identity", "cross_screen_drug_identity"]
    labels = ["Within-screen", "From other screen"]
    colors = [COLORS["drug"], COLORS["cross"]]
    for offset, method, label, color in zip([-width / 2, width / 2], methods, labels, colors):
        subset = cross.loc[cross["method"].eq(method)].set_index("target_screen")
        means = np.array([subset.loc[screen, "mean_spearman"] for screen in ["GDSC2", "PRISM"]])
        lows = np.array([subset.loc[screen, "ci95_lower"] for screen in ["GDSC2", "PRISM"]])
        highs = np.array([subset.loc[screen, "ci95_upper"] for screen in ["GDSC2", "PRISM"]])
        ax_b.bar(x + offset, means, width, color=color, label=label)
        ax_b.errorbar(x + offset, means, yerr=[means - lows, highs - means], fmt="none", ecolor=COLORS["ink"], capsize=3, linewidth=1)
    ax_b.set_xticks(x, ["GDSC2 target", "PRISM target"])
    ax_b.set_ylabel("Mean Spearman, 4 common TKIs")
    ax_b.set_ylim(-0.05, 1.02)
    ax_b.legend(frameon=False, fontsize=9, loc="upper right")
    ax_b.set_title("B  Drug-identity portability", loc="left", fontweight="bold")

    # C: categorical genotype increment.
    interaction = increment.loc[increment["method"].eq("drug_plus_genotype_interaction")].set_index("screen")
    delta = np.array([interaction.loc[screen, "delta_interaction_vs_drug_only"] for screen in ["GDSC2", "PRISM"]])
    low = np.array([interaction.loc[screen, "delta_ci95_lower"] for screen in ["GDSC2", "PRISM"]])
    high = np.array([interaction.loc[screen, "delta_ci95_upper"] for screen in ["GDSC2", "PRISM"]])
    ax_c.axhline(0, color=COLORS["muted"], linewidth=1)
    ax_c.errorbar(x, delta, yerr=[delta - low, high - delta], fmt="o", markersize=8, color=COLORS["interaction"], ecolor=COLORS["ink"], capsize=4)
    ax_c.set_xticks(x, ["GDSC2", "PRISM"])
    ax_c.set_ylabel("Delta Spearman vs drug-only")
    ax_c.set_ylim(-0.12, 0.24)
    ax_c.set_title("C  Class-by-drug increment", loc="left", fontweight="bold")
    ax_c.text(0, delta[0] + 0.025, f"{delta[0]:+.2f}", ha="center", fontsize=9)
    ax_c.text(1, delta[1] + 0.025, f"{delta[1]:+.2f}", ha="center", fontsize=9)

    # D: coherent single-program falsification event.
    values = np.sort(fur.loc[fur["frozen_class"].ne("unknown"), "recomputed_fold_lower_ic50"].to_numpy())
    jitter = np.linspace(-0.12, 0.12, len(values))
    ax_d.scatter(np.zeros(len(values)) + jitter, values, s=45, color=COLORS["interaction"], edgecolor="white", linewidth=0.7)
    median = float(np.median(values))
    ax_d.hlines(median, -0.24, 0.24, color=COLORS["ink"], linewidth=2)
    ax_d.axhline(1, color=COLORS["muted"], linewidth=1, linestyle="--")
    ax_d.set_xlim(-0.45, 0.45)
    ax_d.set_xticks([0], ["13 constructs\none programme"])
    ax_d.set_ylabel("Osimertinib IC50 / furmonertinib IC50")
    ax_d.set_ylim(0, max(values) + 0.8)
    ax_d.set_title("D  Post-lock falsification event", loc="left", fontweight="bold")
    ax_d.text(0.43, median, f"median {median:.2f}", va="center", ha="right", fontsize=9)
    ax_d.text(0, 0.34, "Frozen prior concordance: 0/13", ha="center", fontsize=9, color=COLORS["interaction"])

    for axis in axes.flatten():
        axis.spines["top"].set_visible(False)
        axis.spines["right"].set_visible(False)
        axis.tick_params(labelsize=9)
        axis.grid(axis="y", color="#D9DFE2", linewidth=0.6, alpha=0.7)
        axis.set_axisbelow(True)
    fig.subplots_adjust(hspace=0.38, wspace=0.30)
    save_figure(fig, "Figure_2_benchmark_audit_results")


def instability_and_isogenic_figure() -> None:
    consistency = pd.read_csv(
        ROOT / "reports/bib_orthogonal_signal/prism_external_validation/gdsc_prism_rank_consistency.csv"
    )
    observations = pd.read_csv(
        ROOT / "data/processed/isogenic_egfr_tki_mvp/observations.csv"
    )
    programmes = pd.read_csv(
        ROOT / "data/processed/isogenic_egfr_tki_mvp/programmes.csv"
    )
    observations = observations[
        observations["variant_normalized"].isin(["L858R", "L861Q", "S768I"])
        & observations["drug_normalized"].isin(["afatinib", "osimertinib"])
        & observations["censoring"].eq("none")
    ].copy()
    palette = {
        "BANNO_2016_CAS": "#0072B2",
        "MASUZAWA_2017_ONCOTARGET": "#009E73",
        "SHI_2023_APSB": "#D55E00",
        "OIKI_2025_CELLS": "#CC79A7",
    }
    labels = {
        "BANNO_2016_CAS": "Banno 2016",
        "MASUZAWA_2017_ONCOTARGET": "Masuzawa 2017",
        "SHI_2023_APSB": "Shi 2023",
        "OIKI_2025_CELLS": "Oiki 2025",
    }

    paired = observations.pivot_table(
        index=["programme_id", "variant_normalized"],
        columns="drug_normalized",
        values="ic50_nm",
        aggfunc="first",
    ).dropna(subset=["afatinib", "osimertinib"]).reset_index()
    paired["log10_ratio"] = np.log10(paired.osimertinib / paired.afatinib)
    paired = paired.merge(
        programmes[["programme_id", "split"]], on="programme_id", validate="many_to_one"
    )
    anchors = paired[paired.variant_normalized.eq("L858R")][
        ["programme_id", "log10_ratio"]
    ].rename(columns={"log10_ratio": "l858r_log10_ratio"})
    contrasts = paired[paired.variant_normalized.isin(["L861Q", "S768I"])].merge(
        anchors, on="programme_id", validate="many_to_one"
    )
    contrasts["genotype_drug_contrast"] = (
        contrasts.log10_ratio - contrasts.l858r_log10_ratio
    )

    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.8), gridspec_kw={"width_ratios": [1.15, 1, 1]})
    ax_a, ax_b, ax_c = axes
    values = consistency["spearman_gdsc_ln_ic50_vs_prism_auc"].to_numpy(dtype=float)
    x = np.arange(len(consistency))
    ax_a.axhline(0, color=COLORS["muted"], linewidth=1, linestyle="--")
    ax_a.scatter(x, values, s=58, color=COLORS["epdri"], edgecolor="white", linewidth=0.7)
    ax_a.set_xticks(x, consistency["cell_line"], rotation=35, ha="right")
    ax_a.set_ylim(-0.55, 1.12)
    ax_a.set_ylabel("GDSC2-PRISM Spearman\n(4 common TKIs)")
    ax_a.set_title("A  Model-wise cross-screen agreement", loc="left", fontweight="bold")
    ax_a.text(
        0.98, 0.03, "Seven coarse four-rank estimates;\nno reliability coefficient inferred.",
        transform=ax_a.transAxes, fontsize=8.2, color=COLORS["ink"], va="bottom", ha="right"
    )

    variant_order = ["L858R", "L861Q", "S768I"]
    x_lookup = {variant: i for i, variant in enumerate(variant_order)}
    offsets = dict(zip(palette, np.linspace(-0.13, 0.13, len(palette))))
    markers = {"development": "o", "validation": "s"}
    ax_b.axhline(0, color=COLORS["muted"], linewidth=1, linestyle="--")
    for row in paired.itertuples(index=False):
        ax_b.scatter(
            x_lookup[row.variant_normalized] + offsets[row.programme_id],
            row.log10_ratio,
            s=58,
            marker=markers[row.split],
            color=palette[row.programme_id],
            edgecolor="white",
            linewidth=0.7,
            label=labels[row.programme_id],
        )
    ax_b.set_xticks(range(len(variant_order)), variant_order)
    ax_b.set_ylabel("log10(osimertinib / afatinib IC50)")
    ax_b.set_title("B  Within-programme drug order", loc="left", fontweight="bold")
    ax_b.text(
        0.02, 0.97, "Above zero: afatinib lower\nCircle: development; square: validation",
        transform=ax_b.transAxes, fontsize=7.7, va="top", color=COLORS["ink"],
        bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.82, "pad": 1.5},
    )

    contrast_order = ["L861Q", "S768I"]
    contrast_x = {variant: i for i, variant in enumerate(contrast_order)}
    ax_c.axhline(0, color=COLORS["muted"], linewidth=1, linestyle="--")
    for row in contrasts.itertuples(index=False):
        ax_c.scatter(
            contrast_x[row.variant_normalized] + offsets[row.programme_id],
            row.genotype_drug_contrast,
            s=58,
            marker=markers[row.split],
            color=palette[row.programme_id],
            edgecolor="white",
            linewidth=0.7,
            label=labels[row.programme_id],
        )
    ax_c.set_xticks(range(len(contrast_order)), contrast_order)
    ax_c.set_ylabel("Uncommon minus L858R\nlog10 drug ratio")
    ax_c.set_title("C  Genotype-by-drug control", loc="left", fontweight="bold")
    ax_c.text(
        0.98, 0.03, "Positive: uncommon variant shifts\ntoward afatinib vs L858R",
        transform=ax_c.transAxes, fontsize=7.7, va="bottom", ha="right", color=COLORS["ink"],
        bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.82, "pad": 1.5},
    )

    for axis in axes:
        axis.spines[["top", "right"]].set_visible(False)
        axis.grid(axis="y", color="#D9DFE2", linewidth=0.6, alpha=0.75)
        axis.set_axisbelow(True)
        axis.tick_params(labelsize=8.5)
    handles, legend_labels = ax_b.get_legend_handles_labels()
    dedup = dict(zip(legend_labels, handles))
    fig.legend(
        dedup.values(), dedup.keys(), loc="lower center", bbox_to_anchor=(0.62, 0.01),
        ncol=4, frameon=False, fontsize=8
    )
    fig.subplots_adjust(bottom=0.24, wspace=0.36)
    save_figure(fig, "Figure_3_instability_and_minimal_isogenic_benchmark")


def main() -> None:
    workflow_figure()
    results_figure()
    instability_and_isogenic_figure()


if __name__ == "__main__":
    main()
