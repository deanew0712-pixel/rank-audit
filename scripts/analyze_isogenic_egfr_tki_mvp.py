#!/usr/bin/env python3
"""Build the descriptive outputs for the frozen minimal isogenic EGFR-TKI benchmark."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data" / "processed" / "isogenic_egfr_tki_mvp"
DEFAULT_OUT = ROOT / "reports" / "bib_methodology_audit" / "isogenic_mvp"
PRIMARY_VARIANTS = ("L861Q", "S768I", "G719S")
ANCHOR_VARIANTS = ("L858R",)
ANALYSIS_VARIANTS = PRIMARY_VARIANTS + ANCHOR_VARIANTS
PRIMARY_DRUGS = ("afatinib", "osimertinib")
LAB_CLUSTERS = {
    "BANNO_2016_CAS": "KINDAI_SHARED_AUTHORS",
    "OIKI_2025_CELLS": "KINDAI_SHARED_AUTHORS",
    "MASUZAWA_2017_ONCOTARGET": "KEIO_YASUDA",
    "SHI_2023_APSB": "HUST_HANSOH",
    "MUSIB_2022_IASLC_POSTER": "ALLIST_FURMONERTINIB",
}


def load_inputs() -> tuple[pd.DataFrame, pd.DataFrame]:
    programmes = pd.read_csv(DATA_DIR / "programmes.csv")
    observations = pd.read_csv(DATA_DIR / "observations.csv")
    if set(observations.programme_id) - set(programmes.programme_id):
        missing = sorted(set(observations.programme_id) - set(programmes.programme_id))
        raise ValueError(f"Observation programme IDs absent from programme table: {missing}")
    if (observations.ic50_nm <= 0).any():
        raise ValueError("All IC50 values must be positive")
    observations["laboratory_cluster"] = observations.programme_id.map(LAB_CLUSTERS)
    return programmes, observations


def edge_summary(observations: pd.DataFrame) -> pd.DataFrame:
    eligible = observations[
        observations.variant_normalized.isin(PRIMARY_VARIANTS)
        & observations.drug_normalized.isin(PRIMARY_DRUGS)
        & observations.censoring.eq("none")
    ].copy()
    rows: list[dict[str, object]] = []
    for (variant, drug), group in eligible.groupby(
        ["variant_normalized", "drug_normalized"], sort=True
    ):
        values = group.ic50_nm.to_numpy(dtype=float)
        median = float(np.median(values))
        rows.append(
            {
                "variant": variant,
                "drug": drug,
                "n_programmes": group.programme_id.nunique(),
                "n_laboratory_clusters": group.laboratory_cluster.nunique(),
                "median_ic50_nm": median,
                "minimum_ic50_nm": float(values.min()),
                "maximum_ic50_nm": float(values.max()),
                "fold_range": float(values.max() / values.min()),
                "mad_log10_ic50": float(
                    np.median(np.abs(np.log10(values) - np.median(np.log10(values))))
                ),
                "meets_three_programme_gate": group.programme_id.nunique() >= 3,
            }
        )
    return pd.DataFrame(rows)


def paired_summary(observations: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    eligible = observations[
        observations.variant_normalized.isin(ANALYSIS_VARIANTS)
        & observations.drug_normalized.isin(PRIMARY_DRUGS)
        & observations.censoring.eq("none")
    ]
    wide = eligible.pivot_table(
        index=["programme_id", "laboratory_cluster", "variant_normalized"],
        columns="drug_normalized",
        values="ic50_nm",
        aggfunc="first",
    ).reset_index()
    wide = wide.dropna(subset=list(PRIMARY_DRUGS)).copy()
    wide["log10_osimertinib_to_afatinib_ratio"] = np.log10(
        wide.osimertinib / wide.afatinib
    )
    wide["afatinib_lower_ic50"] = wide.afatinib < wide.osimertinib

    rows: list[dict[str, object]] = []
    for variant, group in wide.groupby("variant_normalized", sort=True):
        ratios = group.log10_osimertinib_to_afatinib_ratio.to_numpy(dtype=float)
        k = group.programme_id.nunique()
        s = int(group.afatinib_lower_ic50.sum())
        rows.append(
            {
                "variant": variant,
                "n_paired_programmes": k,
                "n_laboratory_clusters": group.laboratory_cluster.nunique(),
                "n_afatinib_lower_ic50": s,
                "direction_proportion": s / k,
                "reporting_bound_lower": s / k,
                "reporting_bound_upper": s / k,
                "median_log10_ratio": float(np.median(ratios)),
                "minimum_log10_ratio": float(ratios.min()),
                "maximum_log10_ratio": float(ratios.max()),
            }
        )
    return wide, pd.DataFrame(rows)


def temporal_replication_summary(
    paired_rows: pd.DataFrame, programmes: pd.DataFrame
) -> pd.DataFrame:
    frame = paired_rows.merge(
        programmes[["programme_id", "split"]], on="programme_id", validate="many_to_one"
    )
    frame = frame[frame.variant_normalized.isin(PRIMARY_VARIANTS)]
    rows: list[dict[str, object]] = []
    for (variant, split), group in frame.groupby(["variant_normalized", "split"], sort=True):
        rows.append(
            {
                "variant": variant,
                "split": split,
                "n_paired_programmes": group.programme_id.nunique(),
                "n_laboratory_clusters": group.laboratory_cluster.nunique(),
                "n_afatinib_lower_ic50": int(group.afatinib_lower_ic50.sum()),
                "direction_proportion": float(group.afatinib_lower_ic50.mean()),
                "median_log10_osimertinib_to_afatinib_ratio": float(
                    group.log10_osimertinib_to_afatinib_ratio.median()
                ),
            }
        )
    return pd.DataFrame(rows)


def drug_identity_control(paired_rows: pd.DataFrame, programmes: pd.DataFrame) -> pd.DataFrame:
    """Compare uncommon-variant drug contrasts with L858R in the same programme."""
    anchors = paired_rows[paired_rows.variant_normalized.eq("L858R")][
        ["programme_id", "log10_osimertinib_to_afatinib_ratio", "afatinib_lower_ic50"]
    ].rename(
        columns={
            "log10_osimertinib_to_afatinib_ratio": "l858r_log10_ratio",
            "afatinib_lower_ic50": "l858r_afatinib_lower_ic50",
        }
    )
    uncommon = paired_rows[paired_rows.variant_normalized.isin(PRIMARY_VARIANTS)].copy()
    frame = uncommon.merge(anchors, on="programme_id", how="inner", validate="many_to_one")
    frame = frame.merge(
        programmes[["programme_id", "split"]], on="programme_id", validate="many_to_one"
    )
    frame = frame.rename(
        columns={
            "variant_normalized": "variant",
            "log10_osimertinib_to_afatinib_ratio": "uncommon_log10_ratio",
            "afatinib_lower_ic50": "uncommon_afatinib_lower_ic50",
        }
    )
    frame["genotype_by_drug_log10_contrast"] = (
        frame.uncommon_log10_ratio - frame.l858r_log10_ratio
    )
    frame["ratio_of_drug_ratios"] = 10 ** frame.genotype_by_drug_log10_contrast
    frame["drug_order_differs_from_l858r"] = (
        frame.uncommon_afatinib_lower_ic50 != frame.l858r_afatinib_lower_ic50
    )
    return frame[
        [
            "programme_id",
            "split",
            "laboratory_cluster",
            "variant",
            "afatinib",
            "osimertinib",
            "uncommon_log10_ratio",
            "l858r_log10_ratio",
            "genotype_by_drug_log10_contrast",
            "ratio_of_drug_ratios",
            "uncommon_afatinib_lower_ic50",
            "l858r_afatinib_lower_ic50",
            "drug_order_differs_from_l858r",
        ]
    ].sort_values(["variant", "split", "programme_id"])


def l858r_anchor_coverage(
    paired_rows: pd.DataFrame, programmes: pd.DataFrame
) -> pd.DataFrame:
    """Report whether each primary peer-reviewed programme has both L858R drug values."""
    primary = programmes[programmes.evidence_tier.str.contains("peer-reviewed")][
        ["programme_id", "split"]
    ].copy()
    anchors = paired_rows[paired_rows.variant_normalized.eq("L858R")][
        [
            "programme_id",
            "laboratory_cluster",
            "afatinib",
            "osimertinib",
            "log10_osimertinib_to_afatinib_ratio",
        ]
    ].copy()
    frame = primary.merge(anchors, on="programme_id", how="left", validate="one_to_one")
    frame["paired_l858r_anchor_available"] = frame.afatinib.notna() & frame.osimertinib.notna()
    frame["anchor_status"] = np.where(
        frame.paired_l858r_anchor_available,
        "paired L858R afatinib and osimertinib available",
        "paired L858R values not reported",
    )
    return frame.sort_values(["split", "programme_id"])


def plot_programme_estimates(observations: pd.DataFrame, output: Path) -> None:
    palette = {
        "BANNO_2016_CAS": "#0072B2",
        "MASUZAWA_2017_ONCOTARGET": "#009E73",
        "SHI_2023_APSB": "#D55E00",
        "OIKI_2025_CELLS": "#CC79A7",
        "MUSIB_2022_IASLC_POSTER": "#6B7280",
    }
    labels = {
        "BANNO_2016_CAS": "Banno 2016",
        "MASUZAWA_2017_ONCOTARGET": "Masuzawa 2017",
        "SHI_2023_APSB": "Shi 2023",
        "OIKI_2025_CELLS": "Oiki 2025",
        "MUSIB_2022_IASLC_POSTER": "Musib 2022 poster",
    }
    frame = observations[
        observations.variant_normalized.isin(("L861Q", "S768I"))
        & observations.drug_normalized.isin(PRIMARY_DRUGS)
        & observations.censoring.eq("none")
    ].copy()
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 5.0), sharey=True)
    x_lookup = {"afatinib": 0, "osimertinib": 1}
    offsets = np.linspace(-0.12, 0.12, len(palette))
    offset_lookup = dict(zip(palette, offsets))
    for ax, variant in zip(axes, ("L861Q", "S768I")):
        subset = frame[frame.variant_normalized.eq(variant)]
        for programme_id, paired in subset.groupby("programme_id"):
            if set(paired.drug_normalized) == set(PRIMARY_DRUGS):
                paired = paired.set_index("drug_normalized").loc[list(PRIMARY_DRUGS)]
                xs = [x_lookup[drug] + offset_lookup[programme_id] for drug in PRIMARY_DRUGS]
                ax.plot(
                    xs,
                    paired.ic50_nm,
                    color=palette[programme_id],
                    linewidth=0.9,
                    alpha=0.55,
                    zorder=2,
                )
        for row in subset.itertuples(index=False):
            x = x_lookup[row.drug_normalized] + offset_lookup[row.programme_id]
            ax.scatter(
                x,
                row.ic50_nm,
                s=48,
                color=palette[row.programme_id],
                edgecolor="white",
                linewidth=0.7,
                zorder=3,
                label=labels[row.programme_id],
            )
        ax.set_title(variant, fontsize=12, fontweight="bold")
        ax.set_xticks([0, 1], ["Afatinib", "Osimertinib"])
        ax.set_yscale("log")
        ax.grid(axis="y", color="#D1D5DB", linewidth=0.7, alpha=0.8)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Cell-viability IC50 (nM, log scale)")
    handles, legend_labels = axes[0].get_legend_handles_labels()
    dedup = dict(zip(legend_labels, handles))
    fig.legend(
        dedup.values(), dedup.keys(), loc="lower center", bbox_to_anchor=(0.5, 0.035),
        ncol=3, frameon=False, fontsize=8
    )
    fig.suptitle("Programme-level isogenic EGFR-TKI estimates", fontsize=13, fontweight="bold")
    fig.text(
        0.5,
        0.16,
        "Lines connect paired measurements within a programme; no pooled-effect model is fitted.",
        ha="center",
        fontsize=8.5,
        color="#4B5563",
    )
    fig.tight_layout(rect=(0, 0.23, 1, 0.92))
    fig.savefig(output, dpi=600, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def write_report(
    programmes: pd.DataFrame,
    edges: pd.DataFrame,
    paired: pd.DataFrame,
    temporal: pd.DataFrame,
    identity_control: pd.DataFrame,
    anchor_coverage: pd.DataFrame,
    output: Path,
) -> None:
    qualifying = edges[edges.meets_three_programme_gate]
    lines = [
        "# Minimal isogenic EGFR-TKI benchmark results",
        "",
        "This report implements protocol v0.1.0. It is descriptive and does not estimate a random-effects variance component.",
        "",
        "## Coverage",
        "",
        f"- Curated programmes: {programmes.programme_id.nunique()} ({(programmes.evidence_tier.str.contains('peer-reviewed')).sum()} peer-reviewed; one poster programme).",
        f"- Variant-drug edges meeting the frozen three-programme gate: {len(qualifying)}.",
        "- G719S lacks three exact afatinib programmes and therefore does not meet the paired-primary-drug gate; it remains a documented coverage gap.",
        "",
        "## Programme-level heterogeneity",
        "",
        edges.to_markdown(index=False, floatfmt=".3f"),
        "",
        "Absolute IC50 values varied across programmes, including an 18-fold range for L861Q-afatinib. A raw afatinib-lower direction was observed in every paired L861Q and S768I programme, but this direction is not interpreted as genotype-specific without the L858R drug-identity anchor below.",
        "",
        "## Paired-drug direction",
        "",
        paired.to_markdown(index=False, floatfmt=".3f"),
        "",
        "## Prespecified temporal split",
        "",
        temporal.to_markdown(index=False, floatfmt=".3f"),
        "",
        "The development direction was reproduced in the available validation programmes for L861Q and S768I. The split remains descriptive because each cell contains only one or two programmes and Banno 2016 and Oiki 2025 share a laboratory lineage.",
        "",
        "## Drug-identity control",
        "",
        anchor_coverage.to_markdown(index=False, floatfmt=".3f"),
        "",
        "A paired L858R anchor was available in three of four primary programmes: two of two development programmes and one of two validation programmes. Shi 2023 did not report paired L858R values, so the strong-baseline control could not be applied to that validation programme.",
        "",
        identity_control.to_markdown(index=False, floatfmt=".3f"),
        "",
        "L858R showed the same afatinib-lower order in the two development programmes, so those raw uncommon-variant directions do not exceed drug identity. In Oiki 2025, afatinib and osimertinib IC50 values were 0.39 and 0.20 nM for L858R, 0.20 and 4.50 nM for L861Q, and 1.50 and 68.0 nM for S768I, producing programme-internal genotype-by-drug order reversals. Oiki and development-set Banno share four authors and Kindai University affiliations: the calendar split provides temporal separation but not laboratory separation. This result is a positive control for identifiability, not laboratory-independent genotype-specific efficacy evidence. No exact paired Ba/F3 WT or exon-19-deletion anchor was available in the qualifying programmes.",
        "",
        "The reporting bounds collapse to the observed proportion only within programmes whose complete tables or figures establish that both drugs were tested and numerically reported. They do not bound unpublished programmes; publication bias remains unidentified.",
        "",
        "## Independence qualification",
        "",
        "Banno 2016 and Oiki 2025 are separate experimental programmes but share four authors and Kindai University affiliations. L861Q therefore represents four programmes from three laboratory clusters; S768I represents three programmes from two clusters. No inferential p-value treats these programmes as exchangeable independent studies.",
    ]
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    programmes, observations = load_inputs()
    edges = edge_summary(observations)
    paired_rows, paired = paired_summary(observations)
    temporal = temporal_replication_summary(paired_rows, programmes)
    identity_control = drug_identity_control(paired_rows, programmes)
    anchor_coverage = l858r_anchor_coverage(paired_rows, programmes)
    edges.to_csv(args.output_dir / "isogenic_edge_summary.csv", index=False)
    paired_rows.to_csv(args.output_dir / "isogenic_paired_programme_estimates.csv", index=False)
    paired.to_csv(args.output_dir / "isogenic_paired_summary.csv", index=False)
    temporal.to_csv(args.output_dir / "isogenic_temporal_replication.csv", index=False)
    identity_control.to_csv(args.output_dir / "isogenic_drug_identity_control.csv", index=False)
    anchor_coverage.to_csv(args.output_dir / "isogenic_l858r_anchor_coverage.csv", index=False)
    plot_programme_estimates(observations, args.output_dir / "isogenic_programme_estimates.png")
    write_report(
        programmes,
        edges,
        paired,
        temporal,
        identity_control,
        anchor_coverage,
        args.output_dir / "ISOGENIC_MVP_RESULTS.md",
    )
    print(f"Wrote minimal isogenic benchmark outputs to {args.output_dir}")


if __name__ == "__main__":
    main()
