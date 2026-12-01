"""
Part 3: does the Taylor result show up in other studies?

Scores the same signature in Cai (GSE32269) and in the two expression
platforms of Grasso (GSE35988), repeats the comparison with only the genes
measured on all four platforms, and draws the three-panel figure of the report.

Run after parts 1 and 2:
    python part3_validation.py
"""

import json

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import gridspec, transforms

from part1_taylor import (GROUPS, MIN_COVERAGE, ROOT, SEED, compare_groups, hedges_g_with_ci,
                          load_expression, load_signature, ssgsea_scores, write_json)

matplotlib.use("Agg")   # only write image files, do not open a window

# key in data/sources.json, study name, GEO platform, GEO series
EXTERNAL = [
    ("cai", "Cai", "GPL96", "GSE32269"),
    ("grasso_GPL6480", "Grasso", "GPL6480", "GSE35988"),
    ("grasso_GPL6848", "Grasso", "GPL6848", "GSE35988"),
]

GROUP_COLORS = {"Primary": "#287A9B", "Metastatic": "#CB6844"}
FOREST_COLORS = ["#176980", "#294a70", "#72797b", "#88898a"]


# ---------------------------------------------------------------------------
# Helper functions
# ---------------------------------------------------------------------------

def average_by_specimen(samples, scores, column="ssgsea_ES"):
    """One score per specimen: arrays with the same specimen code are averaged.

    This matters for Cai, where six primary tumors were run on two arrays
    (A and B). Without averaging, those six tumors would count twice.
    """
    table = samples[["group", "unit"]].copy()
    table[column] = scores
    assert table.groupby("unit").group.nunique().max() == 1, "a specimen is in both groups"
    units = table.groupby(["unit", "group"], as_index=False).agg(
        **{column: (column, "mean"), "n_arrays": (column, "size")})
    return units


def split_groups(table, column="ssgsea_ES"):
    primary = table.loc[table.group == "Primary", column].to_numpy()
    metastatic = table.loc[table.group == "Metastatic", column].to_numpy()
    return primary, metastatic


def coverage_table(signature, genes):
    return pd.DataFrame({"gene_symbol": signature,
                         "measured": [g in genes.index for g in signature]})


def mean_gene_z(genes):
    """Simple score for the common-gene check: z-score every gene across the
    tumors of one platform, then average the z-scores within each tumor."""
    values = genes.to_numpy(dtype=float)
    mean = values.mean(axis=1, keepdims=True)
    sd = values.std(axis=1, ddof=1, keepdims=True)
    z = (values - mean) / sd
    return pd.Series(z.mean(axis=0), index=genes.columns)


# ---------------------------------------------------------------------------
# Figure 1 of the report
# ---------------------------------------------------------------------------

def draw_panel_a(ax, taylor):
    """Taylor scores by group, one dot per tumor."""
    rng = np.random.default_rng(SEED)   # only used to spread the dots sideways
    labels = []
    for x, group in enumerate(GROUPS):
        values = taylor.loc[taylor.group == group, "ssgsea_ES"].to_numpy()
        labels.append(f"{group}\n{len(values)} tumors")
        jitter = rng.uniform(-0.155, 0.155, len(values))
        ax.scatter(x + jitter, values, s=12, color=GROUP_COLORS[group], alpha=0.56,
                   linewidth=0, zorder=2)
        ax.boxplot(values, positions=[x], widths=0.47, showfliers=False,
                   boxprops={"color": "#303e49"},
                   medianprops={"color": "#172b38", "linewidth": 1.7},
                   whiskerprops={"color": "#72808b"},
                   capprops={"color": "#72808b"}, zorder=3)
    ax.set(xticks=[0, 1], xticklabels=labels, xlim=(-0.5, 1.5),
           ylabel="Signature score (raw ES)")


def draw_panel_b(ax, random_g, kras_g):
    """Histogram of Hedges g for the random gene sets, with the KRAS set marked."""
    ax.hist(random_g, bins=25, color="#abc6c8", edgecolor="white", linewidth=0.45)
    ax.axvline(kras_g, color="#944927", ls="--", lw=2)
    ax.text(0.98, 0.98, f"KRAS set\n{kras_g:.2f}", ha="right", va="top",
            transform=ax.transAxes, fontsize=11, color="#944927", linespacing=1.1)
    ax.set(xlabel="Standardized difference (g)", ylabel="Number of gene sets")


def draw_panel_c(fig, ax, effects):
    """Forest plot: Hedges g and 95% interval for each study and platform."""
    # Row labels sit left and right of the axes: x is given as a fraction of
    # the figure width, y in data units so that it lines up with the row.
    beside = transforms.blended_transform_factory(fig.transFigure, ax.transData)
    n_rows = len(effects)
    ax.axvline(0, color="#86909b", linewidth=0.8, ls="--")
    for i, row in effects.iterrows():
        y = n_rows - 1 - i    # first study at the top
        color = FOREST_COLORS[i]
        # an asterisk and an open circle mark a platform below the coverage threshold
        name = f"{row.study}  {row.platform}" + ("" if row.passes_coverage else "*")
        ax.text(0.026, y + 0.16, name, transform=beside, ha="left", va="center",
                fontsize=11, fontweight="bold")
        ax.text(0.026, y - 0.24, f"{int(row.n_primary)} / {int(row.n_metastatic)}",
                transform=beside, ha="left", va="center", fontsize=11, color="#576574")
        ax.hlines(y, row.g_low, row.g_high, colors=color, linewidth=1.6)
        ax.plot(row.g, y, marker="o", ms=6, mec=color,
                mfc=color if row.passes_coverage else "white")
        ax.text(0.765, y, f"{row.g:.2f} [{row.g_low:.2f}, {row.g_high:.2f}]",
                transform=beside, ha="left", va="center", fontsize=11)
    ax.text(0.026, n_rows - 0.42, "Primary / metastatic", transform=beside, fontsize=11)
    ax.text(0.765, n_rows - 0.42, "g [95% interval]", transform=beside, fontsize=11,
            weight="bold")
    ax.set(yticks=[], ylim=(-0.55, n_rows - 0.48),
           xlabel="Metastatic minus primary (Hedges g)")
    ax.spines["left"].set_visible(False)


def make_figure(taylor, effects, random_g, kras_g):
    """Panels A, B and C correspond to parts 1, 2 and 3."""
    plt.rcParams.update({
        "font.size": 11,
        "font.family": "DejaVu Sans",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.labelcolor": "#263646",
        "text.color": "#172b38",
        "axes.edgecolor": "#75818a",
        "axes.linewidth": 0.7,
        "pdf.fonttype": 42,
    })
    # 7 inches is the text width of the report, so the 11 pt labels are not rescaled
    fig = plt.figure(figsize=(7, 5.8))
    grid = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.02, 1.05],
                             left=0.118, right=0.96, bottom=0.10, top=0.91,
                             wspace=0.53, hspace=0.76)

    ax_a = fig.add_subplot(grid[0, 0])
    ax_b = fig.add_subplot(grid[0, 1])
    fig.text(0.025, 0.97, "A   Discovery cohort", size=12, weight="bold", va="top")
    fig.text(0.535, 0.97, "B   Matched gene sets", size=12, weight="bold", va="top")
    draw_panel_a(ax_a, taylor)
    draw_panel_b(ax_b, random_g, kras_g)

    # Panel C uses the bottom row, but narrower than the grid cell so that the
    # study names (left) and the numbers (right) fit beside it.
    bottom = grid[1, :].get_position(fig)
    ax_c = fig.add_axes([0.37, bottom.y0, 0.385, bottom.height])
    fig.text(0.025, bottom.y1 + 0.053, "C   Effects within each study and platform",
             size=12, weight="bold", va="bottom")
    draw_panel_c(fig, ax_c, effects)

    out = ROOT / "results" / "figures"
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / "main_figure.png", dpi=300, facecolor="white")
    fig.savefig(out / "main_figure.pdf", facecolor="white")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Analysis
# ---------------------------------------------------------------------------

def main():
    out = ROOT / "results" / "part3"
    out.mkdir(parents=True, exist_ok=True)

    part1 = ROOT / "results" / "part1"
    part2 = ROOT / "results" / "part2"
    if not (part1 / "sample_scores.tsv").exists() or not (part2 / "summary.json").exists():
        raise SystemExit("Run part1_taylor.py and part2_specificity.py first.")

    signature = load_signature()

    # --- 1. Taylor result from part 1 (first row of the forest plot) ---------
    taylor = pd.read_csv(part1 / "sample_scores.tsv", sep="\t", index_col=0,
                         dtype={"unit": str})
    taylor_genes = pd.read_csv(part1 / "gene_expression.tsv.gz", sep="\t", index_col=0)
    n_measured = len(set(signature) & set(taylor_genes.index))
    primary, metastatic = split_groups(taylor)
    row = {"study": "Taylor", "platform": "GPL10264", "series": "GSE21034",
           "matched_genes": n_measured, "total_genes": len(signature),
           "passes_coverage": n_measured / len(signature) >= MIN_COVERAGE}
    row.update(compare_groups(primary, metastatic))
    rows = [row]

    # --- 2. Score the external studies ---------------------------------------
    # Every platform is scored and tested on its own. Raw ES values depend on
    # the platform, so only the standardized effects are put side by side.
    datasets = [("Taylor", "GPL10264", taylor_genes, taylor)]   # for step 3
    unit_tables = []
    qc_record = {}
    for key, study, platform, series in EXTERNAL:
        genes, samples, qc = load_expression(key)
        n_measured = len(set(signature) & set(genes.index))
        coverage = n_measured / len(signature)

        array_scores = ssgsea_scores(genes, signature)
        units = average_by_specimen(samples, array_scores)
        primary, metastatic = split_groups(units)
        result = compare_groups(primary, metastatic)

        row = {"study": study, "platform": platform, "series": series,
               "matched_genes": n_measured, "total_genes": len(signature),
               "passes_coverage": coverage >= MIN_COVERAGE}
        row.update(result)
        rows.append(row)

        qc["signature_coverage"] = coverage
        qc["analysis_unit"] = "specimen code" if key == "cai" else "specimen"
        if key == "cai":
            # Cai is the planned replication test. The rule was fixed before
            # these scores were calculated: enough signature genes measured,
            # and the whole 95% CI of the difference below zero.
            qc["replication_rule"] = "Coverage >=70% and upper Welch 95% CI <0"
            qc["replication_criterion_met"] = bool(coverage >= MIN_COVERAGE
                                                   and result["ci_high"] < 0)
            # The biopsy codes may not all be different patients. How far does
            # the difference move if up to three metastatic specimens are dropped?
            met_sorted = np.sort(metastatic)
            qc["drop_up_to_three_metastatic_point_difference_range"] = [
                float(met_sorted[:-3].mean() - primary.mean()),
                float(met_sorted[3:].mean() - primary.mean()),
            ]
        qc_record[key] = qc

        samples.assign(ssgsea_ES=array_scores).to_csv(
            out / f"{key}_array_scores.tsv", sep="\t", index_label="geo_accession")
        coverage_table(signature, genes).to_csv(
            out / f"{key}_signature_coverage.tsv", sep="\t", index=False)
        unit_tables.append(units.assign(study=study, platform=platform, series=series))
        datasets.append((study, platform, genes, samples))

    effects = pd.DataFrame(rows)
    effects.to_csv(out / "cross_study_effects.tsv", sep="\t", index=False)
    effects.iloc[1:].to_csv(out / "external_effects.tsv", sep="\t", index=False)
    pd.concat(unit_tables, ignore_index=True).to_csv(
        out / "unit_scores.tsv", sep="\t", index=False)
    write_json(qc_record, out / "quality_checks.json")

    # --- 3. Same comparison with the genes measured on all four platforms ----
    # The platforms measure different subsets of the signature (135 to 177
    # genes). This checks whether that alone explains why the studies disagree.
    # It uses a simpler score than ssGSEA, so it is only a rough check.
    common = set(signature)
    for _, _, genes, _ in datasets:
        common &= set(genes.index)
    common = sorted(common)
    pd.DataFrame({"gene_symbol": common}).to_csv(out / "common_genes.tsv", sep="\t", index=False)

    common_rows = []
    common_units = []
    for study, platform, genes, samples in datasets:
        selected = genes.loc[common]
        z = mean_gene_z(selected)
        # adding a constant to a gene (for example a different reference
        # sample) must not change its z-score
        shifted = mean_gene_z(selected.add(np.linspace(-30, 30, len(common)), axis=0))
        assert np.allclose(shifted, z, rtol=0, atol=1e-10)

        units = average_by_specimen(samples, z, "mean_gene_z")
        primary, metastatic = split_groups(units, "mean_gene_z")
        row = {"study": study, "platform": platform, "common_genes": len(common),
               "n_primary": len(primary), "n_metastatic": len(metastatic),
               "mean_primary": float(primary.mean()),
               "mean_metastatic": float(metastatic.mean())}
        row.update(hedges_g_with_ci(primary, metastatic))
        common_rows.append(row)
        common_units.append(units.assign(study=study, platform=platform))

    pd.DataFrame(common_rows).to_csv(out / "common_gene_effects.tsv", sep="\t", index=False)
    pd.concat(common_units, ignore_index=True).to_csv(
        out / "common_gene_unit_scores.tsv", sep="\t", index=False)

    # --- 4. Figure with one panel per part -----------------------------------
    random_sets = pd.read_csv(part2 / "matched_gene_sets.tsv", sep="\t")
    kras_g = json.loads((part2 / "summary.json").read_text())["signature_g"]
    make_figure(taylor, effects, random_sets.hedges_g, kras_g)

    print(effects[["study", "platform", "n_primary", "n_metastatic", "matched_genes",
                   "g", "g_low", "g_high"]].to_string(index=False))
    print(f"Common-gene check: {len(common)} genes")
    print("Figure saved to results/figures/main_figure.png")


if __name__ == "__main__":
    main()
