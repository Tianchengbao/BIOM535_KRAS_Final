"""
Part 1: KRAS signature score in the Taylor cohort (GSE21034)

Question: do primary and metastatic prostate tumors differ in their
HALLMARK_KRAS_SIGNALING_UP score?

Run this file first:
    python part1_taylor.py

The functions in the first half (loading a dataset, ssGSEA scoring, Welch
test, Hedges g) are also used by part 2 and part 3.
"""

import hashlib
import json
import time
from pathlib import Path

import gseapy as gp
import numpy as np
import pandas as pd
import requests
import statsmodels.api as sm
from scipy import optimize, stats

ROOT = Path(__file__).resolve().parent
SOURCES = json.loads((ROOT / "data" / "sources.json").read_text())

GROUPS = ["Primary", "Metastatic"]
GENE_SET = "HALLMARK_KRAS_SIGNALING_UP"
MIN_COVERAGE = 0.70   # an array has to measure at least 70% of the signature genes
SEED = 5350
N_BOOT = 10000

# ssGSEA settings (GSEApy), kept the same for every dataset
SSGSEA_ARGS = dict(
    sample_norm_method="rank",
    correl_norm_type="rank",
    weight=0.25,
    min_size=15,
    max_size=500,
    permutation_num=0,
    threads=1,
    seed=SEED,
    no_plot=True,
)


# ---------------------------------------------------------------------------
# Input files
# ---------------------------------------------------------------------------

def download(url, path, tries=4):
    """Download one GEO file. The NCBI server sometimes refuses a request,
    so wait a little and try again before giving up."""
    path.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(1, tries + 1):
        print(f"Downloading {path.name} (attempt {attempt})", flush=True)
        try:
            response = requests.get(url, timeout=300)
            response.raise_for_status()
            path.write_bytes(response.content)
            return
        except requests.RequestException as error:
            print(f"  did not work: {error}")
            time.sleep(10)
    raise RuntimeError(f"Could not download {url}. Check the internet connection "
                       "and run the script again.")


def get_file(key):
    """Return the path of one input listed in data/sources.json.

    The annotation tables come with the repository. The four GEO series
    matrices are downloaded into data/cache/ the first time they are needed.
    """
    info = SOURCES[key]
    path = ROOT / info["path"]
    if not path.exists():
        if "url" not in info:
            raise FileNotFoundError(f"{path} should be in the repository but is missing")
        download(info["url"], path)

    # GEO rebuilds its files from time to time. Compare with the version that
    # was used for the report so that a change does not go unnoticed.
    checksum = hashlib.sha256(path.read_bytes()).hexdigest()
    if checksum != info["sha256"]:
        print(f"WARNING: {path.name} is not the same file version that was used "
              "for the report, so the numbers may not match exactly.")
    return path


def load_signature():
    """The 200 gene symbols of HALLMARK_KRAS_SIGNALING_UP (MSigDB 2026.1.Hs)."""
    return sorted(set(get_file("signature").read_text().split()))


def load_expression(study, probe_summary="median"):
    """Build the gene-by-tumor expression matrix for one dataset.

    study          "taylor", "cai", "grasso_GPL6480" or "grasso_GPL6848"
    probe_summary  how probes of the same gene are combined ("median" or "mean")

    Returns the log2 expression matrix (genes in rows), the sample table of
    the tumors that were kept, and a few numbers for the QC record.
    """
    # A GEO series matrix has "!" metadata lines, then one row per probe.
    raw = pd.read_csv(get_file(f"{study}_matrix"), sep="\t", comment="!",
                      index_col=0, na_values=["null"])
    raw.index = raw.index.astype(str)
    samples = pd.read_csv(get_file(f"{study}_samples"), sep="\t", index_col=0,
                          dtype={"unit": str})
    probes = pd.read_csv(get_file(f"{study}_probes"), sep="\t", dtype=str)

    # The sample table was prepared in the same order as the matrix columns.
    assert samples.index.equals(raw.columns), f"{study}: sample table does not match matrix"
    assert not probes.probe_id.duplicated().any(), f"{study}: probe listed twice"

    qc = {"raw_matrix_shape": list(raw.shape),
          "all_sample_groups": samples.group.value_counts().to_dict()}

    # Keep primary and metastatic tumors only. Benign tissue, cell lines and
    # xenografts are labeled differently in the sample table.
    samples = samples[samples.group.isin(GROUPS)].copy()
    expr = raw[samples.index].astype(float)
    assert not expr.T.duplicated().any(), f"{study}: two arrays have identical values"

    missing = expr.isna().mean()
    qc["fraction_missing_probes_range"] = [float(missing.min()), float(missing.max())]

    if study in ("taylor", "cai"):
        # These matrices are positive intensities on the linear scale.
        assert (expr > 0).all().all(), f"{study}: expected positive intensities"
        qc["tumor_intensity_min_median_max"] = np.quantile(expr.to_numpy(), [0, 0.5, 1]).tolist()
        expr = np.log2(expr)
    # The Grasso values are already log2(tumor / benign reference), so they
    # are not logged a second time.

    # Probe ID -> gene symbol. Probes without one approved symbol are not in
    # the mapping table and drop out here.
    symbol = probes.set_index("probe_id").gene_symbol
    mapped = expr.index.intersection(symbol.index)
    expr = expr.loc[mapped]
    expr.index = symbol.loc[mapped].to_numpy()
    genes = expr.groupby(level=0, sort=True).agg(probe_summary)
    qc["genes_after_collapse"] = len(genes)

    # ssGSEA ranks genes within a tumor, so a gene needs a value in every
    # tumor. Missing values are not imputed. Constant genes carry no information.
    genes = genes.dropna()
    genes = genes[genes.max(axis=1) > genes.min(axis=1)]

    qc.update(n_genes=len(genes), n_tumors=len(samples), mapped_probes=len(mapped))
    return genes, samples, qc


# ---------------------------------------------------------------------------
# Scoring and statistics
# ---------------------------------------------------------------------------

def ssgsea_scores(genes, gene_set):
    """Raw ssGSEA enrichment score of one gene set for every column of `genes`."""
    result = gp.ssgsea(data=genes, gene_sets={GENE_SET: gene_set}, outdir=None,
                       verbose=False, **SSGSEA_ARGS)
    scores = result.res2d.set_index("Name")["ES"].astype(float)
    scores = scores.reindex(genes.columns)
    assert np.isfinite(scores).all(), "ssGSEA returned a missing score"
    return scores


def welch_test(primary, metastatic):
    """Two-sided Welch t test. The difference is always metastatic minus primary."""
    a = np.asarray(primary, dtype=float)
    b = np.asarray(metastatic, dtype=float)
    n_a, n_b = len(a), len(b)
    var_a, var_b = a.var(ddof=1), b.var(ddof=1)

    difference = float(b.mean() - a.mean())
    se = np.sqrt(var_a / n_a + var_b / n_b)
    # Welch-Satterthwaite degrees of freedom, needed for the confidence interval
    df = (var_a / n_a + var_b / n_b) ** 2 / (
        (var_a / n_a) ** 2 / (n_a - 1) + (var_b / n_b) ** 2 / (n_b - 1))
    t_crit = stats.t.ppf(0.975, df)
    test = stats.ttest_ind(b, a, equal_var=False)

    return {
        "n_primary": n_a,
        "n_metastatic": n_b,
        "mean_primary": float(a.mean()),
        "mean_metastatic": float(b.mean()),
        "sd_primary": float(a.std(ddof=1)),
        "sd_metastatic": float(b.std(ddof=1)),
        "mean_difference": difference,
        "standard_error": float(se),
        "ci_low": float(difference - t_crit * se),
        "ci_high": float(difference + t_crit * se),
        "welch_df": float(df),
        "t_statistic": float(test.statistic),
        "p_value": float(test.pvalue),
    }


def hedges_g(primary, metastatic):
    """Difference in means divided by the pooled SD, with the small-sample
    correction. Raw ES values are on a different scale on every platform, so
    this is what gets compared between studies.

    Works on 1-D arrays, and row by row on 2-D arrays (used for the bootstrap
    and for the 1,000 gene sets in part 2).
    """
    a = np.asarray(primary, dtype=float)
    b = np.asarray(metastatic, dtype=float)
    n_a, n_b = a.shape[-1], b.shape[-1]
    df = n_a + n_b - 2
    pooled_var = ((n_a - 1) * a.var(axis=-1, ddof=1) + (n_b - 1) * b.var(axis=-1, ddof=1)) / df
    correction = 1 - 3 / (4 * df - 1)
    return correction * (b.mean(axis=-1) - a.mean(axis=-1)) / np.sqrt(pooled_var)


def hedges_g_with_ci(primary, metastatic):
    """Hedges g with a 95% percentile bootstrap interval.

    Tumors are resampled with replacement inside each group, so the group
    sizes stay the same in every bootstrap sample.
    """
    a = np.asarray(primary, dtype=float)
    b = np.asarray(metastatic, dtype=float)
    rng = np.random.default_rng(SEED)
    boot_a = rng.choice(a, (N_BOOT, len(a)))
    boot_b = rng.choice(b, (N_BOOT, len(b)))
    low, high = np.quantile(hedges_g(boot_a, boot_b), [0.025, 0.975])
    return {"g": float(hedges_g(a, b)), "g_low": float(low), "g_high": float(high)}


def compare_groups(primary, metastatic):
    """Welch test plus Hedges g for one primary vs metastatic comparison."""
    result = welch_test(primary, metastatic)
    result.update(hedges_g_with_ci(primary, metastatic))
    return result


def write_json(obj, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as handle:
        json.dump(obj, handle, indent=2)
        handle.write("\n")


# ---------------------------------------------------------------------------
# Extra checks used only for the Taylor cohort
# ---------------------------------------------------------------------------

def adjusted_difference(samples, covariates):
    """Metastatic minus primary difference from a linear model with covariates.

    covariates maps a model term to a column of the sample table. Tumors with
    a missing covariate are left out. HC3 standard errors are used because the
    two groups do not have the same variance.
    """
    design = pd.DataFrame({"metastatic": (samples.group == "Metastatic").astype(float)})
    for term, column in covariates.items():
        design[term] = pd.to_numeric(samples[column], errors="coerce")
    design = sm.add_constant(design)
    fit = sm.OLS(samples.ssgsea_ES, design, missing="drop").fit(cov_type="HC3")
    low, high = fit.conf_int().loc["metastatic"]
    return {"coefficient": float(fit.params["metastatic"]),
            "ci_low": float(low),
            "ci_high": float(high),
            "p_value": float(fit.pvalues["metastatic"]),
            "n": int(fit.nobs)}


def repeat_donor_range(primary, metastatic):
    """How much could the mean difference move if some tumors share a donor?

    The Taylor paper mentions one primary/metastasis pair and one
    metastasis/metastasis pair from the same patients, but the public tables
    do not say which samples they are. So for each possible case (leave out
    up to one primary and up to two metastatic tumors) take the worst case in
    both directions: leaving out the lowest or the highest scores gives the
    two ends of the range.
    """
    a = np.sort(primary)
    b = np.sort(metastatic)
    cases = []
    for drop_a, drop_b in [(0, 0), (1, 0), (0, 1), (1, 1), (0, 2)]:
        lowest = b[:len(b) - drop_b].mean() - a[drop_a:].mean()
        highest = b[drop_b:].mean() - a[:len(a) - drop_a].mean()
        cases.append({"omitted_primary": drop_a,
                      "omitted_metastatic": drop_b,
                      "min_difference": float(lowest),
                      "max_difference": float(highest)})
    return cases


def detectable_effect(n_a, n_b, power=0.80):
    """Smallest standardized difference that a two-sided t test (alpha 0.05)
    would detect with the given power at these group sizes.

    This only uses the group sizes, not the observed scores.
    """
    scale = np.sqrt(1 / n_a + 1 / n_b)
    df = (1 / n_a + 1 / n_b) ** 2 / ((1 / n_a) ** 2 / (n_a - 1) + (1 / n_b) ** 2 / (n_b - 1))
    t_crit = stats.t.ppf(0.975, df)

    def power_at(d):
        # under the alternative the t statistic follows a noncentral t distribution
        ncp = d / scale
        return stats.nct.sf(t_crit, df, ncp) + stats.nct.cdf(-t_crit, df, ncp)

    return float(optimize.brentq(lambda d: power_at(d) - power, 0.01, 3))


# ---------------------------------------------------------------------------
# Taylor analysis
# ---------------------------------------------------------------------------

def main():
    out = ROOT / "results" / "part1"
    out.mkdir(parents=True, exist_ok=True)

    # --- 1. Load the data and score every tumor ----------------------------
    genes, samples, qc = load_expression("taylor")
    signature = load_signature()
    measured = [g for g in signature if g in genes.index]
    if len(measured) / len(signature) < MIN_COVERAGE:
        raise ValueError("Too few signature genes are measured on the Taylor array")

    samples["ssgsea_ES"] = ssgsea_scores(genes, signature)

    # Array-level QC: flag a tumor if its overall expression level is far from
    # the others (robust z score above 6). Flagged tumors are only reported.
    # They are not removed, to avoid choosing samples after seeing the scores.
    level = genes.median(axis=0)
    mad = np.median(np.abs(level - level.median()))
    robust_z = 0.67448975 * (level - level.median()) / mad
    samples["median_log2_expression"] = level
    samples["qc_extreme_median"] = np.abs(robust_z) > 6
    qc["flagged_samples"] = samples.index[samples.qc_extreme_median].tolist()

    samples.to_csv(out / "sample_scores.tsv", sep="\t", index_label="geo_accession")
    genes.to_csv(out / "gene_expression.tsv.gz", sep="\t")   # read again by parts 2 and 3
    coverage = pd.DataFrame({"gene_symbol": signature,
                             "measured": [g in genes.index for g in signature]})
    coverage.to_csv(out / "signature_coverage.tsv", sep="\t", index=False)

    # --- 2. Main comparison: metastatic minus primary ------------------------
    is_met = samples.group == "Metastatic"
    primary = samples.loc[~is_met, "ssgsea_ES"].to_numpy()
    metastatic = samples.loc[is_met, "ssgsea_ES"].to_numpy()

    main_result = compare_groups(primary, metastatic)
    main_result["matched_genes"] = len(measured)
    main_result["total_signature_genes"] = len(signature)
    main_result["expression_gene_universe"] = len(genes)

    # --- 3. Does the result depend on one choice or on one tumor? ------------
    checks = {}

    # rank-based test instead of the t test
    rank_test = stats.mannwhitneyu(metastatic, primary, alternative="two-sided",
                                   method="asymptotic")
    checks["mann_whitney_u"] = float(rank_test.statistic)
    checks["mann_whitney_p"] = float(rank_test.pvalue)

    # bootstrap interval for the raw mean difference
    rng = np.random.default_rng(SEED)
    boot_a = rng.choice(primary, (N_BOOT, len(primary))).mean(axis=1)
    boot_b = rng.choice(metastatic, (N_BOOT, len(metastatic))).mean(axis=1)
    checks["bootstrap_mean_difference_ci"] = np.quantile(boot_b - boot_a, [0.025, 0.975]).tolist()

    # leave out one metastatic tumor at a time (there are only 19)
    loo = [float(np.delete(metastatic, i).mean() - primary.mean())
           for i in range(len(metastatic))]
    loo_table = pd.DataFrame({"omitted_sample": samples.index[is_met], "mean_difference": loo})
    loo_table.to_csv(out / "leave_one_out.tsv", sep="\t", index=False)
    checks["leave_one_out_difference_range"] = [min(loo), max(loo)]

    # combine probes of a gene by the mean instead of the median
    genes_mean, _, _ = load_expression("taylor", probe_summary="mean")
    scores_mean = ssgsea_scores(genes_mean, signature)
    checks["mean_probe_collapse"] = welch_test(scores_mean[~is_met], scores_mean[is_met])

    # adjust for Gleason grade, then for grade and age at diagnosis
    checks["grade_HC3"] = adjusted_difference(
        samples, {"biopsy_gleason": "biopsy_gleason_grade"})
    checks["age_grade_HC3"] = adjusted_difference(
        samples, {"age_at_diagnosis": "age", "biopsy_gleason": "biopsy_gleason_grade"})

    # Table S1 of the paper describes two of the 19 "metastatic" samples as
    # locally progressive lesions. Repeat the test without them.
    local = samples.site.str.contains("locally progressive", case=False, na=False)
    assert local.sum() == 2 and is_met[local].all(), "expected two locally progressive lesions"
    checks["site_restriction"] = welch_test(primary, samples.loc[is_met & ~local, "ssgsea_ES"])
    checks["site_restriction"]["omitted_samples"] = samples.loc[local, "sample_id"].tolist()

    # possible repeat donors
    cases = repeat_donor_range(primary, metastatic)
    checks["possible_repeat_donors"] = {
        "scenarios": cases,
        "contrast_range": [min(c["min_difference"] for c in cases),
                           max(c["max_difference"] for c in cases)],
    }

    # how large a difference could 131 vs 19 tumors detect at all?
    checks["approximate_80percent_power_minimum_detectable_d"] = detectable_effect(
        len(primary), len(metastatic))

    write_json({"primary": main_result,
                "sensitivity": checks,
                "qc": qc,
                "ssgsea_parameters": SSGSEA_ARGS,
                "bootstrap_repetitions": N_BOOT,
                "bootstrap_seed": SEED},
               out / "summary.json")

    print(f"Taylor: {len(primary)} primary / {len(metastatic)} metastatic tumors, "
          f"{len(measured)}/{len(signature)} signature genes measured")
    print(f"Mean difference = {main_result['mean_difference']:.2f}, "
          f"P = {main_result['p_value']:.6g}")


if __name__ == "__main__":
    main()
