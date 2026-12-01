"""
Part 2: is the Taylor difference special to the KRAS gene set?

A low P value in part 1 does not tell us whether the KRAS signature is unusual.
Many genes could differ between primary and metastatic tumors. Here 1,000
random gene sets are drawn that look like the signature (same number of genes,
similar expression level and variability), scored the same way, and compared
with the signature.

Run after part 1:
    python part2_specificity.py
"""

import gseapy as gp
import numpy as np
import pandas as pd

from part1_taylor import GENE_SET, ROOT, SSGSEA_ARGS, hedges_g, load_signature, write_json

N_SETS = 1000
N_BINS = 5          # 5 x 5 grid of mean expression and SD
MATCH_SEED = 53502
BATCH = 3           # tumors scored per GSEApy call


def main():
    # --- 1. Taylor expression matrix and scores from part 1 ------------------
    part1 = ROOT / "results" / "part1"
    if not (part1 / "gene_expression.tsv.gz").exists():
        raise SystemExit("Run part1_taylor.py first.")
    genes = pd.read_csv(part1 / "gene_expression.tsv.gz", sep="\t", index_col=0)
    samples = pd.read_csv(part1 / "sample_scores.tsv", sep="\t", index_col=0)
    assert genes.columns.equals(samples.index)

    kras_genes = sorted(set(load_signature()) & set(genes.index))

    # --- 2. Put every gene into a mean-expression bin and an SD bin ----------
    # The bins use all 150 tumors together. The group labels are not used here.
    # rank(method="first") breaks ties so that the five bins have equal size.
    bins = pd.DataFrame({
        "mean_bin": pd.qcut(genes.mean(axis=1).rank(method="first"), N_BINS, labels=False) + 1,
        "sd_bin": pd.qcut(genes.std(axis=1).rank(method="first"), N_BINS, labels=False) + 1,
    })
    bins["in_signature"] = bins.index.isin(kras_genes)

    # For each of the 25 cells: how many signature genes are in it, and which
    # other genes could replace them.
    cells = []
    strata = []
    for (mean_bin, sd_bin), cell in bins.groupby(["mean_bin", "sd_bin"]):
        n_signature = int(cell.in_signature.sum())
        candidates = cell.index[~cell.in_signature].to_numpy()
        assert len(candidates) >= n_signature, "not enough genes left in this cell"
        cells.append((n_signature, candidates))
        strata.append({"mean_bin": mean_bin, "sd_bin": sd_bin,
                       "signature_genes": n_signature,
                       "available_control_genes": len(candidates)})

    # --- 3. Draw the random gene sets ----------------------------------------
    # Each set takes the same number of genes from every cell as the signature.
    rng = np.random.default_rng(MATCH_SEED)
    random_sets = {}
    for i in range(1, N_SETS + 1):
        members = []
        for n_signature, candidates in cells:
            members.extend(rng.choice(candidates, size=n_signature, replace=False).tolist())
        random_sets[f"control_{i:04d}"] = sorted(members)

    # --- 4. Score the signature and the 1,000 sets with the same settings ----
    # GSEApy keeps detailed results for every gene set in memory, so only a few
    # tumors are scored per call.
    gene_sets = {GENE_SET: kras_genes, **random_sets}
    pieces = []
    for start in range(0, genes.shape[1], BATCH):
        batch = genes.iloc[:, start:start + BATCH]
        result = gp.ssgsea(data=batch, gene_sets=gene_sets, outdir=None, verbose=False,
                           **SSGSEA_ARGS)
        es = result.res2d.pivot(index="Name", columns="Term", values="ES").astype(float)
        pieces.append(es.loc[batch.columns, list(gene_sets)])
        if (start + BATCH) % 30 == 0:
            print(f"Scored {start + BATCH}/{genes.shape[1]} Taylor samples", flush=True)
    scores = pd.concat(pieces)      # rows = tumors, columns = gene sets

    # the signature scores should be the ones from part 1
    assert np.allclose(scores[GENE_SET], samples.ssgsea_ES, rtol=0, atol=1e-6)

    # --- 5. Compare the effect sizes -----------------------------------------
    # One Hedges g per gene set (metastatic minus primary).
    primary = scores[samples.group == "Primary"].to_numpy().T
    metastatic = scores[samples.group == "Metastatic"].to_numpy().T
    g = pd.Series(hedges_g(primary, metastatic), index=scores.columns)

    kras_g = float(g[GENE_SET])
    random_g = g.drop(GENE_SET)
    n_extreme = int((random_g.abs() >= abs(kras_g)).sum())

    # Note: this is a benchmark across gene sets, not a second P value for the
    # tumors. The random sets match expression level and variability, but not
    # how strongly the genes in a set are correlated with each other.
    summary = {
        "signature_g": kras_g,
        "signature_genes": len(kras_genes),
        "n_matched_sets": N_SETS,
        "matched_at_least_as_extreme": n_extreme,
        "fraction_at_least_as_extreme": n_extreme / N_SETS,
        "add_one_tail_fraction": (n_extreme + 1) / (N_SETS + 1),
        "control_g_median": float(random_g.median()),
        "control_g_central_95pct": random_g.quantile([0.025, 0.975]).tolist(),
        "matching_seed": MATCH_SEED,
    }

    out = ROOT / "results" / "part2"
    out.mkdir(parents=True, exist_ok=True)
    random_g.rename_axis("set_name").rename("hedges_g").to_csv(
        out / "matched_gene_sets.tsv", sep="\t")
    pd.DataFrame(strata).to_csv(out / "matching_strata.tsv", sep="\t", index=False)
    write_json(summary, out / "summary.json")

    print(f"{n_extreme}/{N_SETS} random gene sets had an absolute effect at least "
          "as large as the KRAS signature.")


if __name__ == "__main__":
    main()
