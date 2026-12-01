# Data used by the three scripts

The analysis starts from public processed microarray expression matrices. Each script downloads its missing matrices through verified HTTPS and checks the saved SHA-256 value before reading them. The runtime manifest is [sources.json](sources.json); its paths are relative to the project root. No raw CEL processing is required.

## Expression matrices

| Manifest key | Source | Input scale | Included arrays |
| --- | --- | --- | --- |
| `taylor_matrix` | GSE21034 / GPL10264 | Positive RMA-processed linear signals; log2 once | 131 primary, 19 GEO-labeled metastatic |
| `cai_matrix` | GSE32269 / GPL96 | Positive MAS5 linear signals; log2 once | 22 primary, 29 metastatic |
| `grasso_GPL6480_matrix` | GSE35988 / GPL6480 | Normalized log2 tumor/common benign reference ratios | 49 primary, 27 metastatic |
| `grasso_GPL6848_matrix` | GSE35988 / GPL6848 | Normalized log2 tumor/common benign reference ratios | 10 primary, 8 metastatic |

The four compressed matrices total 81,145,771 bytes. They are downloaded into `cache/`, which is excluded from Git and the ZIP. Their exact URLs and hashes are in the manifest. All other runtime inputs listed there are bundled. Each platform is processed and scored separately; raw ssGSEA values are never pooled across platforms.

## Supplied probe maps

The two-column `*_probes.tsv` files map a probe ID to one approved gene symbol. They were prepared from the public annotations below and the frozen **2026-11-04 HGNC** snapshot. These are annotation inputs, with no expression scores, group tests or outcome-based gene selection. Regenerating the annotation extracts is not a step in the three-file analysis; their derivation is documented here for inspection.

- **Taylor:** use `ID` and `GB_ACC` from the GPL10264 platform table. Strip RefSeq accession version suffixes and map to approved HGNC genes by exact RefSeq accession. Exclude unmapped probes and the four probes with ambiguous gene mappings. Retain one symbol per probe, giving 17,603 mapped probes. The full mapping audit, original platform fields and source URL/hash are preserved under `provenance/`.
- **Cai:** use `ID` and `Gene ID` from `GPL96.annot.gz`. Retain probes whose annotation contains exactly one distinct Entrez ID and whose ID maps to exactly one approved HGNC symbol. This yields 16,404 mapped probes. The original annotation URL/hash and a probe-level mapping audit are preserved under `provenance/`.
- **Grasso:** use the non-control Agilent `ID` and `GENE` fields from GPL6480 and GPL6848. The biological-probe annotations are identical on these two platforms, so both use `grasso_probes.tsv`. Retain probes with a unique approved HGNC Entrez mapping. The original non-control probe extract and platform URLs/hashes are preserved under `provenance/`.

The scripts take the median across probes mapping to each gene. For Taylor and Cai, this follows log2 transformation; Taylor also repeats scoring with mean probe aggregation as a sensitivity check. Taylor removes zero-variance genes; Cai also removes exactly constant floored rows. Grasso takes the median across available probes, then retains only complete, variable genes across that platform's eligible tumors. Missing values are not imputed. The resulting gene universes contain 17,529, 10,958, 15,404 and 11,664 genes, respectively.

## Supplied sample tables

Each `*_samples.tsv` retains all arrays in GEO matrix order, with `geo_accession` as the key. `group` determines inclusion; only `Primary` and `Metastatic` enter scoring. `unit` determines which array scores are averaged before external group comparisons. Public specimen labels are not proof of independent patients.

- **Taylor:** start from GEO sample characteristics, including tumor type, sample ID and biopsy Gleason score. Exclude 29 adjacent benign samples, four cell lines and two xenografts. Join diagnostic age, lesion site and treatment fields from the original paper's Table S1 using sample ID. All 150 tumors match. Two GEO-labeled metastatic lesions are described as locally progressive in Table S1; retain the original labels in the main analysis, then omit those two in a sensitivity check. The unit is the specimen ID. An earlier comparison to pinned cBioPortal records confirmed labels, but those patient IDs repeat specimen labels and cannot resolve donor reuse.
- **Cai:** classify the 55 arrays using the GEO tissue and metastasis fields; exclude four normal bone marrow arrays. For primary tumors, extract the specimen code from the linked CEL filename; for metastatic tumors, use the description code, checked against the filename. GSM799482's description says `418B`, while the filename says `419B`; use `419B`. Drop the optional letter suffix to obtain the numeric base code. Six primary A/B pairs are averaged **after array-level scoring**, producing 16 primary and 29 metastatic codes. Donor linkage across distinct codes is unknown.
- **Grasso:** use the channel 2 tissue field; channel 1 is the pooled benign reference. Check sample titles, tissue groups and platform formats against original Table S10. Exclude 12 benign arrays on GPL6480 and 16 on GPL6848. Each retained expression specimen is a separate unit labeled `sample:<GSM>`. The RNA platforms are analyzed separately; DNA copy-number platforms are not used. A donor crosswalk is unavailable.

Age in the Taylor sensitivity model is age at diagnosis. Treatment strings include records with uncertain timing; an empty field does not establish untreated status. Cai compares hormone-naive primary tissue with androgen-deprived, castration-resistant bone metastases. Grasso compares treatment-naive prostatectomy tissue with heavily treated rapid-autopsy metastases. These differences limit attribution to metastasis itself.

## Fixed signature

`kras_signature.txt` contains the 200 genes in **HALLMARK_KRAS_SIGNALING_UP, MSigDB v2026.1.Hs**. The source Hallmark GMT and symbol-mapping audit are in `provenance/`. Only the old symbol `IL1RL2` was changed, to the approved symbol `IL36R`. The set is fixed across analyses, with no selection using the tumor group labels. KRAS itself is not a member.

The measured gene counts are 176/200 in Taylor, 176/200 in Cai, 177/200 on Grasso GPL6480 and 135/200 on GPL6848. Coverage below 70% permits only a descriptive comparison. The score measures expression of a KRAS-associated program; it is not a direct assay of KRAS mutation, activity or dependency.

## Provenance records

`provenance/` contains the original source manifests, frozen HGNC snapshot, Hallmark GMT, annotation audits and small extracts of Taylor Table S1 and Grasso Table S10. Paths inside the original manifests document the earlier analysis folder; they are historical source records. The current three scripts use only the paths in **sources.json**.

These records identify the original GEO platform annotations and publisher supplements, so the supplied annotations can be traced to their sources. The original source files and frozen annotations retain their providers' attribution and terms. No private clinical data are included.

- [Taylor](https://doi.org/10.1016/j.ccr.2010.05.026) · [GSE21034](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE21034)
- [Cai](https://doi.org/10.1172/JCI66666) · [GSE32269](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE32269)
- [Grasso](https://doi.org/10.1038/nature11125) · [GSE35988](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE35988)
- [MSigDB v2026.1.Hs Hallmark GMT](https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.1.Hs/h.all.v2026.1.Hs.symbols.gmt) · [HGNC](https://www.genenames.org/download/)
