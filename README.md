# A KRAS expression signature in primary and metastatic prostate cancer

BIOM 5350 final project, Tiancheng Bao

Do primary and metastatic prostate tumors differ in a KRAS-related expression score? This project scores the 200-gene MSigDB set **HALLMARK_KRAS_SIGNALING_UP** in every tumor with ssGSEA and compares the two groups in three public microarray studies.

- Report: [report/Final_Project_Report.pdf](report/Final_Project_Report.pdf)
- Main figure: [results/figures/main_figure.png](results/figures/main_figure.png)
- Implementation plan: [docs/implementation_plan.md](docs/implementation_plan.md)

## What is in this repository

| Path | Contents |
| --- | --- |
| [part1_taylor.py](part1_taylor.py) | Question 1: do the two groups differ in the Taylor cohort? Also holds the functions the other two scripts import (loading data, ssGSEA, Welch test, Hedges g). |
| [part2_specificity.py](part2_specificity.py) | Question 2: is the difference unusual compared with 1,000 matched random gene sets? |
| [part3_validation.py](part3_validation.py) | Question 3: does the result repeat in two other studies? Also draws the figure in the report. |
| `requirements.txt` | Pinned Python packages |
| `data/` | Gene signature, probe-to-gene tables, sample tables and the list of download links |
| `results/` | Output tables and the figure, as written by the scripts |
| `report/` | The write-up |
| `docs/` | Implementation plan and the supplied English AI conversation |

There are no notebooks. The three scripts are the whole analysis and are meant to be read in order.

## Data

All data are public.

| Study | GEO series | Platform | Primary / metastatic |
| --- | --- | --- | ---: |
| Taylor et al. 2010 | [GSE21034](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE21034) | GPL10264 | 131 / 19 |
| Cai et al. 2013 | [GSE32269](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE32269) | GPL96 | 16 / 29 |
| Grasso et al. 2012 | [GSE35988](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE35988) | GPL6480 | 49 / 27 |
| Grasso et al. 2012 | [GSE35988](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE35988) | GPL6848 | 10 / 8 |

The scripts download the four processed series matrices from GEO, about 81 MB in total, into `data/cache/` the first time they are needed. The download links are in [data/sources.json](data/sources.json). No raw CEL files are used.

The gene set comes from MSigDB release 2026.1.Hs and is saved in `data/kras_signature.txt`. The small tables in `data/` (probe to gene symbol, and which samples are primary or metastatic) were prepared from the GEO platform annotations, the GEO sample descriptions and the supplementary tables of the papers. They contain no scores or test results. [data/README.md](data/README.md) explains how each one was made.

In Cai, six primary tumors were measured on two arrays each. Their scores are averaged, so the 22 primary arrays count as 16 specimens.

## How to run

You need Python 3.12 and a macOS or Linux terminal. The CoCalc terminal works the same way. Clone the repository, open a terminal in its folder and run:

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt

python part1_taylor.py
python part2_specificity.py
python part3_validation.py
```

If Python 3.12 is called `python3` on your system, use that name in the first line.

Run the scripts in this order, because parts 2 and 3 read files written by the earlier parts. The first run needs internet access for the packages and the GEO files, and about 1 GB of free disk space. After that the scripts work offline from `data/cache/`. Runtime depends on the machine and download speed. Part 2 prints progress as it scores the matched gene sets.

The figure in the report is written to:

- `results/figures/main_figure.png`
- `results/figures/main_figure.pdf`

The result files in this repository are overwritten on every run. To see that nothing depends on the files already here, rename the `results` folder and run the three scripts again.

A few things that can happen:

- The NCBI server sometimes refuses a request. The scripts wait and try again a few times. If a download still fails, run the same command again.
- GEO rebuilds its files from time to time. If a downloaded matrix is not the version used for the report, the script prints a warning and continues. The numbers may then differ slightly.
- A message asking for part 1 or part 2 means the scripts were run out of order.

This version was checked on macOS with Python 3.12, in a new virtual environment with an empty `data/cache/` and no `results` folder. It was not tested on CoCalc or Windows.

## Expected results

All differences are metastatic minus primary. Hedges *g* is the difference in pooled standard deviation units. Its 95% interval comes from 10,000 bootstrap draws within each group (seed 5350).

| Study / platform | Primary / metastatic | Signature genes measured | Hedges *g* [95% interval] |
| --- | ---: | ---: | ---: |
| Taylor / GPL10264 | 131 / 19 | 176/200 | −1.01 [−1.58, −0.49] |
| Cai / GPL96 | 16 / 29 | 176/200 | +0.16 [−0.44, +0.83] |
| Grasso / GPL6480 | 49 / 27 | 177/200 | −1.34 [−1.98, −0.86] |
| Grasso / GPL6848 | 10 / 8 | 135/200 | −1.56 [−2.74, −0.99] |

In Taylor the metastatic group scores lower: the mean difference is −449.8, with a 95% CI of −709.4 to −190.1 and Welch P = 0.0016. The difference is still there without the two samples that the paper describes as locally progressive, and after adjusting for age and Gleason grade.

In Taylor, 479 of the 1,000 matched random gene sets had an absolute effect at least as large as the KRAS signature. A difference of this size was common among comparable gene sets.

Cai was the planned external test and does not reproduce the decrease (+55.8, 95% CI −174.4 to +286.0, P = 0.62). Both Grasso platforms go in the same direction as Taylor. They belong to one study, and the smaller platform measures only 135 of the 200 genes, which is below the planned 70% threshold, so that row is only descriptive. Using just the 107 genes measured on all four platforms gives the same pattern.

So the data support a difference within Taylor, but not a general marker of metastatic prostate cancer. The score is also not a direct measure of KRAS activity. Treatment, tissue source and array platform differ between the groups and between the studies, and the public sample labels do not prove that every sample comes from a different patient.

## Output files

```text
results/part1/   Taylor scores per tumor, signature coverage, leave-one-out table, summary.json
results/part2/   Hedges g of the 1,000 random gene sets, matching bins, summary.json
results/part3/   scores and effects for Cai and Grasso, common-gene check, QC numbers
results/figures/ main_figure.png and main_figure.pdf
```

The downloaded matrices, the intermediate Taylor gene matrix (`results/part1/gene_expression.tsv.gz`) and the virtual environment are not in Git. The setup commands create the environment. Running the scripts downloads the matrices and generates the intermediate file.

## AI use

This was a Human+AI project. I chose the prostate cancer focus, discussed feasibility with TA **Jackie Peng**, asked for stronger checks of the first result and discussed the interpretation. AI assisted with the analysis plan, data preparation, code, debugging, figures and writing.

The [English conversation transcript](docs/AI_conversation.pdf) covers the November 24–December 1 discussion of datasets, methods and interpretation. Earlier planning, implementation, code revisions and report editing also involved AI. The [implementation plan](docs/implementation_plan.md) records the workflow and the timing of the external validation decisions. AI also assisted with organizing the submission files.

## References

- Taylor BS et al. (2010). Integrative genomic profiling of human prostate cancer. [Cancer Cell](https://doi.org/10.1016/j.ccr.2010.05.026).
- Cai C et al. (2013). ERG induces androgen receptor-mediated regulation of SOX9 in prostate cancer. [Journal of Clinical Investigation](https://doi.org/10.1172/JCI66666).
- Grasso CS et al. (2012). The mutational landscape of lethal castration-resistant prostate cancer. [Nature](https://doi.org/10.1038/nature11125).
- Liberzon A et al. (2015). The MSigDB hallmark gene set collection. [Cell Systems](https://doi.org/10.1016/j.cels.2015.12.004). Gene set: [HALLMARK_KRAS_SIGNALING_UP](https://www.gsea-msigdb.org/gsea/msigdb/cards/HALLMARK_KRAS_SIGNALING_UP).
- Fang Z, Liu X, Peltz G (2023). GSEApy. [Bioinformatics](https://doi.org/10.1093/bioinformatics/btac757).
- [HGNC gene names](https://www.genenames.org/download/), used for the probe-to-gene tables.
