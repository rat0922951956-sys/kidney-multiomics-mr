# Kidney multi-omics and Mendelian randomization

Analysis scripts, plotting code and aggregate results for the study of circulating proteins, NMR metabolites and kidney phenotypes. Candidate features came from the renal outcome in [Du et al.](https://doi.org/10.1038/s41467-026-73017-z). This release contains no individual-level records, raw study downloads or credentials.

## Reproduce the summary checks and figures

Use Python 3.10 or newer in a clean virtual environment. Start in the repository root. The checks write four CSVs under `results/sensitivity` and can be run in a disposable clone to preserve the archived files.

```sh
python -m pip install -r requirements.txt
cd figures
python multiplicity.py
python pathways.py f1 f4 --draft
python genetics.py --draft
python tissue.py f5 f6 --draft
python translation.py s2 s3 --draft
python modulescreen.py --draft
```

This produces ten figures from aggregate results in `figures/fig`. Draft mode writes PDF and SVG files with PNG previews in `figures/qa`. Omit `--draft` to export high-resolution raster files and individual panels. The original layout used Arial. Font substitution may alter spacing. A separate local layout checker, if installed, is optional. The plotting code has been adapted to use the published directory layout.

**Figure 7.** The individual biopsy points require the [GSE142025](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE142025) files. Download `GSE142025_RAW.tar` and `GSE142025_series_matrix.txt.gz` from GEO into `data/raw/GEO_Validation/` under the repository root. From the `figures` directory run the following commands.

```sh
python extract_biopsy.py
python tissue.py f7 --draft
```

The extractor checks group means and Kruskal–Wallis P values against the archived table before writing a local, git-ignored sample file. Leave UKSRC unset for the default layout or set it to the original project root.

## Contents

| Path | Contents |
| --- | --- |
| [scripts](scripts/) | Original R and Python analysis modules, including instrument preparation, MR, sensitivity analysis, target annotations and kidney expression analyses |
| [results/tables](results/tables/) | 15 aggregate analysis tables, including intermediate screens |
| [results/sensitivity](results/sensitivity/) | Additional Benjamini–Hochberg checks and complete association grid |
| [data/processed](data/processed/) | Selected candidate features, metabolite mapping and trait–variant identifiers without underlying cohort measurements |
| [figures](figures/) | Code for F1–F7 and S1–S4, figure checks and local GEO extraction |

### Interpreting the results

- The master table contains 254 estimates for 17 protein assays and 16 outcomes. The coverage table marks 18 pairs as unavailable. Missing estimates do not indicate null effects.
- Forward protein analyses use within-domain adjustment. The separate sensitivity tables adjust 20 reverse MR tests, 31 mediation models and 51 KPMP comparisons. The numbers below q = 0.05 are 0, 2 and 0 respectively. The mediation models overlap and their proportions should not be summed.
- In the drug annotation exports, `mr_or` and direction labels are screening inputs or flags. They must not be interpreted as validated clinical estimates. Use the endpoint-specific MR tables for effect sizes. Continuous outcomes use beta coefficients. The transplant endpoint describes status. Drug annotations do not establish efficacy or safety.
- The repository includes exploratory and alternative analysis modules. No dry-run tables are published. The presence of a colocalization routine does not imply a completed colocalization result.

## Upstream inputs

Run upstream scripts from the repository root in a separate working copy. They are individual modules with different input requirements. Read their usage notes and paths first. Use `Rscript scripts/00_check_env.R` to check R dependencies. Some upstream steps require separately obtained variant summary files, original supplementary workbooks, genome build harmonization and provider credentials. Set OPENGWAS_JWT locally for authenticated OpenGWAS requests. Never commit tokens. Full upstream reconstruction requires additional inputs beyond this release.

Sources include [UKB-PPP](https://www.synapse.org/#!Synapse:syn51364943), [deCODE](https://www.decode.com/summarydata/), [OpenGWAS](https://gwas.mrcieu.ac.uk/), [CKDGen](https://ckdgen.imbi.uni-freiburg.de/), [FinnGen R12](https://www.finngen.fi/en/access_results), [GWAS Catalog](https://www.ebi.ac.uk/gwas/) accessions GCST90027158 and GCST009541, [Oxford BIG40](https://open.win.ox.ac.uk/ukbiobank/big40/), [KPMP](https://atlas.kpmp.org/repository), [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE142025) and [Open Targets](https://platform.opentargets.org/). Obtain source data directly from providers and follow their access and attribution conditions.
