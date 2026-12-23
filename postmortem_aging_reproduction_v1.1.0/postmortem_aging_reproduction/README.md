# Reproduction code, version 1.1.0

Code and result tables for the article "Living cohorts reveal how circumstances of death bias the identification of genes associated with ageing".

## System requirements

Python 3 on a standard computer. No special hardware is needed. The packages are listed in `requirements.txt`. This release was tested on Windows 11 with Python 3.13.9, numpy 2.3.4, pandas 3.1.1, scipy 1.18.1, matplotlib 3.11.2 and XlsxWriter 3.3.0. The original analysis used Python 3.13.9, pandas 2.3.3, numpy 2.3.5 and scipy 1.16.3.

## Installation

```
pip install -r requirements.txt
```

This takes a few minutes, depending on the network connection.

## Check the numbers in the article

No download is needed. The script recomputes 224 numbers from the result tables and compares them with the printed values. It takes a few seconds. Add `-v` to list every number.

```
cd paper/supplement_code
python check_article_numbers.py
```

Expected output: `224 of 224 numbers match the article`

## Redraw the figures and rebuild the supplementary data

```
cd paper/figure_code
python fig1_overview.py
python fig2_cause.py
python fig3_agreement.py
python fig4_published_studies.py
python fig5_agecheck.py
python fig6_methods.py
cd ../supplement_code
python supplementary_figures.py
python supplementary_data.py
```

Main figures are written to `paper/figures/`. Supplementary Figs 1 to 8 and Supplementary Data 1 to 5 are written to `paper/supplement/`. Supplementary Fig. 9 is a screenshot of AgeCheck. The figures use the Arial font.

## Rerun the models from raw data

1. Download the GTEx v10 gene read counts by tissue and the public annotation files from https://gtexportal.org.
2. Put them in `gtex_v10_counts` and `gtex_v10_meta` inside one folder, and set the environment variable `AGING_DATA` to that folder.
3. Run `python paper/supplement_code/compute.py genes`. It fits models H1, H2 and H3 to every gene in the ten tissues and took less than one minute on the test computer. Set the environment variable `OUT_DIR` to keep the supplied tables unchanged.
4. Run `python analysis/code/v10/v10_placebo.py o1` for the permutation test.

The living datasets are public. Their accession numbers are in `agecheck_tool/agecheck/benchmarks/manifest.tsv`. The scripts in `analysis/code/bx/` read them from `benchmarks` inside `AGING_DATA`.

## Contents

| Folder | Contents |
|---|---|
| `paper/supplement_code/` | Code for the article numbers, the supplementary figures and the supplementary data |
| `paper/supplement_code/data/` | Tables read by that code. `genes_00` to `genes_09` hold the gene-level results of the ten tissues |
| `paper/figure_code/`, `paper/figures/` | Code for the main figures, and the figures |
| `analysis/code/` | Analysis code, one folder per round (`v2` to `v11`, `bx` for the living datasets) |
| `analysis/rules/` | Rules written for each round, in Chinese |
| `analysis/freeze_records/` | SHA-256 records made when each round was fixed |
| `analysis/results*/`, `analysis/processed/` | Result tables of each round and per-sample scores of the muscle cohorts |
| `literature_recheck/` | Classification and counts for the 224 published studies |
| `agecheck_tool/` | The parts of AgeCheck that the analysis imports, with its GTEx v10 results |

Models H1, H2 and H3 are defined in the article. In the code, H4 is H1 fitted to ventilated donors, H5 is H1 fitted to donors who died rapidly, and H6 is H1 with 15 principal components.

## What cannot be rerun from this package alone

- `analysis/code/a02_build.py` needs three helper scripts from a separate muscle project. They are not included. Its output is in `analysis/processed/`, so all later steps can be run.
- `compute.py lists`, part o4 of `v10_placebo.py` and `literature_recheck/scripts/` need the full gene lists collected from the published studies. These lists belong to their authors and are not included. The counts for each list are in Supplementary Data 3 and in `paper/supplement_code/data/lists_standard.tsv`.

## Checksums

Local paths, some file names and some comments were changed for this release. The calculations were not changed. The checksums in `analysis/freeze_records/` belong to the original files and do not match the released copies. `MANIFEST_sha256.txt` lists the checksums of the released files.

## License

The code and our result tables are released under the MIT License, see `LICENSE`. Data from GTEx, GEO, ArrayExpress and the published studies keep the terms of their sources.
