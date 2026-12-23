# AgeCheck 0.1.0

AgeCheck checks whether an aging analysis of donated human tissue is distorted by the circumstances of death.

It fits every gene with and without adjustment, compares both results with 17 datasets from living people, and tells you which result to report.

## Start

| System | How to start |
|---|---|
| Windows, no installation | Open `windows_app/AgeCheck.exe` |
| Any system, from source | `pip install -r requirements.txt`, then `python agecheck_app.py` |
| Command line | `python agecheck_cli.py --help` |

## Guides

- English user guide: `docs/manual/AgeCheck_User_Guide.html` or `.pdf`
- Chinese user guide: `docs/manual/AgeCheck_User_Guide_zh.html` or `.pdf`
- Chinese quick start: `docs/quickstart/AgeCheck_Quick_Start_zh.html`
- Technical notes in Chinese: `README_zh.md`

## Input

- A GTEx v10 tissue. Results for all 54 tissues are already included. Raw files can be fetched with `python agecheck_cli.py fetch-gtex --out FOLDER --tissue "Whole Blood"`.
- Your own data from donated tissue, as a count table and a sample table.
- A list of aging genes with the direction of each gene.

## Tests

```
python tests/test_agecheck.py
python tests/test_extend.py
python tests/test_fetch.py
```

One test needs the GTEx v10 files. Set the environment variable `AGING_DATA` to a folder that contains `gtex_v10_counts` and `gtex_v10_meta`. Without them the test is skipped.

## Privacy

Your data stay on your computer. AgeCheck goes online only to download public GTEx files when you ask it to.

## Sources and license

AgeCheck is released under the MIT License, see `LICENSE`.

The summary statistics of the 17 living datasets come from public sources and keep the terms of those sources, see `ATTRIBUTION.md`. The Windows program also contains Python and other open-source packages, see `windows_app/THIRD_PARTY_LICENSES.txt`.
