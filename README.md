# jumpai-kbds-contamination

Analysis code and derived data for the paper

> **A Published Benchmark, Re-deposited Without Its Identity: Silent Test-Set Disclosure in a National Biomedical Repository**
> Seo-Kyung Lee, Juhyeok Han (Department of Medical IT Engineering, Konyang University)

## What this is

The chemical bioactivity collection (KCODE) of the Korea BioData Station (K-BDS) contains 7,962
liver-microsomal stability records that we identify as the dataset of the **JUMP AI 2023**
drug-discovery challenge, published as Cho et al., *J. Cheminform.* 17:139 (2025),
[doi:10.1186/s13321-025-01047-8](https://doi.org/10.1186/s13321-025-01047-8).

The deposit preserves the challenge's train/test partition verbatim in its compound codes
(`TRAIN_0000`–`TRAIN_3497`, `TEST_000`–`TEST_482`), so the labels of the blinded test set are
redistributed alongside the training data, under a record that cites the source only by an
unlinked title.

## Headline result

A model evaluated on the challenge's published 483-compound test set, under three training
regimes (mean of five seeds, human / mouse):

| Training data | RMSE | R² | AUROC |
|---|---|---|---|
| TRAIN only (honest) | 29.0 / 29.7 | 0.32 / 0.31 | 0.80 / 0.79 |
| Whole deposit, own 9:1 split | 9.8 / 9.8 | 0.92 / 0.92 | 0.99 / 0.99 |
| TRAIN + TEST (upper bound) | 5.0 / 5.0 | 0.98 / 0.98 | 1.00 / 1.00 |

On the challenge's own metric (mean of the two RMSEs) these score 29.4, 9.8 and 5.0. The winning
submission of 1,254 teams scored 26.360 and the twentieth 27.767, so a model trained on the
deposit would have beaten the field by a factor of 2.7.

## Contents

```
data/
  jumpai_compounds.csv        3,981 compounds: code, split, SMILES, InChIKey
  jumpai_derived_table.csv    3,981 rows: code, split, InChIKey, human, mouse (% parent remaining)
  jumpai_evidence.json        record-level evidence for the identification
  contamination.json          raw metrics behind the table above
  supp_match.json             result of the supplementary-file comparison
scripts/
  parse.py                    K-BDS browse HTML -> CSV
  contam.py                   the contamination measurement
  mkfig_journal.py            Figure 1
  verify_supp.py              structure-level match against the article's supplementary file
figures/
  fig1_journal.pdf/.png       Figure 1 (English), vector + 600 dpi
  fig1_journal_ko.pdf         Figure 1 (Korean)
```

## Reproducing

```bash
pip install -r requirements.txt
python scripts/contam.py          # writes contam/contamination.json
python scripts/mkfig_journal.py en
```

`contam.py` reads `data/jumpai_compounds.csv` and `data/jumpai_derived_table.csv`; adjust the
paths at the top if you move them.

## Provenance and licensing

The article that first describes this dataset is licensed **CC BY-NC-ND 4.0**, and its supplementary
data file falls under that licence. Our copy of the measurements derives from the public **K-BDS**
records, not from that file. We redistribute **derived products only** — compound codes, InChIKeys,
the measured values needed to reproduce the analysis, and the statistics reported in the paper —
and not the K-BDS export itself.

K-BDS records were retrieved from the public browse endpoint on 22 December 2026 and
re-verified on 23 December 2026, in both cases without any account, session cookie or
data-access application.

Code in `scripts/` is MIT licensed (see `LICENSE`). Please credit the Korea Chemical Bank as the
originator of the measurements and Cho et al. as the source publication.

## Identification: confirmed

Compared against the article's supplementary data file (Additional file 2, 3,981 rows):

| Check | Result |
|---|---|
| Compound identifiers | 3,981 / 3,981 match, none unmatched either side |
| InChIKey (full key) | 3,981 / 3,981 (100%) |
| Measured values | max absolute difference 1.0e-14 over 7,884 comparisons |
| Train/test assignment | identical for every compound |

Run `python scripts/verify_supp.py` to reproduce (needs the supplementary xlsx).

### A defect only visible by comparing the two files

The published file marks 841 of the 7,962 measurements (10.6%), covering 650 compounds, as
censored — `>99.99`, `>99.9`, `>99`, `<1`. The K-BDS deposit stores each as the bare bound
(99.99, 99.9, 99, 1) with nothing recording that it is a limit rather than a measurement.
