# OSDR space crops: does the seedling spaceflight response transfer to crops?

Pilot analyses for an entry in NASA's Data to Discovery Challenge (Space Crops track), using public data from the NASA Open Science Data Repository (OSDR). Lead: Brian Lyra. The analysis code was written with an AI assistant (Claude, Anthropic) under his direction.

Data are courtesy of the NASA Open Science Data Repository (https://osdr.nasa.gov/bio/repo).

## Pre-registered blind test (OSD-375, *Brachypodium distachyon*)

Arabidopsis-derived predictions and the analysis plan for OSD-375 were frozen on 14 Dec 2026 (US Eastern; 2026-12-15T02:08:10Z), before any OSD-375 data were downloaded. Only the OSDR file list had been queried, to confirm the study has raw reads but no processed count table.

| File | SHA-256 |
| --- | --- |
| `freeze/brachy_predictions.csv` | `2322a2c83c28f3850de299a8d6e74d27db798dca02010944a6a49f43cd92fc3e` |
| `freeze/brachy_analysis_plan.txt` | `5e146c043591deb27fa547aa3a2481c8c34bb45049e940591f0bf14a21688ba1` |

The commit that adds these files is the public timestamp. Everything below was added afterwards, so the freeze can always be compared with what came after.

### Result: the Arabidopsis response does not transfer

The decision rule fixed in the plan was: a one-sided 95% upper bound on rho below 0.10 in both tissues means the seedling consensus does not transfer across species. That rule is met.

| Tissue | Samples | Mapped orthologs | rho | One-sided p (H1: rho > 0) | Holm p | 95% upper bound |
| --- | --- | --- | --- | --- | --- | --- |
| Roots | 24 | 7,698 | -0.024 | 0.60 | 1.0 | 0.092 |
| Shoots | 24 | 7,021 | -0.211 | 0.99 | 1.0 | -0.053 |

- Secondary test (CAMERA, top-200 up vs down sets): one-sided p = 0.59 (roots), 0.47 (shoots).
- Sensitivity: sample GC8-1R pseudoaligned only 20% of reads (median 63%). Without it, the roots upper bound is 0.104, just above the 0.10 line; shoots are unchanged.
- Noise ceiling (declared secondary analysis): the flight-vs-ground response correlates weakly even between accessions of the same species in the same tissue (rho -0.004 to 0.40), which limits how high any cross-species correlation could go.
- Exploratory only, not part of the frozen plan: in shoots the correlation is below zero more strongly than chance (lower-tail p = 0.006). This is reported for completeness and is not a confirmed finding.

Deviations from the plan (written before any OSD-375 expression data were quantified) are in `results/brachy_deviations.txt`. The main one: reads were quantified with kallisto on the first 2 million R1 reads per sample instead of the full GeneLab STAR + RSEM pipeline, because the raw data (~463 GB) did not fit the available workspace. Per-sample mapping rates are in `results/brachy_mapping_qc.csv`. The test itself is `scripts/brachy_test.py` (quantification: `scripts/quant_one.sh`).

`freeze/tomato_predictions.csv` and `freeze/freeze_log.txt` hold the earlier tomato (OSD-767) freeze. That test has already been scored, so it is treated as exploratory.

## Contents

- `scripts/` — Python analysis code: contrast extraction, random-effects meta-analysis, PyDESeq2 tests, ortholog mapping, permutation and gene-set tests, figures.
- `freeze/` — frozen predictions, analysis plans and freeze logs.
- `results/` — summary outputs behind the pilot numbers: the OSD-375 blind-test results, mapping QC and deviations, the Arabidopsis core, tomato transfer bounds, the depth-matched light check, and liver permutation and contamination checks.

Raw OSDR files are not redistributed. The scripts download them from OSDR, and the paths in the scripts point to the original working directory.

## Licence

Code: MIT (see `LICENSE`). OSDR data remain under OSDR's terms.
