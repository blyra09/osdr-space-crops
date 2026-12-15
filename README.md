# OSDR space crops: does the seedling spaceflight response transfer to crops?

Pilot analyses for an entry in NASA's Data to Discovery Challenge (Space Crops track), using public data from the NASA Open Science Data Repository (OSDR). Lead: Brian Lyra. The analysis code was written with an AI assistant (Claude, Anthropic) under his direction.

Data are courtesy of the NASA Open Science Data Repository (https://osdr.nasa.gov/bio/repo).

## Pre-registered blind test (OSD-375, *Brachypodium distachyon*)

Arabidopsis-derived predictions and the analysis plan for OSD-375 were frozen on 14 Dec 2026 (US Eastern; 2026-12-15T02:08:10Z), before any OSD-375 data were downloaded. Only the OSDR file list had been queried, to confirm the study has raw reads but no processed count table.

| File | SHA-256 |
| --- | --- |
| `freeze/brachy_predictions.csv` | `2322a2c83c28f3850de299a8d6e74d27db798dca02010944a6a49f43cd92fc3e` |
| `freeze/brachy_analysis_plan.txt` | `5e146c043591deb27fa547aa3a2481c8c34bb45049e940591f0bf14a21688ba1` |

The commit that adds these files is the public timestamp. Results of the blind test will be added in later commits, so the freeze can always be compared with what came after.

`freeze/tomato_predictions.csv` and `freeze/freeze_log.txt` hold the earlier tomato (OSD-767) freeze. That test has already been scored, so it is treated as exploratory.

## Contents

- `scripts/` — Python analysis code: contrast extraction, random-effects meta-analysis, PyDESeq2 tests, ortholog mapping, permutation and gene-set tests, figures.
- `freeze/` — frozen predictions, analysis plans and freeze logs.
- `results/` — summary outputs behind the pilot numbers: the Arabidopsis core, tomato transfer bounds, the depth-matched light check, and liver permutation and contamination checks.

Raw OSDR files are not redistributed. The scripts download them from OSDR, and the paths in the scripts point to the original working directory.

## Licence

Code: MIT (see `LICENSE`). OSDR data remain under OSDR's terms.
