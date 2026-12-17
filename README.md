# OSDR space crops: does the seedling spaceflight response transfer to crops?

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25361303.svg)](https://doi.org/10.5281/zenodo.25361303)

Archived on Zenodo: v0.1.0 is doi:10.5281/zenodo.25361303; all versions: doi:10.5281/zenodo.25361302.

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

### Robustness check: a second, non-overlapping set of reads (added 17 Dec 2026)

The frozen analysis used the first 2 million R1 reads per sample. To check that this shortcut does not drive the result, reads 2,000,001–4,000,000 were quantified for all 48 samples with the same index and settings (`scripts/quant_chunk2.sh`) and scored with the unchanged test script (`QDIR=q2`); both sets were also pooled (4 million reads per sample, `QDIR=q4`).

| Tissue | rho: frozen / second set / pooled | 95% upper bound: frozen / second set / pooled |
| --- | --- | --- |
| Roots | -0.024 / -0.018 / -0.019 | 0.092 / 0.102 / 0.121 |
| Shoots | -0.211 / -0.195 / -0.206 | -0.053 / -0.041 / -0.039 |

Shoots robustly do not transfer. In roots the estimate stays near zero, but with more reads the upper bound moves above 0.10, so a modest positive correlation cannot be excluded: roots are better described as inconclusive. The frozen decision rule, applied to the frozen analysis, is unchanged. Results: `results/brachy_results_chunk2_reads2to4M.csv`, `results/brachy_results_pooled4M.csv` and the matching noise-ceiling files.

### Exploratory follow-up: hardware-matched predictions (post hoc)

After unblinding, the pooled Arabidopsis prediction was rebuilt from one hardware class at a time (same frozen ortholog map; z from `results/arabidopsis_meta_merged.csv`) and scored with the unchanged test script (`scripts/hardware_matched.py`; results in `results/brachy_hardware_matched_exploratory.csv`). The motivation: the Brachypodium flight grew in fan-ventilated Veggie units, while most Arabidopsis data come from sealed canisters and Petri plates.

| Prediction built from | Roots rho (one-sided p) | Shoots rho |
| --- | --- | --- |
| Veggie | +0.16 (0.025) | -0.14 |
| BRIC | -0.05 (0.69) | -0.27 |
| EMCS | -0.14 (0.99) | +0.12 |
| CARA | +0.01 (0.41) | +0.13 |

Only the Veggie-matched prediction agrees with Brachypodium roots. This was not in the frozen plan, involves eight post hoc tests, and shoots do not follow, so it is a lead for a future pre-registered, hardware-matched test, not a finding.

`freeze/tomato_predictions.csv` and `freeze/freeze_log.txt` hold the earlier tomato (OSD-767) freeze. That test has already been scored, so it is treated as exploratory.

## Contents

- `CITATION.cff`, `.zenodo.json` — citation and archive metadata; `requirements.txt` — package versions used.
- `scripts/` — Python analysis code: contrast extraction, random-effects meta-analysis, PyDESeq2 tests, ortholog mapping, permutation and gene-set tests, figures.
- `freeze/` — frozen predictions, analysis plans and freeze logs.
- `results/` — summary outputs behind the pilot numbers: the OSD-375 blind-test results, mapping QC and deviations, the Arabidopsis core, tomato transfer bounds, the depth-matched light check, and liver permutation and contamination checks.

Raw OSDR files are not redistributed. The scripts download them from OSDR, and the paths in the scripts point to the original working directory.

## Licence

Code: MIT (see `LICENSE`). OSDR data remain under OSDR's terms.
