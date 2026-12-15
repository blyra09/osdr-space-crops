# OSDR space crops: does the seedling spaceflight response transfer to crops?

Pilot analyses for an entry in NASA's Data to Discovery Challenge (Space Crops track), using public data from the NASA Open Science Data Repository (OSDR, https://osdr.nasa.gov/bio/repo). Lead: Brian Lyra. The analysis code was written with an AI assistant (Claude, Anthropic) under his direction.

## Pre-registered blind test: OSD-375 (Brachypodium distachyon)

Arabidopsis-derived predictions and the analysis plan for OSD-375 were frozen on 14 Dec 2026 (US Eastern; 2026-12-15T02:08:10Z), before any OSD-375 data were downloaded. Only the OSDR file list had been queried, to confirm the study has raw reads but no processed count table. This commit is the public timestamp of the freeze. The frozen files themselves will be added to this repository unchanged, and anyone can check them against these SHA-256 values.

| File | SHA-256 |
| --- | --- |
| freeze/brachy_predictions.csv | 2322a2c83c28f3850de299a8d6e74d27db798dca02010944a6a49f43cd92fc3e |
| freeze/brachy_analysis_plan.txt | 5e146c043591deb27fa547aa3a2481c8c34bb45049e940591f0bf14a21688ba1 |

Summary of the frozen plan. Primary test, one per tissue (root, shoot): Spearman correlation between the Arabidopsis pooled spaceflight z-score and the Brachypodium flight-vs-ground moderated t over all mapped orthologs (14,467 Arabidopsis genes), with a sample-relabelling null within accession, one-sided (H1: rho > 0), alpha 0.05, Holm across the two tissues, and a one-sided 95% upper bound reported. Secondary: CAMERA on the top-200 up and down sets, and sign agreement for the core gene sets.

The tomato (OSD-767) test has already been scored, so it is treated as exploratory.

Data are courtesy of the NASA Open Science Data Repository. Code licence: MIT.
