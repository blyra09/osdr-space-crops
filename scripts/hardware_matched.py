"""Exploratory, post hoc check (run after OSD-375 was unblinded): hardware-matched predictions.

Idea: the pooled Arabidopsis consensus mixes hardware classes, while the
Brachypodium flight (OSD-375) grew in Veggie. Here the frozen ortholog map is kept, but the pooled z
is replaced by the z from one hardware class at a time (BRIC, CARA, EMCS, Veggie), taken from the
merged Arabidopsis meta-analysis (results/arabidopsis_meta_merged.csv, columns lfc_<class>, p_<class>).
Each prediction set is then scored with the unchanged blind-test script (scripts/brachy_test.py),
pointed at it with the PRED environment variable.

This is NOT part of the frozen analysis plan: 4 classes x 2 tissues = 8 post hoc tests, so any single
nominal p-value is a lead for a future pre-registered test (Aim 2b), not a result.

Outputs: pred_hw_<class>.csv (prediction sets) and results/brachy_hardware_matched_exploratory.csv.
"""
import os
import subprocess

import numpy as np
import pandas as pd
from scipy.stats import norm

ROOT = "/home/claude/nasa"          # analysis workspace used for the pilot
BRACHY = "/home/claude/brachy"      # kallisto quantifications and the blind-test script live here
CLASSES = ["Veggie", "BRIC", "EMCS", "CARA"]


def build_predictions():
    frozen = pd.read_csv(f"{ROOT}/results/brachy_predictions.csv")          # frozen ortholog map
    meta = pd.read_csv(f"{ROOT}/results/arabidopsis_meta_merged.csv", index_col=0)
    for c in CLASSES:
        z = np.sign(meta[f"lfc_{c}"]) * norm.isf(meta[f"p_{c}"].clip(1e-300) / 2)
        pred = frozen.copy()
        pred["z"] = pred.atg.map(z)
        pred.dropna(subset=["z"]).to_csv(f"{BRACHY}/pred_hw_{c}.csv", index=False)


def score():
    rows = []
    for c in CLASSES:
        env = dict(os.environ, PRED=f"{BRACHY}/pred_hw_{c}.csv", OUT=f"hw_{c}")
        subprocess.run(["python3", "brachy_test.py"], cwd=BRACHY, env=env, check=True)
        r = pd.read_csv(f"{BRACHY}/hw_{c}.csv")
        r.insert(0, "prediction_hardware", c)
        rows.append(r[["prediction_hardware", "tissue", "genes_mapped", "rho", "p_one_sided",
                       "p_lower_tail_exploratory", "rho_upper95"]])
    pd.concat(rows).to_csv(f"{ROOT}/results/brachy_hardware_matched_exploratory.csv", index=False)


if __name__ == "__main__":
    build_predictions()
    score()
