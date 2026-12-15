"""Freeze Arabidopsis-derived predictions for OSD-375 (Brachypodium distachyon roots and shoots, ISS) BEFORE any
OSD-375 data are downloaded or processed. Writes the prediction table and the analysis plan, then a SHA-256 of
each into results/brachy_freeze_log.txt. Orthologs: Ensembl Plants BioMart (athaliana_eg_gene ->
bdistachyon_eg_homolog), best identity per Arabidopsis gene, orthologs only."""
import hashlib, datetime, pandas as pd
R = "/home/claude/nasa"
A = pd.read_csv(f"{R}/results/arabidopsis_meta.csv", index_col=0); A["z"] = A.lfc / A.se
core26 = set(pd.read_csv(f"{R}/results/core_signature.csv", index_col=0).index)
core48 = set(pd.read_csv(f"{R}/results/core_signature_merged.csv", index_col=0).index)
top = A.sort_values("p").head(200).index
O = pd.read_csv(f"{R}/data/brachy/orth_brachy.tsv", sep="\t").dropna()
O.columns = ["atg", "bd", "type", "pid"]; O = O[O.type.str.startswith("ortholog")]
O = O.sort_values("pid", ascending=False).drop_duplicates("atg")
P = O.set_index("atg").join(A[["lfc", "se", "z", "p", "fdr"]], how="inner")
P["pred_sign"] = (P.lfc > 0).map({True: "+", False: "-"})
P["set_core26"] = P.index.isin(core26); P["set_core48"] = P.index.isin(core48); P["set_top200"] = P.index.isin(top)
P.to_csv(f"{R}/results/brachy_predictions.csv")
plan = """OSD-375 confirmatory transfer test - analysis plan, frozen before any OSD-375 data are opened.
Data: OSD-375 raw reads, processed with the GeneLab bulk RNA-seq pipeline (STAR + RSEM, Ensembl B. distachyon).
Arms: each accession x tissue (root, shoot) flight vs ground; wild-type accessions only.
Primary test (one per tissue, pooled over accessions with accession as a blocking factor): Spearman correlation
between Arabidopsis pooled z (brachy_predictions.csv, column z) and the Brachypodium flight-vs-ground moderated t,
over all mapped orthologs. Null: sample-label relabelling within accession. One-sided, H1: rho > 0. Alpha 0.05,
Holm across the two tissues. Equivalence: report the one-sided 95% upper bound on rho.
Secondary: CAMERA (inter-gene correlation adjusted) on top-200 up vs down sets; sign agreement for core26/core48
with one-to-one orthologs reported separately.
Interpretation fixed in advance: rho upper bound < 0.10 in both tissues = seedling consensus does not transfer
across species even at matched age and hardware; significant positive rho = species is not the barrier, so the
tomato failure points to age, tissue or chamber.
"""
open(f"{R}/results/brachy_analysis_plan.txt", "w").write(plan)
h = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
log = (f"frozen_utc={datetime.datetime.utcnow().isoformat(timespec='seconds')}Z\n"
       f"brachy_predictions.csv sha256={h(R + '/results/brachy_predictions.csv')}\n"
       f"brachy_analysis_plan.txt sha256={h(R + '/results/brachy_analysis_plan.txt')}\n"
       f"mapped Arabidopsis genes={len(P)} core26={int(P.set_core26.sum())} core48={int(P.set_core48.sum())} top200={int(P.set_top200.sum())}\n"
       f"OSD-375 data downloaded before freeze: none (only the OSDR file list was queried)\n")
open(f"{R}/results/brachy_freeze_log.txt", "w").write(log); print(log)
