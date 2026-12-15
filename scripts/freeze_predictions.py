"""Freeze tomato predictions from the Arabidopsis meta-analysis BEFORE looking at tomato data.
Prediction for each tomato ortholog = sign and size of the pooled Arabidopsis effect.
Sets: core (26), fdr05 (FDR<0.05), top200 (200 smallest pooled p). Ortholog = best %id hit,
one2one or one2many. Writes results/tomato_predictions.csv and prints its sha256."""
import hashlib, pandas as pd
R = "/home/claude/nasa"
m = pd.read_csv(f"{R}/results/arabidopsis_meta.csv", index_col=0)
o = pd.read_csv(f"{R}/data/orth_slgca000188115v5cm.tsv", sep="\t").dropna()
o.columns = ["at", "sl", "type", "pid"]
o = o[o.type.str.startswith("ortholog")]
o["sl"] = o.sl.str.replace("gene-", "").str.replace(r"\.\d+$", "", regex=True)
o = o.sort_values("pid", ascending=False).drop_duplicates("at")
m = m.join(o.set_index("at"), how="inner")
m["set_core"] = m.core
m["set_fdr05"] = m.fdr < 0.05
m["set_top200"] = m.p.rank() <= 200
pred = m[["sl", "type", "pid", "lfc", "p", "fdr", "set_core", "set_fdr05", "set_top200"]]
pred.to_csv(f"{R}/results/tomato_predictions.csv")
print("Arabidopsis genes with tomato ortholog:", len(pred), "| core:", int(pred.set_core.sum()),
      "| fdr05:", int(pred.set_fdr05.sum()), "| top200:", int(pred.set_top200.sum()))
print("sha256", hashlib.sha256(open(f"{R}/results/tomato_predictions.csv", "rb").read()).hexdigest())
