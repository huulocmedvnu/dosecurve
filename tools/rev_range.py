"""Labels of real perturbations whose features lie outside the simulated range.

usage: python -I tools/rev_range.py > results/tables/range.txt
A perturbation is outside the range when any classifier feature lies outside the 1st to 99th
percentile of the simulated groups used to train the map of its line. Within the identifiable
regime, compares in-range and out-of-range perturbations: buffered share, agreement of classes
between the two independent B = 2000 bootstrap runs, agreement between random halves of the
cells (K562, RPE1) and reproduction of buffered labels in the genome-wide K562 screen.
Writes results/tables/range_summary.tsv.
"""
import numpy as np, pandas as pd
from sklearn.metrics import cohen_kappa_score
FEAT = ["dose_mid", "ltau", "mean_k", "ltmean", "ln", "lT", "lde"]

def feats(d):
    d = d.copy()
    d["ltau"] = np.log(d.tau2.clip(lower=0) + 1e-3); d["ltmean"] = np.log(d.target_ctrl_mean + 1e-2)
    d["ln"] = np.log(d.n_cells); d["lT"] = np.log(d["T"].clip(lower=0.1)); d["lde"] = np.log1p(d.n_de_lfsr)
    return d

def cls(f):
    return pd.read_csv(f, sep="\t").set_index("gene")["class"].fillna("NA")

gw = pd.read_csv("results/maps/k562gw_regime.tsv", sep="\t", index_col=0)
rows = []
for line in ["k562", "jurkat", "rpe1", "hepg2"]:
    S = pd.read_csv(f"results/maps/{line}_clf.pkl.train.tsv", sep="\t")
    lo, hi = S[FEAT].quantile(0.01), S[FEAT].quantile(0.99)
    j = feats(pd.read_csv(f"results/real/{line}_joint.tsv", sep="\t")).set_index("gene")
    r = pd.read_csv(f"results/maps/{line}_regime.tsv", sep="\t", index_col=0)
    r = r[r.p_safe >= 0.5]
    x = j.loc[r.index, FEAT]
    r["out"] = ((x < lo) | (x > hi)).any(axis=1)
    s0, s1 = cls(f"results/real/{line}_joint_b2000_seed0.tsv"), cls(f"results/real/{line}_joint_b2000_seed1.tsv")
    halves = None
    if line in ("k562", "rpe1"):
        halves = (cls(f"results/real/{line}_half0_joint.tsv"), cls(f"results/real/{line}_half1_joint.tsv"))
    for grp, g in [("in range", r[~r.out]), ("out of range", r[r.out])]:
        e = dict(line=line, group=grp, n=len(g), buffered=(g.em == "buffered").mean(),
                 seed_agree=(s0.reindex(g.index) == s1.reindex(g.index)).mean())
        if halves:
            a, b = halves[0].reindex(g.index).fillna("NA"), halves[1].reindex(g.index).fillna("NA")
            e["half_agree"] = (a == b).mean(); e["half_kappa"] = cohen_kappa_score(a, b)
        if line == "k562":
            buf = g.index[g.em == "buffered"].intersection(gw.index[gw.p_safe >= 0.5])
            e["gw_buffered_n"] = len(buf); e["gw_buffered_rep"] = (gw.loc[buf, "em"] == "buffered").mean() if len(buf) else np.nan
        rows.append(e)
d = pd.DataFrame(rows)
d.to_csv("results/tables/range_summary.tsv", sep="\t", index=False, float_format="%.4f")
pd.set_option("display.width", 200)
print(d.round(3).to_string(index=False))
