"""Bootstrap replicates and multiple testing of curvature classes (K562 essential).

usage: python -I tools/rev_boot.py
Seed-to-seed class changes at B = 20 and B = 200, Benjamini-Hochberg
adjustment of the linear-null bootstrap p values across perturbations with a
phenotype, and classes within the identifiable regime.
"""
import pandas as pd, numpy as np, sys

def load(f):
    d = pd.read_csv(f, sep="\t").set_index("gene")
    return d[(d.status == "ok") & (d.pheno == 1)]

def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    q = np.empty(n); q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)

R = "results/real"
pairs = {"B20": (f"{R}/k562_joint_b20_seed0.tsv", f"{R}/k562_joint_b20_seed1.tsv"), "B200": (f"{R}/k562_joint.tsv", f"{R}/k562_joint_seed1.tsv")}
reg = pd.read_csv(sys.argv[1] if len(sys.argv) > 1 else "results/maps/k562_regime.tsv", sep="\t").set_index("gene")
safe = reg.index[reg.p_safe >= 0.5]
for k, (a, b) in pairs.items():
    try:
        A, Bd = load(a), load(b)
    except FileNotFoundError:
        continue
    ix = A.index.intersection(Bd.index)
    ch = (A.loc[ix, "class"] != Bd.loc[ix, "class"])
    print(f"{k}: phenotype groups {len(ix)}, class changed between seeds {ch.sum()} ({ch.mean():.3f}); in regime {ch[ix.intersection(safe)].sum()} of {len(ix.intersection(safe))}")
    for nm, D in (("seed0", A), ("seed1", Bd)):
        q = bh(D.p_linear.fillna(1).values)
        cls = np.where(q < 0.05, np.where(D.gamma > 1, "buffered", "sensitive"), "indeterminate")
        D = D.assign(q=q, class_fdr=cls)
        s = D.loc[D.index.intersection(safe)]
        print(f"  {nm}: all B {(D['class']=='buffered').sum()} S {(D['class']=='sensitive').sum()} | FDR B {(cls=='buffered').sum()} S {(cls=='sensitive').sum()} | regime n {len(s)}: B {(s['class']=='buffered').mean():.3f} S {(s['class']=='sensitive').mean():.3f}, FDR B {(s.class_fdr=='buffered').mean():.3f} S {(s.class_fdr=='sensitive').mean():.3f}")
        if nm == "seed0":
            D.to_csv(f"results/tables/k562_{k}_fdr.tsv", sep="\t")
