"""False nonlinear labels of the joint model on held-out simulated groups with a proportional
response (true gamma = 1), by threshold of the identifiable regime and by response heterogeneity.

usage: python -I tools/rev_grid_false.py <testpred.tsv> [regime.tsv]
The held-out groups span all effect strengths, knockdown distributions and levels of tau of the
map grid (Figure 2c). The settings of Supplementary Tables S1 and S2 use tau of 0 or 0.3 only.
With regime.tsv, also the real perturbations with a phenotype in the regime at each threshold
and their buffered fraction (joint model).
"""
import sys
import pandas as pd
d = pd.read_csv(sys.argv[1], sep="\t")
for thr in [0.5, 0.8]:
    x = d[d.p >= thr]
    by = x.groupby("tau").false.agg(["size", "mean"])
    print(f"probability >= {thr}: n {len(x)}, false {x.false.mean():.3f}; without tau 0.6: {x[x.tau < 0.5].false.mean():.3f}")
    print("  by tau: " + ", ".join(f"{t:g} n {int(r['size'])} false {r['mean']:.3f}" for t, r in by.iterrows()))
if len(sys.argv) > 2:
    r = pd.read_csv(sys.argv[2], sep="\t", index_col=0)
    for thr in [0.5, 0.8]:
        x = r[r.p_safe >= thr]
        print(f"real, probability >= {thr}: n {len(x)} of {len(r)}, buffered {(x.em == 'buffered').mean():.3f}")
