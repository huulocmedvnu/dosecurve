"""Does the joint model produce the rise of buffered calls with phenotype strength
under a proportional truth? Held-out simulated groups (true gamma = 1) in the
identifiable regime, split at the phenotype-strength tertiles of the real
perturbations in the regime.
usage: python -I tools/rev_tertile.py <testpred.tsv> <regime.tsv>
"""
import sys, numpy as np, pandas as pd
from statsmodels.stats.proportion import proportion_confint
S = pd.read_csv(sys.argv[1], sep="\t"); R = pd.read_csv(sys.argv[2], sep="\t")
R = R[R.p_safe >= 0.5]; S = S[S.p >= 0.5]
# tertiles as in Figure 3b (pandas qcut, intervals closed on the right), applied to both sets
_, e = pd.qcut(R["T"], 3, retbins=True)
q = e[1:3]
cut = lambda t: np.searchsorted(q, t, side="left")
R["tq"], S["tq"] = cut(R["T"].values), cut(S["T"].values)
for k, lab in enumerate(["low", "mid", "high"]):
    r, s = R[R.tq == k], S[S.tq == k]
    rb, sb = int((r.em == "buffered").sum()), int((s.em == "buffered").sum())
    lo, hi = proportion_confint(sb, max(len(s), 1), method="wilson")
    rlo, rhi = proportion_confint(rb, len(r), method="wilson")
    print(f"{lab:4s} T range {'<' if k==0 else ''}{q[min(k,1)] if k<2 else q[1]:.1f}: real n {len(r)} buffered {rb/len(r):.3f} [{rlo:.3f}, {rhi:.3f}] | simulated gamma=1 n {len(s)} false buffered {sb/max(len(s),1):.3f} [{lo:.3f}, {hi:.3f}]")
