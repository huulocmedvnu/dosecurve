"""Curvature classes after Benjamini-Hochberg correction, with B = 2000 bootstrap replicates.

usage: python -I tools/rev_fdr.py
For each line: BH across perturbations with a phenotype (the groups of the identifiability map),
buffered and sensitive fractions in the identifiable regime before and after correction, and,
when the second independent bootstrap exists, the agreement of the BH discoveries, and the
number of unadjusted classes that differ from the main analysis with up to 200 replicates.
Writes results/tables/fdr_summary.tsv.
"""
import os
import pandas as pd
from statsmodels.stats.multitest import multipletests

LINES = [(n, n.lower(), f"results/maps/{n.lower()}_regime.tsv") for n in ("K562", "Jurkat", "RPE1", "HepG2")]


def calls(f, genes):
    d = pd.read_csv(f, sep="\t").set_index("gene").loc[genes]
    q = pd.Series(multipletests(d.p_linear.fillna(1), method="fdr_bh")[1], index=d.index)
    c = d["class"].where(d["class"].isin(["buffered", "sensitive"]), "none")
    return c.where(q < 0.05, "none"), c, d.p_linear


rows = []
for lab, key, reg in LINES:
    r = pd.read_csv(reg, sep="\t", index_col=0)
    safe = r.index[r.p_safe >= 0.5]
    f0 = f"results/real/{key}_joint_b2000_seed0.tsv"
    if not os.path.exists(f0):
        continue
    bh, raw, p = calls(f0, r.index)
    row = dict(line=lab, phenotype=len(r), regime=len(safe), min_p=p.min(),
               raw_buffered=(raw[safe] == "buffered").mean(), raw_sensitive=(raw[safe] == "sensitive").mean(),
               bh_buffered=(bh[safe] == "buffered").mean(), bh_sensitive=(bh[safe] == "sensitive").mean())
    f1 = f"results/real/{key}_joint_b2000_seed1.tsv"
    if os.path.exists(f1):
        bh1, raw1, _ = calls(f1, r.index)
        row["bh_buffered_s1"] = (bh1[safe] == "buffered").mean()
        row["bh_sensitive_s1"] = (bh1[safe] == "sensitive").mean()
        row["bh_changed_regime"] = int((bh[safe] != bh1[safe]).sum())
        row["raw_changed_regime"] = int((raw[safe] != raw1[safe]).sum())
    fm = f"results/real/{key}_joint.tsv"  # main analysis, up to 200 replicates
    if os.path.exists(fm):
        _, rawm, _ = calls(fm, r.index)
        row["raw_changed_vs_b200"] = int((raw[safe] != rawm[safe]).sum())
    rows.append(row)
S = pd.DataFrame(rows)
S.to_csv("results/tables/fdr_summary.tsv", sep="\t", index=False, float_format="%.4f")
print(S.round(3).to_string(index=False))
