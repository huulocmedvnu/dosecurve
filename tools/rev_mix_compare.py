"""Classes from the Mixscale-style procedure against the Mixscale R package (version 0.3.0), K562.

usage: python -I tools/rev_mix_compare.py
Both sets of per-cell scores were passed through the same dose rule (dosecurve doserule):
results/reference/k562_rust_rule.tsv (this implementation) and k562_orig_rule.tsv (R package).
Prints the per-cell score correlation, the class table and the genes classified by both
with different classes, with cell number, half-maximal point E and drop f(0) - f(1).
"""
import pandas as pd
D = "results/reference"
rho = pd.read_csv(f"{D}/score_rho.tsv", sep="\t", index_col=0).iloc[:, 0]
o = pd.read_csv(f"{D}/k562_orig_rule.tsv", sep="\t").set_index("gene")
r = pd.read_csv(f"{D}/k562_rust_rule.tsv", sep="\t").set_index("gene").reindex(o.index)
m = pd.DataFrame({"n": o.n, "E_orig": o.ed50, "E_ours": r.ed50, "drop_orig": o.delta, "drop_ours": r.delta,
                  "orig": o["class"].fillna("none"), "ours": r["class"].fillna("none"), "rho": rho.reindex(o.index)})
both = m[(m.orig != "none") & (m.ours != "none")]
print(f"genes {len(m)}, per-cell Spearman median {rho.median():.2f} (range {rho.min():.2f} to {rho.max():.2f})")
print(pd.crosstab(m.orig, m.ours, rownames=["R package"], colnames=["this implementation"]))
print(f"classified by both {len(both)}, same class {(both.orig == both.ours).sum()}")
print(f"cells per gene: median {m.n.median():.0f}, rank of fewest cells: " + ", ".join(f"{g} {int(m.n.rank(method='min')[g])}" for g in both.index[both.orig != both.ours]))
pd.set_option("display.width", 200)
print(m[m.orig != m.ours].round(3).to_string())
