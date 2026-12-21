"""Confusion matrices of labels against the simulated truth, and an upper bound on the
share of sensitive genes among real perturbations in the identifiable regime.

usage: python -I tools/rev_confusion.py <sim dir> <classifier.pkl> <real regime.tsv> <out prefix>
Settings g{0.5,1,2}_<dose>_t<tau> in <sim dir> (true gamma 0.5 sensitive, 1 linear, 2 buffered).
Rows: true class; columns: buffered, indeterminate (joint model) or no label (two-step), sensitive.
Denominator: groups with a joint-model phenotype, all groups, those in the identifiable regime
(probability at least 0.5) and those with a probability of at least 0.8.
Upper bound: a truly sensitive gene of the simulated strength (gamma = 0.5) is labelled sensitive
with probability p (power in the regime), so the share of sensitive labels s is at least pi * p and
pi <= s / p, evaluated at the one-sided 95% Clopper-Pearson upper limit of s. The bound assumes no
false sensitive labels and is therefore conservative.
"""
import glob, os, sys, pickle
import numpy as np, pandas as pd
from scipy.stats import beta
D, CLF, REAL, OUT = sys.argv[1:5]
clf = pickle.load(open(CLF, "rb"))
FEAT = ["dose_mid", "ltau", "mean_k", "ltmean", "ln", "lT", "lde"]

def feats(d):
    d = d.copy()
    d["ltau"] = np.log(d.tau2.clip(lower=0) + 1e-3); d["ltmean"] = np.log(d.target_ctrl_mean + 1e-2)
    d["ln"] = np.log(d.n_cells); d["lT"] = np.log(d["T"].clip(lower=0.1)); d["lde"] = np.log1p(d.n_de_lfsr)
    return d

rows = []
for f in sorted(glob.glob(f"{D}/g*_joint.tsv")):
    t = os.path.basename(f)[:-10]; g = float(t.split("_")[0][1:])
    j = feats(pd.read_csv(f, sep="\t")).set_index("gene")
    j = j[(j.status == "ok") & (j.pheno == 1)]
    d = pd.DataFrame(index=j.index); d["truth"] = "buffered" if g > 1 else "sensitive" if g < 1 else "linear"
    ok = j[FEAT].notna().all(axis=1)
    d["p"] = np.nan; d.loc[ok, "p"] = clf.predict_proba(j.loc[ok, FEAT])[:, 1]
    d["regime"] = d.p >= 0.5
    d["joint"] = j["class"].fillna("indeterminate")
    for m, suf in [("song", "_song.genes.tsv"), ("mix", "_mix.tsv")]:
        d[m] = pd.read_csv(f"{D}/{t}{suf}", sep="\t").set_index("gene")["class"].reindex(j.index).fillna("NA")
    rows.append(d)
A = pd.concat(rows)
COLS = {"joint": ["buffered", "indeterminate", "sensitive"], "song": ["buffered", "NA", "sensitive"], "mix": ["buffered", "NA", "sensitive"]}
out = []
for sn, s in [("all", A.index == A.index), ("regime", A.regime.values), ("regime08", (A.p >= 0.8).values)]:
    X = A[s]
    for m, cols in COLS.items():
        for tr in ["linear", "buffered", "sensitive"]:
            x = X[X.truth == tr][m]
            r = dict(set=sn, method=m, truth=tr, n=len(x))
            r.update({("none" if c == "NA" else c): (x == c).mean() for c in cols})
            out.append(r)
C = pd.DataFrame(out)
C.to_csv(f"{OUT}_confusion.tsv", sep="\t", index=False, float_format="%.4f")
pd.set_option("display.width", 200)
print(C.round(3).to_string(index=False))

R = A[A.regime]
f = (R[R.truth == "linear"].joint == "sensitive").mean()
p = (R[R.truth == "sensitive"].joint == "sensitive").mean()
r = pd.read_csv(REAL, sep="\t", index_col=0); r = r[r.p_safe >= 0.5]
n, k = len(r), int((r.em == "sensitive").sum())
up = beta.ppf(0.95, k + 1, n - k)
bound = up / p
print(f"\nreal regime n {n}, sensitive {k} ({k/n:.3f}), 95% upper {up:.3f}; simulated false sensitive {f:.3f}, power {p:.3f}; truly sensitive share <= {bound:.3f}")
pd.DataFrame([dict(n=n, sensitive=k, share=k / n, upper95=up, false_sensitive=f, power_sensitive=p, bound=bound)]).to_csv(f"{OUT}_sensitive_bound.tsv", sep="\t", index=False, float_format="%.4f")
