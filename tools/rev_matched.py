"""Matched-error comparison of curvature calls (joint model vs two-step methods).

usage: python -I tools/rev_matched.py <dir> [classifier.pkl] > out.txt
Settings g{0.5,1,2}_<dose>_t<tau> in <dir>. Every method is given a graded
statistic: joint model 1 - p_linear (direction from gamma hat); Song and
Mixscale |ln(ED50 / 0.5)| among groups with a response range >= 0.2
(direction: ED50 <= 0.5 buffered). Over a common threshold path, false
nonlinear rate = share of true gamma = 1 groups called, power = share of
gamma = 2 called buffered and of gamma = 0.5 called sensitive. Reports power
at the false rate of the default joint-model rule, at the call share of that
rule, and the area under the false-rate / power curve up to a false rate of 0.2.
Denominator: groups with a joint-model phenotype (optionally only those in the
identifiable regime).
"""
import glob, os, sys, pickle
import numpy as np, pandas as pd
D = sys.argv[1]
clf = pickle.load(open(sys.argv[2], "rb")) if len(sys.argv) > 2 else None
FEAT = ["dose_mid", "ltau", "mean_k", "ltmean", "ln", "lT", "lde"]

def feats(d):
    d = d.copy()
    d["ltau"] = np.log(d.tau2.clip(lower=0) + 1e-3); d["ltmean"] = np.log(d.target_ctrl_mean + 1e-2)
    d["ln"] = np.log(d.n_cells); d["lT"] = np.log(d["T"].clip(lower=0.1)); d["lde"] = np.log1p(d.n_de_lfsr)
    return d

rows = []
for f in sorted(glob.glob(f"{D}/g*_joint.tsv")):
    t = os.path.basename(f)[:-10]
    g = float(t.split("_")[0][1:])
    j = feats(pd.read_csv(f, sep="\t")).set_index("gene")
    ph = (j.status == "ok") & (j.pheno == 1)
    if clf is not None:
        ok = ph & j[FEAT].notna().all(axis=1)
        sf = pd.Series(False, index=j.index); sf[ok] = clf.predict_proba(j.loc[ok, FEAT])[:, 1] >= 0.5
        ph = ph & sf
    j = j[ph]
    d = pd.DataFrame(index=j.index); d["tag"] = t; d["gamma"] = g
    d["joint_s"] = 1 - j.p_linear.fillna(1); d["joint_dir"] = np.where(j.gamma > 1, "buffered", "sensitive")
    d["joint_cls"] = j["class"]
    for m, suf, dc in [("song", "_song.genes.tsv", "delta"), ("mix", "_mix.tsv", "delta")]:
        x = pd.read_csv(f"{D}/{t}{suf}", sep="\t").set_index("gene").reindex(j.index)
        ok = (x[dc] >= 0.2) & x.ed50.notna() & (x.ed50 > 0)
        d[f"{m}_s"] = np.where(ok, np.abs(np.log(x.ed50.clip(lower=1e-12) / 0.5)), -1.0)
        d[f"{m}_dir"] = np.where(x.ed50 <= 0.5, "buffered", "sensitive")
        d[f"{m}_cls"] = x["class"]
    rows.append(d)
A = pd.concat(rows)
truth = np.where(A.gamma > 1, "buffered", np.where(A.gamma < 1, "sensitive", "linear"))
null, buf, sen = truth == "linear", truth == "buffered", truth == "sensitive"
print(f"groups: gamma 1 {null.sum()}, gamma 2 {buf.sum()}, gamma 0.5 {sen.sum()}")

def curve(m):
    s, dr = A[f"{m}_s"].values, A[f"{m}_dir"].values
    th = np.unique(np.concatenate([s[s >= 0], [np.inf]]))[::-1]
    out = []
    for c in th:
        call = s >= c
        if m != "joint":
            call &= s >= 0
        out.append((c, call[null].mean(), (call & (dr == "buffered"))[buf].mean(), (call & (dr == "sensitive"))[sen].mean(), call.mean()))
    return pd.DataFrame(out, columns=["thr", "fpr", "pow_buf", "pow_sen", "share"])

# default joint rule
dj = A.joint_cls.isin(["buffered", "sensitive"])
fpr0 = dj[null].mean(); share0 = dj.mean()
print(f"default joint rule: false nonlinear {fpr0:.3f}, power buffered {(A.joint_cls=='buffered')[buf].mean():.3f}, power sensitive {(A.joint_cls=='sensitive')[sen].mean():.3f}, call share {share0:.3f}")
for m in ["song", "mix"]:
    dc = A[f"{m}_cls"].isin(["buffered", "sensitive"])
    print(f"default {m} rule: false nonlinear {dc[null].mean():.3f}, power buffered {(A[f'{m}_cls']=='buffered')[buf].mean():.3f}, power sensitive {(A[f'{m}_cls']=='sensitive')[sen].mean():.3f}, call share {dc.mean():.3f}")
res = {}
for m in ["joint", "song", "mix"]:
    c = curve(m); res[m] = c
    a = c[c.fpr <= fpr0].iloc[-1] if (c.fpr <= fpr0).any() else c.iloc[0]
    b = c.iloc[(c.share - share0).abs().argmin()]
    x = np.concatenate([[0], c.fpr.values]); yb = np.concatenate([[0], c.pow_buf.values]); ys = np.concatenate([[0], c.pow_sen.values])
    k = x <= 0.2
    pauc = lambda y: np.trapezoid(y[k], x[k]) / 0.2
    print(f"{m:5s} at false rate <= {fpr0:.3f}: false {a.fpr:.3f} power buffered {a.pow_buf:.3f} sensitive {a.pow_sen:.3f} | at call share {share0:.3f}: false {b.fpr:.3f} buffered {b.pow_buf:.3f} sensitive {b.pow_sen:.3f} | partial AUC (false <= 0.2) buffered {pauc(yb):.3f} sensitive {pauc(ys):.3f}")
    c.to_csv(f"{D}/matched_{m}{'_safe' if clf is not None else ''}.tsv", sep="\t", index=False)
