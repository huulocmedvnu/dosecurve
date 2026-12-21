"""Call rates per simulated setting, method and variant.

usage: python -I tools/rev_summary.py <dir> <out.tsv> [classifier.pkl]
For every <tag>_joint*.tsv (variants: <tag>_<variant>.tsv) in <dir>, rates
among groups with a joint-model phenotype (q < 0.05) of buffered, sensitive,
indeterminate, plus Song and Mixscale classes on the same groups. With a
classifier (results/maps/*_clf.pkl from tools/realmap2.py) the rates are also given within the
identifiable regime (predicted probability >= 0.5, full joint model features).
"""
import glob, os, sys, pickle
import numpy as np, pandas as pd

D, OUT = sys.argv[1], sys.argv[2]
clf = pickle.load(open(sys.argv[3], "rb")) if len(sys.argv) > 3 else None
FEAT = ["dose_mid", "ltau", "mean_k", "ltmean", "ln", "lT", "lde"]


def feats(d):
    d = d.copy()
    d["ltau"] = np.log(d.tau2.clip(lower=0) + 1e-3)
    d["ltmean"] = np.log(d.target_ctrl_mean + 1e-2)
    d["ln"] = np.log(d.n_cells)
    d["lT"] = np.log(d["T"].clip(lower=0.1))
    d["lde"] = np.log1p(d.n_de_lfsr)
    return d


def rates(c):
    return dict(B=(c == "buffered").mean(), S=(c == "sensitive").mean(), I=(c == "indeterminate").mean())


rows = []
tags = sorted({os.path.basename(f)[:-len("_truth.tsv")] for f in glob.glob(f"{D}/*_truth.tsv")})
for t in tags:
    vfiles = [f for f in glob.glob(f"{D}/{t}_*.tsv") if not any(f.endswith(s) for s in ("_truth.tsv", "_song.genes.tsv", "_song.bins.tsv", "_mix.tsv"))]
    if not os.path.exists(f"{D}/{t}_joint.tsv"):
        continue
    base = feats(pd.read_csv(f"{D}/{t}_joint.tsv", sep="\t")).set_index("gene")
    ph = (base.status == "ok") & (base.pheno == 1)
    safe = pd.Series(False, index=base.index)
    if clf is not None:
        ok = ph & base[FEAT].notna().all(axis=1)
        if ok.any():
            safe[ok] = clf.predict_proba(base.loc[ok, FEAT])[:, 1] >= 0.5
    sets = {"all": ph, "safe": ph & safe}
    two = {}
    for m, suf in [("song", "_song.genes.tsv"), ("mix", "_mix.tsv")]:
        if os.path.exists(f"{D}/{t}{suf}"):
            two[m] = pd.read_csv(f"{D}/{t}{suf}", sep="\t").set_index("gene")["class"].reindex(base.index).fillna("NA")
    for f in vfiles:
        v = os.path.basename(f)[len(t) + 1:-4]
        j = pd.read_csv(f, sep="\t").set_index("gene").reindex(base.index)
        for sn, s in sets.items():
            r = dict(tag=t, method=v, set=sn, n=int(s.sum()), n_pheno_variant=int(((j.status == "ok") & (j.pheno == 1)).sum()))
            r.update(rates(j["class"][s]))
            rows.append(r)
    for m, c in two.items():
        for sn, s in sets.items():
            r = dict(tag=t, method=m, set=sn, n=int(s.sum()))
            r.update(rates(c[s]))
            rows.append(r)
d = pd.DataFrame(rows)
d.to_csv(OUT, sep="\t", index=False, float_format="%.4f")
print(f"{len(tags)} settings, {len(d)} rows -> {OUT}")
