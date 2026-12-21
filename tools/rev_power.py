"""Label rates per simulated setting with known curvature, within the identifiable regime (Figure 2c).

usage: python -I tools/rev_power.py <sim dir> <classifier.pkl> <out.tsv>
Settings g{0.5,1,2}_<dose>_t<tau> (medium effect tier). For each setting and method, the share
of groups with a joint-model phenotype in the regime labelled buffered and sensitive.
"""
import glob, os, sys, pickle
import numpy as np, pandas as pd
D, CLF, OUT = sys.argv[1:4]
clf = pickle.load(open(CLF, "rb"))
FEAT = ["dose_mid", "ltau", "mean_k", "ltmean", "ln", "lT", "lde"]

def feats(d):
    d = d.copy(); d["ltau"] = np.log(d.tau2.clip(lower=0) + 1e-3); d["ltmean"] = np.log(d.target_ctrl_mean + 1e-2)
    d["ln"] = np.log(d.n_cells); d["lT"] = np.log(d["T"].clip(lower=0.1)); d["lde"] = np.log1p(d.n_de_lfsr); return d

rows = []
for f in sorted(glob.glob(f"{D}/g*_*_t*_joint.tsv")):
    t = os.path.basename(f)[:-10]; g, dose, tau = t.split("_")
    j = feats(pd.read_csv(f, sep="\t")).set_index("gene"); j = j[(j.status == "ok") & (j.pheno == 1)]
    j = j[j[FEAT].notna().all(axis=1)]; j = j[clf.predict_proba(j[FEAT])[:, 1] >= 0.5]
    r = dict(gamma=float(g[1:]), dose=dose, tau=float(tau[1:]), n=len(j))
    r["joint_B"], r["joint_S"] = (j["class"] == "buffered").mean(), (j["class"] == "sensitive").mean()
    for m, suf in [("song", "_song.genes.tsv"), ("mix", "_mix.tsv")]:
        x = pd.read_csv(f"{D}/{t}{suf}", sep="\t").set_index("gene")["class"].reindex(j.index)
        r[m + "_B"], r[m + "_S"] = (x == "buffered").mean(), (x == "sensitive").mean()
    rows.append(r)
d = pd.DataFrame(rows)
d.to_csv(OUT, sep="\t", index=False, float_format="%.4f")
pd.set_option("display.width", 200)
print(d.round(3).to_string(index=False))
