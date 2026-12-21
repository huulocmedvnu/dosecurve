"""Export raw counts of selected perturbations plus all control cells to HDF5
for the original Mixscale R package.
usage: python -I tools/rev_mix_export.py <cache> <out.h5> GENE1,GENE2,...
"""
import sys, numpy as np, h5py
S, OUT, genes = sys.argv[1], sys.argv[2], sys.argv[3].split(",")
indptr = np.fromfile(f"{S}/indptr.bin", np.uint64)
idx = np.memmap(f"{S}/idx.bin", np.uint16, "r"); cnt = np.memmap(f"{S}/cnt.bin", np.uint16, "r")
members = np.fromfile(f"{S}/members.bin", np.uint32)
gn = [g for g in open(f"{S}/genes.txt").read().split("\n") if g]
groups = {l.split("\t")[0]: (int(l.split("\t")[1]), int(l.split("\t")[2])) for l in open(f"{S}/groups.tsv").read().strip().split("\n")}
rows, lab = [], []
for g in ["control"] + genes:
    o, n = groups[g]
    m = members[o:o + n]; rows += list(m); lab += ["NT" if g == "control" else g] * n
ip = [0]; ii, xx = [], []
for r in rows:
    a, b = int(indptr[r]), int(indptr[r + 1])
    ii.append(np.asarray(idx[a:b], np.int32)); xx.append(np.asarray(cnt[a:b], np.float64)); ip.append(ip[-1] + b - a)
with h5py.File(OUT, "w") as h:
    h["indices"] = np.concatenate(ii); h["data"] = np.concatenate(xx); h["indptr"] = np.array(ip, np.int64)
    h["genes"] = np.array(gn, dtype="S"); h["label"] = np.array(lab, dtype="S"); h["row"] = np.array(rows, np.int64)
print(f"{len(rows)} cells, {len(gn)} genes -> {OUT}")
