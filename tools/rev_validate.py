"""Check that every output table is complete: expected number of rows (one per
group, from the setting's group count) and an intact last line.
usage: python -I tools/rev_validate.py <dir> <expected_rows> [suffixes...]
Prints incomplete files; writes <file>.done for complete ones.
"""
import sys, glob, os
D, N = sys.argv[1], int(sys.argv[2])
suf = sys.argv[3:] or ["_joint.tsv", "_song.genes.tsv", "_mix.tsv", "_noash.tsv", "_nocf.tsv", "_notau.tsv", "_gn9.tsv", "_gn33.tsv", "_gmax8.tsv", "_deg2.tsv", "_deg6.tsv"]
good = bad = 0
for f in sorted(glob.glob(f"{D}/*.tsv")):
    if not any(f.endswith(s) for s in suf):
        continue
    if not os.path.exists(f):
        continue
    raw = open(f, "rb").read()
    lines = raw.decode().split("\n")
    ok = raw.endswith(b"\n") and len(lines) - 2 == N
    if ok:
        nf = len(lines[0].split("\t")); ok = all(len(l.split("\t")) == nf for l in lines[1:-1])
    if ok:
        open(f + ".done", "w").close(); good += 1
    else:
        bad += 1; print("INCOMPLETE", f, len(lines) - 2)
        if os.path.exists(f + ".done"): os.remove(f + ".done")
print(f"{D}: complete {good}, incomplete {bad}")
