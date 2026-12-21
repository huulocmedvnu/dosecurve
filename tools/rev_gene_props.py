"""Curvature and buffered labels against two gene properties, among perturbations in the
identifiable regime of each line.

usage: python -I tools/rev_gene_props.py <maps dir> <out prefix>
1. Dosage sensitivity: probability of haploinsufficiency (pHaplo, Collins et al. 2022), with
   pHaplo >= 0.86 as haploinsufficient. Log estimated curvature (OLS, HC3 errors) and buffered
   label (logistic) on haploinsufficiency, unadjusted and adjusted for ln T, ln target UMI in
   controls, mean posterior knockdown, ln n cells and ln(1 + DE genes).
2. Protein half-life (median over human primary cell types, Mathieson et al. 2018): buffered
   fraction by tertile of half-life in each line, and pooled logistic regression on ln half-life
   with line indicators, unadjusted and adjusted for the same covariates.
Inputs: <maps dir>/{line}_regime.tsv, ext/collins2022/Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz,
ext/halflife/m5.xlsx. Writes <out prefix>_dosage.tsv and <out prefix>_halflife.tsv.
"""
import sys
import numpy as np, pandas as pd, statsmodels.api as sm
from scipy.stats import chi2_contingency
MAPS, OUT = sys.argv[1:3]
LINES = ["k562", "jurkat", "rpe1", "hepg2"]
COV = ["lT", "lt", "mean_k", "ln", "lde"]

ph = pd.read_csv("ext/collins2022/Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz", sep="\t")
ph = ph.rename(columns={"#gene": "g"}).drop_duplicates("g").set_index("g").pHaplo
hl = pd.read_excel("ext/halflife/m5.xlsx", sheet_name="protein half lives all")
cols = [c for c in hl.columns if c.endswith("half_life") and not c.startswith("Mouse")]
hl = hl.groupby("gene_name")[cols].median().median(axis=1)


def regime(line):
    R = pd.read_csv(f"{MAPS}/{line}_regime.tsv", sep="\t").rename(columns={"gene": "id"})
    R = R[R.p_safe >= 0.5].copy()
    R["sym"] = R.id.str.split("|").str[-1]
    R["buf"] = (R.em == "buffered").astype(float)
    R["lT"] = np.log(R["T"].clip(lower=0.1)); R["lt"] = np.log(R.target_ctrl_mean + 1e-2)
    R["ln"] = np.log(R.n_cells); R["lde"] = np.log1p(R.n_de_lfsr)
    R["line"] = line
    return R[np.isfinite(R[COV]).all(axis=1)].reset_index(drop=True)


rows = []
for line in LINES:
    S = regime(line)
    S["ph"] = ph.reindex(S.sym).values
    S = S.dropna(subset=["ph", "gamma"]).reset_index(drop=True)
    S["hi"] = (S.ph >= 0.86).astype(float); S["lg"] = np.log(S.gamma)
    r = dict(line=line, n=len(S), n_hi=int(S.hi.sum()), gamma_median_hi=np.exp(S.lg[S.hi == 1].median()),
             gamma_median_other=np.exp(S.lg[S.hi == 0].median()), at_grid_max=(S.gamma >= 3.99).mean(),
             buffered_hi=S.buf[S.hi == 1].mean(), buffered_other=S.buf[S.hi == 0].mean())
    for tag, X in [("unadj", ["hi"]), ("adj", ["hi"] + COV)]:
        m = sm.OLS(S.lg, sm.add_constant(S[X])).fit(cov_type="HC3")
        lo, hi = m.conf_int().loc["hi"]
        r.update({f"loggamma_beta_{tag}": m.params.hi, f"loggamma_lo_{tag}": lo, f"loggamma_hi_{tag}": hi, f"loggamma_p_{tag}": m.pvalues.hi})
        g = sm.Logit(S.buf, sm.add_constant(S[X])).fit(disp=0)
        lo, hi = np.exp(g.conf_int().loc["hi"])
        r.update({f"buffered_or_{tag}": np.exp(g.params.hi), f"buffered_lo_{tag}": lo, f"buffered_hi_{tag}": hi, f"buffered_p_{tag}": g.pvalues.hi})
    rows.append(r)
D = pd.DataFrame(rows)
D.to_csv(f"{OUT}_dosage.tsv", sep="\t", index=False, float_format="%.6f")
pd.set_option("display.width", 250)
print("== haploinsufficiency (pHaplo >= 0.86), identifiable regime")
print(D.round(3).to_string(index=False))

rows, A = [], []
for line in LINES:
    S = regime(line)
    S["lhl"] = np.log(hl.reindex(S.sym).values.astype(float))
    S = S[np.isfinite(S.lhl)].copy()
    S["tert"] = pd.qcut(S.lhl, 3, labels=["short", "middle", "long"])
    fr = S.groupby("tert", observed=True).buf.mean()
    hh = np.exp(S.groupby("tert", observed=True).lhl.median())
    p = chi2_contingency(pd.crosstab(S.tert, S.buf))[1]
    rows.append(dict(line=line, n=len(S), buffered_short=fr["short"], buffered_middle=fr["middle"], buffered_long=fr["long"],
                     halflife_h_short=hh["short"], halflife_h_middle=hh["middle"], halflife_h_long=hh["long"], chi2_p=p))
    A.append(S)
H = pd.DataFrame(rows)
A = pd.concat(A, ignore_index=True)
L = pd.get_dummies(A.line, drop_first=True).astype(float)
for tag, C in [("unadj", []), ("adj", COV)]:
    g = sm.Logit(A.buf, sm.add_constant(pd.concat([A[["lhl"] + C], L], axis=1))).fit(disp=0)
    lo, hi = np.exp(g.conf_int().loc["lhl"])
    H[f"pooled_or_{tag}"], H[f"pooled_lo_{tag}"], H[f"pooled_hi_{tag}"], H[f"pooled_p_{tag}"] = np.exp(g.params.lhl), lo, hi, g.pvalues.lhl
H.to_csv(f"{OUT}_halflife.tsv", sep="\t", index=False, float_format="%.6f")
print("\n== buffered fraction by protein half-life tertile, identifiable regime (pooled OR per ln unit of half-life)")
print(H.round(3).to_string(index=False))
