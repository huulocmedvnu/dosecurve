"""Complex enrichment of buffered calls adjusted for measurement covariates.

usage: python -I tools/rev_confound.py <regime.tsv> [joint.tsv] [label]
Logistic regression of the buffered call (joint model) on complex membership
with covariates: phenotype strength ln T, target expression in controls
ln(UMI per cell), mean posterior knockdown, ln n cells, DE gene count, and
protein half-life (median over human primary cell types, Mathieson et al.
2018). Fitted among all perturbations with a phenotype and within the
identifiable regime. With joint.tsv, classes are taken from that file.
"""
import sys, re, numpy as np, pandas as pd, statsmodels.api as sm
R = pd.read_csv(sys.argv[1], sep="\t", index_col=0)
if len(sys.argv) > 2 and sys.argv[2] != "-":
    J = pd.read_csv(sys.argv[2], sep="\t").set_index("gene")
    R["em"] = J["class"].reindex(R.index)
lab = sys.argv[3] if len(sys.argv) > 3 else ""
FAM = {"proteasome": r"^PSM[ABCD]\d", "RNA Pol II": r"^POLR2[A-L]$", "cytosolic ribosome": r"^RP[LS]\d", "mito ribosome": r"^MRP[LS]"}
hl = pd.read_excel("ext/halflife/m5.xlsx", sheet_name="protein half lives all")
cols = [c for c in hl.columns if c.endswith("half_life") and not c.startswith("Mouse")]
hl = hl.groupby("gene_name")[cols].median().median(axis=1)
R["gene_sym"] = R.index.str.split("|").str[-1]
R["lhl"] = np.log(hl.reindex(R.gene_sym).values.astype(float)); R.loc[~np.isfinite(R.lhl), "lhl"] = np.nan
R["y"] = (R.em == "buffered").astype(float)
R["lT"] = np.log(R["T"].clip(lower=0.1)); R["lt"] = np.log(R.target_ctrl_mean + 1e-2); R["ln"] = np.log(R.n_cells); R["lde"] = np.log1p(R.n_de_lfsr)
for f, p in FAM.items():
    R[f] = R.gene_sym.str.match(p).astype(float)
cov = ["lT", "lt", "mean_k", "ln", "lde"]
class Firth:
    """Firth bias-reduced logistic regression (finite estimates under separation), Wald intervals.
    Newton steps on the penalized log-likelihood with step halving; columns are fitted on a
    standardized scale and transformed back."""
    def __init__(self, y, X0):
        mu, sd = X0.mean(0), X0.std(0); sd[sd == 0] = 1
        X = np.column_stack([np.ones(len(X0)), (X0 - mu) / sd])
        def pl(b):
            eta = X @ b; p = 1 / (1 + np.exp(-eta)); W = p * (1 - p)
            sign, ld = np.linalg.slogdet(X.T @ (X * W[:, None]))
            return np.sum(y * eta - np.logaddexp(0, eta)) + 0.5 * ld
        b = np.zeros(X.shape[1]); cur = pl(b)
        for _ in range(500):
            p = 1 / (1 + np.exp(-X @ b)); W = p * (1 - p)
            I = X.T @ (X * W[:, None]); Ii = np.linalg.inv(I)
            h = np.einsum("ij,jk,ik->i", X * np.sqrt(W)[:, None], Ii, X * np.sqrt(W)[:, None])
            step = Ii @ (X.T @ (y - p + h * (0.5 - p)))
            t = 1.0
            while t > 1e-6:
                new = pl(b + t * step)
                if new >= cur - 1e-12:
                    break
                t /= 2
            b = b + t * step; done = abs(new - cur) < 1e-10; cur = new
            if done:
                break
        p = 1 / (1 + np.exp(-X @ b)); W = p * (1 - p)
        Ii = np.linalg.inv(X.T @ (X * W[:, None]))
        se = np.sqrt(np.diag(Ii))
        from scipy.stats import norm
        self.p = 2 * norm.sf(np.abs(b / se))
        self.b = np.r_[b[0], b[1:] / sd]; self.se = np.r_[se[0], se[1:] / sd]
def fit(d, X):
    d = d.dropna(subset=X + ["y"])
    f = Firth(d.y.values.astype(float), d[X].values.astype(float))
    m = type("M", (), {})()
    m.params = pd.Series(f.b[1:], index=X); m.pvalues = pd.Series(f.p[1:], index=X)
    lo, hi = f.b[1:] - 1.96 * f.se[1:], f.b[1:] + 1.96 * f.se[1:]
    m.conf_int = lambda: pd.DataFrame({0: lo, 1: hi}, index=X)
    return m, len(d)
print(f"== {lab} n phenotype {len(R)}, regime {int((R.p_safe>=0.5).sum())}, half-life available {R.lhl.notna().mean():.2f}")
for setn, d in [("all phenotype", R), ("regime", R[R.p_safe >= 0.5])]:
    for name, X in [("unadjusted", list(FAM)), ("+ covariates", list(FAM) + cov), ("+ covariates + half-life", list(FAM) + cov + ["lhl"])]:
        try:
            m, n = fit(d, X)
        except Exception as e:
            print(setn, name, "fit failed", e); continue
        s = "; ".join(f"{f} OR {np.exp(m.params[f]):.2f} [{np.exp(m.conf_int().loc[f,0]):.2f}, {np.exp(m.conf_int().loc[f,1]):.2f}]" for f in FAM if f in m.params and d[f].sum() >= 2)
        extra = " | " + "; ".join(f"{c} OR {np.exp(m.params[c]):.2f} p {m.pvalues[c]:.1e}" for c in cov + ["lhl"] if c in m.params) if name != "unadjusted" else ""
        print(f"  {setn:13s} {name:26s} n {n}: {s}{extra}")
