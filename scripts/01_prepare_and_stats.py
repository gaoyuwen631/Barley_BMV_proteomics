"""
Step 1: tidy -> filter -> log2 -> impute -> statistics (Perseus-style, following Adekanye et al. 2026 Fig. 6)

Input : VT_Barley_proteomics_summary_20260522.xlsx (sheet Proteins_all, PG.Quantity block)
Output: results/01_*.tsv

Statistics
  * 6-group ANOVA  : SAM-style modified F, S0 = 0.5, permutation FDR (250 perms), cutoff FDR 0.01   (paper Fig. 6d)
  * BMV vs CK t-test at day 3/5/7 : SAM-style t, S0 = 0.1, permutation FDR, cutoff FDR 0.05      (paper Fig. 6i)
"""
import sys, os, re
from pathlib import Path
BASE = str(Path(__file__).resolve().parents[1])   # repository root (folder that contains scripts/)
sys.path.insert(0, f"{BASE}/pylib")
import numpy as np, pandas as pd
from itertools import combinations
from scipy import stats

# Input Excel: first command-line argument, or by default the file next to the repository folder
XLSX = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(BASE), "VT_Barley_proteomics_summary_20260522.xlsx")
OUT = f"{BASE}/results"
rng = np.random.default_rng(2026)

GROUPS = ["BMV3", "BMV5", "BMV7", "CK3", "CK5", "CK7"]
N_PERM_ANOVA = 250
S0_ANOVA, FDR_ANOVA = 0.5, 0.01
S0_T, FDR_T = 0.1, 0.05

# ---------------------------------------------------------------- 1. read + tidy
raw = pd.read_excel(XLSX, sheet_name="Proteins_all")
info_cols = ["PG.ProteinGroups", "PG.ProteinAccessions", "PG.Genes", "PG.ProteinDescriptions",
             "PG.MolecularWeight", "PG.NrOfStrippedSequencesIdentified (Experiment-wide)"]

def sample_name(col):
    m = re.search(r"leaf_(BMV\d|CK\d)_rep(\d+)", col)
    g, r = m.group(1), m.group(2)
    if g == "CK7" and r in ("5", "11"):   # rep4 / rep5 / rep11 are the same sample (user confirmed)
        r = "4"
    return f"{g}_rep{r}"

qcols = [c for c in raw.columns if c.endswith(".PG.Quantity")]
pcols = [c for c in raw.columns if c.endswith(".PG.NrOfStrippedSequencesIdentified") and c.startswith("[")]
samples = [sample_name(c) for c in qcols]
assert [sample_name(c) for c in pcols] == samples

meta = pd.DataFrame({"sample": samples})
meta["group"] = meta["sample"].str.split("_").str[0]
meta["treatment"] = meta["group"].str.extract(r"(BMV|CK)")[0]
meta["day"] = meta["group"].str.extract(r"(\d)")[0].astype(int)
meta.to_csv(f"{OUT}/01_sample_metadata.tsv", sep="\t", index=False)

info = raw[info_cols].copy()
info.columns = ["ProteinGroup", "Accessions", "Genes", "Description", "MW", "NrPeptides"]
quant = raw[qcols].apply(pd.to_numeric, errors="coerce")
quant.columns = samples
quant.index = info["ProteinGroup"].values
info.index = info["ProteinGroup"].values
print("Proteins in file:", len(quant))

# ---------------------------------------------------------------- 2. filter (reproduce slide 1)
valid = quant.notna()
grp_of = meta.set_index("sample")["group"]
valid_per_group = valid.T.groupby(grp_of).sum().T          # proteins x groups
keep1 = (valid_per_group >= 2).any(axis=1)
print("Filter 1 (>=2 valid values in >=1 group):", keep1.sum(), " (slides: 9,936)")
keep2 = keep1 & (info["NrPeptides"] >= 2)
print("Filter 2 (+ >=2 peptides):", keep2.sum(), " (slides: 8,724)")

q = np.log2(quant.loc[keep2])
inf = info.loc[keep2]

# missing-value summary per group (for 'only in BMV' style calls)
vpg = valid_per_group.loc[keep2]

# ---------------------------------------------------------------- 3. normalisation check
med = q.median()
print("Per-sample log2 medians (range): %.2f - %.2f" % (med.min(), med.max()))
# Spectronaut output is already cross-run normalised; medians differ <0.5 log2 -> no extra normalisation

# ---------------------------------------------------------------- 4. imputation (Perseus default: width 0.3, downshift 1.8)
qi = q.copy()
imputed_mask = q.isna()
for s in qi.columns:
    col = q[s].dropna()
    mu, sd = col.mean() - 1.8 * col.std(), 0.3 * col.std()
    n = q[s].isna().sum()
    qi.loc[q[s].isna(), s] = rng.normal(mu, sd, n)
print("Imputed values: %d of %d (%.1f%%)" % (imputed_mask.values.sum(), q.size, 100 * imputed_mask.values.mean()))

# ---------------------------------------------------------------- helpers
X = qi[meta["sample"]].values
labels = meta["group"].values

def anova_d(X, labels, s0):
    """SAM-style multi-class statistic: sqrt(MS_between) / (sqrt(MS_within) + s0); equals sqrt(F) when s0 = 0"""
    gm = X.mean(axis=1, keepdims=True)
    ssb = np.zeros(X.shape[0]); ssw = np.zeros(X.shape[0])
    ug = np.unique(labels)
    for g in ug:
        Xg = X[:, labels == g]
        mg = Xg.mean(axis=1)
        ssb += Xg.shape[1] * (mg - gm[:, 0]) ** 2
        ssw += ((Xg - mg[:, None]) ** 2).sum(axis=1)
    k, n = len(ug), X.shape[1]
    return np.sqrt(ssb / (k - 1)) / (np.sqrt(ssw / (n - k)) + s0), ssb, ssw

def perm_fdr(obs, null):
    """Permutation FDR (SAM / Perseus): for each observed |stat| t, FDR = mean #null >= t / #obs >= t; monotone q."""
    obs_sorted = np.sort(obs)[::-1]
    null_sorted = np.sort(null.ravel())
    n_perm = null.shape[0]
    n_null_ge = len(null_sorted) - np.searchsorted(null_sorted, obs_sorted, side="left")
    n_obs_ge = np.arange(1, len(obs_sorted) + 1)
    fdr = np.minimum(1, (n_null_ge / n_perm) / n_obs_ge)
    fdr = np.minimum.accumulate(fdr[::-1])[::-1]       # monotone
    order = np.argsort(-obs, kind="stable")
    q = np.empty_like(fdr); q[order] = fdr
    return q

# ---------------------------------------------------------------- 5. 6-group ANOVA (Fig. 6d)
d_obs, ssb, ssw = anova_d(X, labels, S0_ANOVA)
F = (ssb / 5) / (ssw / 12)
p_anova = stats.f.sf(F, 5, 12)
null = np.empty((N_PERM_ANOVA, X.shape[0]))
for i in range(N_PERM_ANOVA):
    null[i] = anova_d(X, rng.permutation(labels), S0_ANOVA)[0]
q_anova = perm_fdr(d_obs, null)

res = inf[["Accessions", "Genes", "Description", "NrPeptides"]].copy()
res["ANOVA_stat_S0.5"] = d_obs
res["ANOVA_p"] = p_anova
res["ANOVA_permFDR"] = q_anova
res["ANOVA_sig"] = q_anova < FDR_ANOVA
print("ANOVA significant (perm FDR < %.2f, S0 = %.1f): %d" % (FDR_ANOVA, S0_ANOVA, res["ANOVA_sig"].sum()))
print("   (plain ANOVA p < 0.05: %d)" % (p_anova < 0.05).sum())

# group means
for g in GROUPS:
    res[f"mean_{g}"] = qi.loc[:, meta.loc[meta.group == g, "sample"]].mean(axis=1)
    res[f"nValid_{g}"] = vpg[g]

# ---------------------------------------------------------------- 6. BMV vs CK t-test per day (Fig. 6i)
def t_d(A, B, s0):
    na, nb = A.shape[1], B.shape[1]
    diff = A.mean(1) - B.mean(1)
    sp = np.sqrt(((na - 1) * A.var(1, ddof=1) + (nb - 1) * B.var(1, ddof=1)) / (na + nb - 2))
    se = sp * np.sqrt(1 / na + 1 / nb)
    return diff / (se + s0), diff / se, diff

for day in (3, 5, 7):
    sa = meta.loc[meta.group == f"BMV{day}", "sample"].tolist()
    sb = meta.loc[meta.group == f"CK{day}", "sample"].tolist()
    A, B = qi[sa].values, qi[sb].values
    d, t, diff = t_d(A, B, S0_T)
    p = 2 * stats.t.sf(np.abs(t), 4)
    # all 3-vs-3 label swaps except identity and complete swap (18 permutations)
    AB = np.hstack([A, B]); idx = range(6)
    nulls = []
    for comb in combinations(idx, 3):
        comb = list(comb)
        if comb in ([0, 1, 2], [3, 4, 5]):
            continue
        rest = [i for i in idx if i not in comb]
        nulls.append(np.abs(t_d(AB[:, comb], AB[:, rest], S0_T)[0]))
    qv = perm_fdr(np.abs(d), np.array(nulls))
    tag = f"D{day}"
    res[f"{tag}_log2FC_BMVvsCK"] = diff
    res[f"{tag}_t_p"] = p
    res[f"{tag}_BH"] = stats.false_discovery_control(p)
    res[f"{tag}_permFDR"] = qv
    res[f"{tag}_sig"] = qv < FDR_T
    res[f"{tag}_direction"] = np.where(qv < FDR_T, np.where(diff > 0, "up", "down"), "ns")
    print(f"Day {day} BMV vs CK: up {np.sum((qv<FDR_T)&(diff>0))}, down {np.sum((qv<FDR_T)&(diff<0))} "
          f"(perm FDR < {FDR_T}, S0 = {S0_T});  with |log2FC|>=1: up {np.sum((qv<FDR_T)&(diff>=1))}, down {np.sum((qv<FDR_T)&(diff<=-1))}")

# ---------------------------------------------------------------- 6b. limma-style moderated t (empirical Bayes)
# One-way model with 6 group means (residual df = 12), variances shrunk with limma's squeezeVar
# (Smyth 2004). Contrasts BMVd - CKd. This is the standard R/limma approach and has much more power
# with n = 3 than an ordinary per-comparison t-test.
from scipy.special import digamma, polygamma
def trigamma(x): return polygamma(1, x)
def trigamma_inverse(x):
    y = 0.5 + 1 / x
    for _ in range(50):
        tri = trigamma(y)
        dif = tri * (1 - tri / x) / polygamma(2, y)
        y = y + dif
        if np.max(-dif / y) < 1e-8:
            break
    return y

gmeans = np.column_stack([X[:, labels == g].mean(1) for g in GROUPS])
s2 = ssw / (X.shape[1] - len(GROUPS)); dres = X.shape[1] - len(GROUPS)
z = np.log(s2); e = z - digamma(dres / 2) + np.log(dres / 2)
evar = np.var(e, ddof=1) - trigamma(dres / 2)
d0 = 2 * trigamma_inverse(evar) if evar > 0 else np.inf
s0sq = np.exp(e.mean() + digamma(d0 / 2) - np.log(d0 / 2)) if np.isfinite(d0) else np.exp(e.mean())
s2post = (d0 * s0sq + dres * s2) / (d0 + dres)
dftot = d0 + dres
print("eBayes prior: d0 = %.2f, s0^2 = %.4f (residual df = %d)" % (d0, s0sq, dres))
for day in (3, 5, 7):
    i, j = GROUPS.index(f"BMV{day}"), GROUPS.index(f"CK{day}")
    diff = gmeans[:, i] - gmeans[:, j]
    tmod = diff / np.sqrt(s2post * (1 / 3 + 1 / 3))
    pm = 2 * stats.t.sf(np.abs(tmod), dftot)
    bh = stats.false_discovery_control(pm)
    tag = f"D{day}"
    res[f"{tag}_modT_p"] = pm
    res[f"{tag}_modT_BH"] = bh
    sig = (bh < 0.05) & (np.abs(diff) >= 1)
    res[f"{tag}_DEP"] = np.where(sig, np.where(diff > 0, "up", "down"), "ns")
    print(f"Day {day} moderated t: BH<0.05 -> {np.sum(bh<0.05)};  BH<0.05 & |log2FC|>=1 -> up {np.sum(sig&(diff>0))}, down {np.sum(sig&(diff<0))}")

# ---------------------------------------------------------------- 7. save
res.index.name = "ProteinGroup"
res.to_csv(f"{OUT}/01_stats_all_proteins.tsv", sep="\t")
qi.index.name = "ProteinGroup"; q.index.name = "ProteinGroup"
q.to_csv(f"{OUT}/01_log2_filtered_noImpute.tsv", sep="\t")
qi.to_csv(f"{OUT}/01_log2_filtered_imputed.tsv", sep="\t")
imputed_mask.to_csv(f"{OUT}/01_imputed_mask.tsv", sep="\t")
print("saved to", OUT)
