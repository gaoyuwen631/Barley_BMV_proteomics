"""
Step 3: figures modelled on Adekanye et al. 2026 Plant Physiol. Fig. 6c-i + Venn diagrams + GO enrichment

  Fig6c  PCA
  Fig6d  heatmap of ANOVA-significant proteins (perm FDR 0.01, S0 0.5, >=2 peptides), z-scored, Ward clustering
  Fig6e-f GO enrichment of heatmap clusters (hypergeometric, background = 8,724 quantified proteins)
  Fig6g-h representative proteins
  Fig6i  volcano plots BMV vs CK at day 3 / 5 / 7 (moderated t, BH < 0.05, |log2FC| >= 1)
  Venn   up- and down-regulated DEPs across day 3 / 5 / 7 (+ GO enrichment of each set)
"""
import sys, warnings
from pathlib import Path
BASE = str(Path(__file__).resolve().parents[1])   # repository root (folder that contains scripts/)
sys.path.insert(0, f"{BASE}/pylib")
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import gridspec
from matplotlib.colors import ListedColormap
from matplotlib_venn import venn3
from matplotlib_venn.layout.venn3 import DefaultLayoutAlgorithm
from scipy.cluster.hierarchy import linkage, fcluster, dendrogram
from scipy import stats
from sklearn.decomposition import PCA

R, F = f"{BASE}/results", f"{BASE}/figures"
plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42, "font.family": "DejaVu Sans"})
GROUPS = ["BMV3", "BMV5", "BMV7", "CK3", "CK5", "CK7"]
GCOL = {"BMV3": "#f4a582", "BMV5": "#d6604d", "BMV7": "#b2182b", "CK3": "#92c5de", "CK5": "#4393c3", "CK7": "#2166ac"}
UP, DOWN = "#c0392b", "#2c6fbb"

res = pd.read_csv(f"{R}/01_stats_all_proteins.tsv", sep="\t", index_col=0)
ann = pd.read_csv(f"{R}/02_protein_annotation.tsv", sep="\t", index_col=0).fillna("")
qi = pd.read_csv(f"{R}/01_log2_filtered_imputed.tsv", sep="\t", index_col=0)
meta = pd.read_csv(f"{R}/01_sample_metadata.tsv", sep="\t")
p2go = pd.read_csv(f"{R}/02_protein2GO_propagated.tsv", sep="\t")
order = [s for g in GROUPS for s in meta.loc[meta.group == g, "sample"]]
grp = meta.set_index("sample")["group"]
res = res.join(ann)

def save(fig, name):
    fig.savefig(f"{F}/{name}.pdf", bbox_inches="tight"); fig.savefig(f"{F}/{name}.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

# =============================================================== Fig 6c  PCA
pca = PCA(n_components=2); pc = pca.fit_transform(qi[order].T.values - qi[order].T.values.mean(0))
fig, ax = plt.subplots(figsize=(4.6, 4))
for g in GROUPS:
    i = [order.index(s) for s in meta.loc[meta.group == g, "sample"]]
    ax.scatter(pc[i, 0], pc[i, 1], s=45, color=GCOL[g], edgecolor="k", lw=.4, label=g,
               marker="o" if g.startswith("BMV") else "s")
ax.set_xlabel(f"PC1 ({100*pca.explained_variance_ratio_[0]:.1f}%)"); ax.set_ylabel(f"PC2 ({100*pca.explained_variance_ratio_[1]:.1f}%)")
ax.axhline(0, c="grey", lw=.4); ax.axvline(0, c="grey", lw=.4)
ax.legend(frameon=False, fontsize=8, ncol=2); ax.set_title("PCA, 8,724 proteins (imputed)")
save(fig, "Fig6c_PCA")

# =============================================================== Fig 6d  heatmap
sig = res.index[res.ANOVA_sig]
x = qi.loc[sig, order]
z = x.sub(x.mean(axis=1), axis=0).div(x.std(axis=1), axis=0)
L = linkage(z.values, "ward", metric="euclidean")
K = 4
cl = fcluster(L, K, "maxclust")
# describe clusters from group-mean z profiles
gm = z.T.groupby(grp.loc[order].values).mean().T.groupby(cl).mean()[GROUPS]
desc = {}
for c, r in gm.iterrows():
    bmv = r[["BMV5", "BMV7"]].mean() - r[["CK5", "CK7"]].mean()
    ck_trend = r["CK7"] - r["CK3"]
    if abs(bmv) < 0.8:
        desc[c] = "Age-related (CK " + ("rises" if ck_trend > 0 else "declines") + " 3→7 d)"
    else:
        d = "Up" if bmv > 0 else "Down"
        desc[c] = f"{d} in BMV 5–7 d" + (" + rises with age" if (d == "Up" and ck_trend > 0.8) else "")
# rename clusters in dendrogram order (top -> bottom)
dn = dendrogram(L, no_plot=True)
row_order = dn["leaves"]
seen = []
for i in row_order:
    if cl[i] not in seen: seen.append(cl[i])
newid = {old: n + 1 for n, old in enumerate(seen)}
cl_new = np.array([newid[c] for c in cl])
cdesc = {newid[c]: desc[c] for c in desc}
csize = {k: int((cl_new == k).sum()) for k in cdesc}
clus = pd.DataFrame({"cluster": cl_new}, index=sig)
clus["cluster_label"] = clus.cluster.map(lambda k: f"C{k}: {cdesc[k]}")
CCOL = {1: "#7570b3", 2: "#1b9e77", 3: "#d95f02", 4: "#e7298a", 5: "#66a61e", 6: "#e6ab02"}

fig = plt.figure(figsize=(7.2, 8.5))
gs = gridspec.GridSpec(2, 4, width_ratios=[1.1, .25, 5, .25], height_ratios=[.35, 10], wspace=.03, hspace=.02)
axd = fig.add_subplot(gs[1, 0])
dendrogram(L, orientation="left", no_labels=True, ax=axd, color_threshold=0, above_threshold_color="k",
           link_color_func=lambda k: "k")
axd.invert_yaxis(); axd.axis("off")
axc = fig.add_subplot(gs[1, 1])
axc.imshow(cl_new[row_order][:, None], aspect="auto", cmap=ListedColormap([CCOL[k] for k in sorted(cdesc)]),
           interpolation="nearest", vmin=.5, vmax=len(cdesc) + .5)
axc.set_xticks([]); axc.set_yticks([])
# cluster labels at the middle of each block
pos = 0
for k in sorted(cdesc):
    n = csize[k]
    axc.text(-1.2, pos + n / 2, f"C{k}\n(n={n})", ha="right", va="center", fontsize=7.5, color=CCOL[k], fontweight="bold")
    pos += n
axh = fig.add_subplot(gs[1, 2])
im = axh.imshow(z.values[row_order], aspect="auto", cmap="RdBu_r", vmin=-2.2, vmax=2.2, interpolation="nearest")
axh.set_yticks([]); axh.set_xticks(range(len(order))); axh.set_xticklabels(order, rotation=90, fontsize=7)
for b in (3, 6, 9, 12, 15): axh.axvline(b - .5, c="w", lw=1)
axg = fig.add_subplot(gs[0, 2])
axg.imshow(np.array([[GROUPS.index(grp[s]) for s in order]]), aspect="auto", cmap=ListedColormap([GCOL[g] for g in GROUPS]))
axg.set_xticks([1 + 3 * i for i in range(6)]); axg.set_xticklabels(GROUPS, fontsize=8, fontweight="bold"); axg.xaxis.tick_top()
axg.set_yticks([])
axcb = fig.add_subplot(gs[1, 3]); cb = fig.colorbar(im, cax=axcb); cb.set_label("Row z-score (log2 intensity)")
axcb.set_position([axcb.get_position().x0 + .02, .45, .015, .2])
fig.suptitle(f"ANOVA-significant proteins (n = {len(sig)}; permutation FDR < 0.01, S0 = 0.5)", y=.97, fontsize=10)
leg = "\n".join(f"C{k} (n={csize[k]}): {cdesc[k]}" for k in sorted(cdesc))
fig.text(.13, .035, leg, fontsize=8, va="top")
save(fig, "Fig6d_heatmap_ANOVA_clusters")

# cluster mean profile over days (helps read 3-5-7 d trends)
fig, axs = plt.subplots(1, len(cdesc), figsize=(2.6 * len(cdesc), 2.6), sharey=True)
zl = z.copy(); zl["cluster"] = cl_new
for ax, k in zip(axs, sorted(cdesc)):
    zz = zl[zl.cluster == k].drop(columns="cluster")
    for trt, col in (("BMV", UP), ("CK", DOWN)):
        mean = [zz[[s for s in order if grp[s] == f"{trt}{d}"]].values.mean() for d in (3, 5, 7)]
        sd = [zz[[s for s in order if grp[s] == f"{trt}{d}"]].mean(axis=1).std() for d in (3, 5, 7)]
        ax.errorbar([3, 5, 7], mean, yerr=sd, color=col, marker="o", capsize=3, label=trt)
    ax.set_title(f"C{k} (n={csize[k]})\n{cdesc[k]}", fontsize=8, color=CCOL[k])
    ax.set_xticks([3, 5, 7]); ax.set_xlabel("Day")
axs[0].set_ylabel("Mean z-score (± SD across proteins)"); axs[0].legend(frameon=False)
save(fig, "Fig6d_cluster_profiles")

# =============================================================== Venn diagrams (DEPs per day)
sets = {}
for d in (3, 5, 7):
    sets[f"up_D{d}"] = set(res.index[res[f"D{d}_DEP"] == "up"])
    sets[f"down_D{d}"] = set(res.index[res[f"D{d}_DEP"] == "down"])
fig, axs = plt.subplots(1, 2, figsize=(9, 4.2))
for ax, dirn, col in ((axs[0], "up", UP), (axs[1], "down", DOWN)):
    v = venn3([sets[f"{dirn}_D3"], sets[f"{dirn}_D5"], sets[f"{dirn}_D7"]],
              set_labels=("Day 3", "Day 5", "Day 7"), set_colors=(col, col, col), alpha=.35, ax=ax,
              layout_algorithm=DefaultLayoutAlgorithm(fixed_subset_sizes=(1, 1, 1, 1, 1, 1, 1)))
    for t in v.subset_labels:
        if t: t.set_fontsize(9)
    ax.set_title(f"{'Up' if dirn=='up' else 'Down'}-regulated in BMV vs CK\n(moderated t, BH < 0.05, |log2FC| ≥ 1)")
save(fig, "Venn_up_down_D3_D5_D7")

# Venn membership table
memb = pd.DataFrame(index=res.index)
for d in (3, 5, 7): memb[f"D{d}"] = res[f"D{d}_DEP"]
def region(row, dirn):
    days = [d for d in (3, 5, 7) if row[f"D{d}"] == dirn]
    return "+".join(f"D{d}" for d in days) if days else ""
memb["up_region"] = memb.apply(region, axis=1, dirn="up")
memb["down_region"] = memb.apply(region, axis=1, dirn="down")
sets["up_all3days"] = set(memb.index[memb.up_region == "D3+D5+D7"])
sets["down_all3days"] = set(memb.index[memb.down_region == "D3+D5+D7"])
sets["up_D5+D7_only"] = set(memb.index[memb.up_region == "D5+D7"])
sets["down_D5+D7_only"] = set(memb.index[memb.down_region == "D5+D7"])
sets["up_D3_only"] = set(memb.index[memb.up_region == "D3"])

# =============================================================== Fig 6i volcano
fig, axs = plt.subplots(1, 3, figsize=(13, 4.3), sharey=False)
for ax, d in zip(axs, (3, 5, 7)):
    fc = res[f"D{d}_log2FC_BMVvsCK"]; p = res[f"D{d}_modT_p"]; lab = res[f"D{d}_DEP"]
    y = -np.log10(p)
    ax.scatter(fc[lab == "ns"], y[lab == "ns"], s=3, c="lightgrey", rasterized=True)
    ax.scatter(fc[lab == "up"], y[lab == "up"], s=4, c=UP, rasterized=True, label=f"up ({(lab=='up').sum()})")
    ax.scatter(fc[lab == "down"], y[lab == "down"], s=4, c=DOWN, rasterized=True, label=f"down ({(lab=='down').sum()})")
    ax.axvline(1, ls="--", c="k", lw=.5); ax.axvline(-1, ls="--", c="k", lw=.5)
    sigp = p[res[f"D{d}_modT_BH"] < .05]
    if len(sigp): ax.axhline(-np.log10(sigp.max()), ls="--", c="k", lw=.5)
    # label top 6 up and top 6 down by p (only annotated ones)
    for dirn in ("up", "down"):
        idx = res.index[(lab == dirn) & (res.Label != "")]
        top = p.loc[idx].nsmallest(4).index
        for t in top:
            ax.annotate(res.loc[t, "Label"][:16], (fc[t], y[t]), fontsize=6.5, xytext=(4, -9 if dirn == "down" else 3), textcoords="offset points", arrowprops=dict(arrowstyle="-", lw=.3))
    ax.set_title(f"Day {d}: BMV{d} vs CK{d}"); ax.set_xlabel("log2 fold change (BMV / CK)"); ax.set_ylabel("-log10 p (moderated t)")
    ax.legend(frameon=False, fontsize=8, loc="upper left")
save(fig, "Fig6i_volcano_D3_D5_D7")

# =============================================================== GO enrichment (Fig 6e-f)
# GO (BP / CC / MF) and KEGG are tested separately; each uses its own background =
# quantified proteins (8,724) that carry >=1 annotation in that ontology / database.
p2kegg = pd.read_csv(f"{R}/02_protein2KEGG.tsv", sep="\t")
p2all = pd.concat([p2go, p2kegg], ignore_index=True)
p2all = p2all[p2all.ProteinGroup.isin(res.index)]
ONTOLOGIES = ["biological_process", "cellular_component", "molecular_function", "KEGG"]
ONT_SHORT = {"biological_process": "BP", "cellular_component": "CC", "molecular_function": "MF", "KEGG": "KEGG"}
BG = {ns: set(p2all.loc[p2all.ns == ns, "ProteinGroup"]) for ns in ONTOLOGIES}
TERMS = {ns: p2all[p2all.ns == ns].groupby("GO")["ProteinGroup"].apply(set).to_dict() for ns in ONTOLOGIES}
term_name = p2all.drop_duplicates("GO").set_index("GO")["name"].to_dict()
NBG = len(BG["biological_process"] | BG["cellular_component"] | BG["molecular_function"])
print("Enrichment backgrounds:", {ONT_SHORT[k]: len(v) for k, v in BG.items()})
def enrich(query, name, min_size=5, max_size=1000):
    out = []
    for ns in ONTOLOGIES:
        bg = BG[ns]; q = set(query) & bg; n = len(q); N = len(bg)
        if n == 0: continue
        for t, mem in TERMS[ns].items():
            M = len(mem)
            if M < min_size or M > max_size: continue
            k = len(q & mem)
            if k < 2: continue
            p = stats.hypergeom.sf(k - 1, N, M, n)
            out.append((t, term_name[t], ns, k, n, M, N, (k / n) / (M / N), p,
                        ";".join(res.loc[sorted(q & mem), "Label"].astype(str).head(40))))
    df = pd.DataFrame(out, columns=["ID", "Term", "Ontology", "k_in_set", "set_size_annotated", "term_size_bg",
                                    "bg_size", "FoldEnrichment", "p", "Proteins(first40)"])
    df["FDR_BH"] = np.nan
    for ns in df.Ontology.unique():          # BH within each ontology, within each set
        m = df.Ontology == ns
        df.loc[m, "FDR_BH"] = stats.false_discovery_control(df.loc[m, "p"].values)
    df.insert(0, "Set", name)
    return df.sort_values(["Ontology", "p"])

go_sets = {f"C{k}_{cdesc[k]}": set(clus.index[clus.cluster == k]) for k in sorted(cdesc)}
go_sets["Heatmap_UP_all(BMV5-7)"] = set(clus.index[clus.cluster_label.str.contains("Up in BMV")])
go_sets["Heatmap_DOWN_all(BMV5-7)"] = set(clus.index[clus.cluster_label.str.contains("Down in BMV")])
for s in ["up_D3", "up_D5", "up_D7", "down_D3", "down_D5", "down_D7", "up_all3days", "down_all3days",
          "up_D5+D7_only", "down_D5+D7_only", "up_D3_only"]:
    go_sets[s] = sets[s]
enr = pd.concat([enrich(v, k) for k, v in go_sets.items()], ignore_index=True)
for c in ["k_in_set", "set_size_annotated", "term_size_bg", "bg_size", "FoldEnrichment", "p", "FDR_BH"]:
    enr[c] = pd.to_numeric(enr[c])
enr[enr.Ontology != "KEGG"].to_csv(f"{R}/03_GO_enrichment_all_sets.tsv", sep="\t", index=False)
enr[enr.Ontology == "KEGG"].to_csv(f"{R}/03_KEGG_enrichment_all_sets.tsv", sep="\t", index=False)

def go_dotplot(set_names, ontology, fname, title, top=10):
    blocks = []
    for s in set_names:
        e = enr[(enr.Set == s) & (enr.Ontology == ontology) & (enr.FDR_BH < 0.05)].nsmallest(top, "p")
        blocks.append((s, e))
    blocks = [(s, e) for s, e in blocks if len(e)]
    if not blocks: print("no significant terms for", fname); return
    nrow = sum(len(e) for _, e in blocks)
    fig, ax = plt.subplots(figsize=(7.5, .26 * nrow + 1.2))
    yt, yl, y = [], [], 0
    sc = None
    for s, e in blocks:
        for _, r in e.iloc[::-1].iterrows():
            sc = ax.scatter(r.FoldEnrichment, y, s=12 + 4 * min(r.k_in_set, 80), c=-np.log10(r.FDR_BH), cmap="viridis",
                            vmin=1.3, vmax=max(6, -np.log10(enr.FDR_BH.min() + 1e-300) if False else 10), edgecolor="k", lw=.3)
            yt.append(y); yl.append(r.Term[:55]); y += 1
        ax.axhline(y - .5, c="grey", lw=.4)
        ax.text(ax.get_xlim()[1] if False else 1.0, y - 1, "", fontsize=7)
        yl[-1] = yl[-1]
        ax.annotate(s, xy=(1.01, y - len(e) / 2 - .5), xycoords=("axes fraction", "data"), fontsize=8, va="center",
                    fontweight="bold")
    ax.set_yticks(yt); ax.set_yticklabels(yl, fontsize=7.5); ax.set_xlabel("Fold enrichment"); ax.set_ylim(-.7, y - .3)
    cb = fig.colorbar(sc, ax=ax, pad=.32, shrink=.5); cb.set_label("-log10 FDR")
    ax.set_title(title, fontsize=9)
    save(fig, fname)

import os
os.makedirs(f"{F}/enrichment", exist_ok=True)
cl_names = [f"C{k}_{cdesc[k]}" for k in sorted(cdesc)]
SET_GROUPS = {
    "heatmap_clusters": (cl_names, "heatmap clusters"),
    "up_per_day": (["up_D3", "up_D5", "up_D7"], "up-regulated in BMV vs CK"),
    "down_per_day": (["down_D3", "down_D5", "down_D7"], "down-regulated in BMV vs CK"),
    "Venn_regions": (["up_all3days", "up_D5+D7_only", "up_D3_only", "down_all3days", "down_D5+D7_only"], "Venn regions"),
}
ONT_TITLE = {"BP": "GO Biological Process", "CC": "GO Cellular Component", "MF": "GO Molecular Function", "KEGG": "KEGG pathway"}
for ns in ONTOLOGIES:
    sh = ONT_SHORT[ns]
    for gname, (snames, gtitle) in SET_GROUPS.items():
        prefix = "Fig6ef_" if gname == "heatmap_clusters" else ""
        go_dotplot(snames, ns, f"enrichment/{prefix}{sh}_{gname}", f"{ONT_TITLE[sh]} — {gtitle} (top 10, FDR < 0.05)")

# =============================================================== Fig 6g-h representative proteins
MARKERS = [  # (display name, regex on Arabidopsis name / description / label)
    ("PR1 (pathogenesis-related 1)", r"\bPR1\b|PR-1|pathogenesis-related protein 1|PRB1"),
    ("Chitinase (PR3/PR4)", r"[Cc]hitinase|CHI-B|\bHCHIB\b|\bPR4\b|HEL\b"),
    ("β-1,3-glucanase (PR2)", r"BGL2|PR2\b|[Gg]lucan endo-1,3-beta"),
    ("Thaumatin / PR5", r"[Tt]haumatin|\bPR5\b|ATLP"),
    ("Allene oxide synthase (AOS/CYP74A)", r"\bAOS\b|CYP74A|[Aa]llene oxide synthase"),
    ("Lipoxygenase (LOX)", r"\bLOX\d|[Ll]ipoxygenase"),
    ("Syntaxin PEN1/SYP121-122", r"SYP12[12]|PEN1"),
    ("Chlorophyll a/b-binding (LHCB)", r"LHCB|[Cc]hlorophyll a-b binding"),
]
text = (res.Arabidopsis_name.astype(str) + " | " + res.Description.astype(str) + " | " + res.MorexV3_description.astype(str))
chosen = []
for nm, pat in MARKERS:
    m = text.str.contains(pat, regex=True) & res.ANOVA_sig
    if m.any():
        best = res.loc[m, "ANOVA_p"].idxmin()
        chosen.append((nm, best))
fig, axs = plt.subplots(2, 4, figsize=(12, 5.6)); axs = axs.ravel()
for ax, (nm, pg) in zip(axs, chosen):
    for trt, col, off in (("BMV", UP, -.15), ("CK", DOWN, .15)):
        means = []
        for d in (3, 5, 7):
            ss = [s for s in order if grp[s] == f"{trt}{d}"]
            v = qi.loc[pg, ss].values
            ax.scatter([d + off] * len(v), v, s=14, color=col, alpha=.7, edgecolor="none")
            means.append(v.mean())
        ax.plot(np.array([3, 5, 7]) + off, means, color=col, marker="_", ms=12, lw=1.5, label=trt)
    stars = " ".join(f"D{d}:{'*' if res.loc[pg, f'D{d}_DEP']!='ns' else 'ns'}" for d in (3, 5, 7))
    ax.set_title(f"{nm}\n{res.loc[pg,'Label'][:22]} [{pg.split(';')[0]}]\n{stars}", fontsize=7.5)
    ax.set_xticks([3, 5, 7]); ax.set_xlabel("Day"); ax.set_ylabel("log2 intensity")
for ax in axs[len(chosen):]: ax.axis("off")
axs[0].legend(frameon=False, fontsize=7)
fig.suptitle("Representative defence / photosynthesis proteins (* = DEP BMV vs CK: BH < 0.05, |log2FC| ≥ 1)", fontsize=9)
fig.tight_layout()
save(fig, "Fig6gh_representative_proteins")
pd.DataFrame(chosen, columns=["marker", "ProteinGroup"]).to_csv(f"{R}/03_representative_proteins.tsv", sep="\t", index=False)

# =============================================================== Excel summary
cols_out = ["Label", "Genes", "Description", "MorexV3_gene", "MorexV3_description", "Arabidopsis_ortholog", "Arabidopsis_name",
            "NrPeptides", "ANOVA_p", "ANOVA_permFDR", "ANOVA_sig"] + \
           [f"mean_{g}" for g in GROUPS] + [f"nValid_{g}" for g in GROUPS] + \
           [c for d in (3, 5, 7) for c in (f"D{d}_log2FC_BMVvsCK", f"D{d}_modT_p", f"D{d}_modT_BH", f"D{d}_DEP", f"D{d}_permFDR")] + \
           ["GO_BP_direct"]
full = res[cols_out].join(clus).join(memb[["up_region", "down_region"]])
with pd.ExcelWriter(f"{R}/Barley_BMV_proteomics_results.xlsx") as xw:
    readme = pd.DataFrame({"Item": [
        "Data", "Filtering", "Imputation", "ANOVA / heatmap", "DEP (Venn, volcano)", "Annotation", "GO enrichment", "Sheets"],
        "Description": [
        "Spectronaut PG.Quantity (Proteins_all), 18 runs, log2; CK7 rep4/rep5/rep11 = same sample (rep4)",
        ">=2 valid values in >=1 group (9,936) and >=2 peptides (8,724) - identical to slides",
        "Perseus-style normal distribution, width 0.3, downshift 1.8 (per sample), seed 2026",
        "6-group SAM-style ANOVA, S0 = 0.5, permutation FDR < 0.01 (250 perms) -> z-score, Ward clustering, k = 4",
        "limma-style moderated t (6-group model, empirical Bayes), BMV vs CK per day; BH < 0.05 and |log2FC| >= 1",
        "UniProt -> MorexV3 gene (Ensembl Plants hvulgare_eg_gene) -> GO (propagated) and Arabidopsis orthologs",
        "GO BP/CC/MF and KEGG (organism hvg; overview maps 011xx/012xx excluded) tested separately: hypergeometric test, "
        "background = quantified proteins with >=1 annotation in that ontology (BP %d, CC %d, MF %d, KEGG %d); BH per ontology; term size 5-1000"
        % tuple(len(BG[o]) for o in ONTOLOGIES),
        "All_proteins, Heatmap_clusters, DEP_D3/D5/D7, Venn_regions, GO_BP/GO_CC/GO_MF/KEGG (FDR<0.05), Enrichment_all (incl. non-significant)"]})
    readme.to_excel(xw, sheet_name="README", index=False)
    full.sort_values("ANOVA_p").to_excel(xw, sheet_name="All_proteins")
    full.loc[sig].sort_values(["cluster", "ANOVA_p"]).to_excel(xw, sheet_name="Heatmap_clusters")
    for d in (3, 5, 7):
        full[full[f"D{d}_DEP"] != "ns"].sort_values(f"D{d}_log2FC_BMVvsCK", ascending=False).to_excel(xw, sheet_name=f"DEP_D{d}")
    vr = full[(full.up_region != "") | (full.down_region != "")][["Label", "Description", "up_region", "down_region",
                                                                 "D3_log2FC_BMVvsCK", "D5_log2FC_BMVvsCK", "D7_log2FC_BMVvsCK"]]
    vr.sort_values(["up_region", "down_region"]).to_excel(xw, sheet_name="Venn_regions")
    for ns in ONTOLOGIES:
        sh = ONT_SHORT[ns]
        enr[(enr.Ontology == ns) & (enr.FDR_BH < 0.05)].to_excel(
            xw, sheet_name=("GO_" + sh if sh != "KEGG" else "KEGG") + "_FDR0.05", index=False)
    enr.to_excel(xw, sheet_name="Enrichment_all", index=False)

# ------------------------------------------------ console summary
print("Heatmap clusters:"); [print(f"  C{k} n={csize[k]}: {cdesc[k]}") for k in sorted(cdesc)]
print("Venn sizes:", {k: len(v) for k, v in sets.items()})
print("Representative proteins:", chosen)
print("Significant terms (FDR < 0.05) per set and ontology:")
print(enr[enr.FDR_BH < .05].assign(O=lambda d: d.Ontology.map(ONT_SHORT)).groupby(["Set", "O"]).size()
      .unstack(fill_value=0)[["BP", "CC", "MF", "KEGG"]].to_string())
