"""
Step 2: functional annotation with MorexV3 (Ensembl Plants, dataset hvulgare_eg_gene)

UniProt accession(s) of each protein group -> MorexV3 gene ID(s) -> GO terms (+ all parent terms, go-basic.obo)
                                                                -> Arabidopsis ortholog (ID + name)
Output: results/02_protein_annotation.tsv, results/02_protein2GO_propagated.tsv
"""
import sys
from pathlib import Path
BASE = str(Path(__file__).resolve().parents[1])   # repository root (folder that contains scripts/)
sys.path.insert(0, f"{BASE}/pylib")
import pandas as pd, numpy as np
from collections import defaultdict

A = f"{BASE}/annotation"
res = pd.read_csv(f"{BASE}/results/01_stats_all_proteins.tsv", sep="\t", index_col=0)

# ---- UniProt -> MorexV3 gene
tr = pd.read_csv(f"{A}/morex_trembl.tsv", sep="\t").dropna(); tr.columns = ["gene", "acc"]
sp = pd.read_csv(f"{A}/morex_swissprot.tsv", sep="\t").dropna(); sp.columns = ["gene", "acc"]
acc2gene = pd.concat([tr, sp]).groupby("acc")["gene"].apply(lambda x: sorted(set(x))).to_dict()

# ---- gene -> GO (direct)
go = pd.read_csv(f"{A}/morex_go.tsv", sep="\t").dropna(subset=["GO term accession"])
go.columns = ["gene", "go", "name", "ns"]
gene2go = go.groupby("gene")["go"].apply(set).to_dict()

# ---- gene -> Arabidopsis ortholog
at = pd.read_csv(f"{A}/morex_athal.tsv", sep="\t")
at.columns = ["gene", "desc", "at_id", "at_name", "at_type"]
gene_desc = at.dropna(subset=["desc"]).groupby("gene")["desc"].first().to_dict()
at = at.dropna(subset=["at_id"])
gene2at = at.groupby("gene").apply(lambda d: list(zip(d.at_id, d.at_name.fillna(""), d.at_type))).to_dict()

# ---- GO ontology (is_a + part_of) for propagation
terms, parents = {}, defaultdict(set)
cur = None
with open(f"{A}/go-basic.obo") as fh:
    for line in fh:
        line = line.strip()
        if line == "[Term]":
            cur = {}
        elif line.startswith("[") and line.endswith("]"):
            cur = None
        elif cur is not None and line.startswith("id: GO:"):
            cur["id"] = line[4:]
        elif cur is not None and line.startswith("name: "):
            cur["name"] = line[6:]
        elif cur is not None and line.startswith("namespace: "):
            cur["ns"] = line[11:]; terms[cur["id"]] = cur
        elif cur is not None and line.startswith("is_a: "):
            parents[cur["id"]].add(line[6:16])
        elif cur is not None and line.startswith("relationship: part_of "):
            parents[cur["id"]].add(line[22:32])
        elif cur is not None and line == "is_obsolete: true":
            cur["obsolete"] = True
anc_cache = {}
def ancestors(t):
    if t in anc_cache: return anc_cache[t]
    out = {t}
    for p in parents.get(t, ()):
        out |= ancestors(p)
    anc_cache[t] = out
    return out
ROOTS = {"GO:0008150", "GO:0003674", "GO:0005575"}

# ---- annotate each protein group
rows, p2go = [], []
for pg, r in res.iterrows():
    accs = [a for a in str(r["Accessions"]).split(";") if a and a != "nan"]
    genes = sorted({g for a in accs for g in acc2gene.get(a, [])})
    gos = set()
    for g in genes:
        for t in gene2go.get(g, ()):
            if t in terms:
                gos |= ancestors(t)
    gos -= ROOTS
    ats = [x for g in genes for x in gene2at.get(g, [])]
    at_ids = sorted({x[0] for x in ats}); at_names = sorted({x[1] for x in ats if x[1]})
    direct_bp = sorted({terms[t]["name"] for g in genes for t in gene2go.get(g, ())
                        if t in terms and terms[t]["ns"] == "biological_process"})
    rows.append(dict(ProteinGroup=pg, MorexV3_gene=";".join(genes),
                     MorexV3_description=";".join(sorted({gene_desc[g] for g in genes if g in gene_desc})),
                     Arabidopsis_ortholog=";".join(at_ids), Arabidopsis_name=";".join(at_names),
                     n_GO_propagated=len(gos), GO_BP_direct="; ".join(direct_bp)))
    for t in gos:
        p2go.append((pg, t))

ann = pd.DataFrame(rows).set_index("ProteinGroup")
# readable label for plots: Arabidopsis name > barley gene symbol > description
def label(pg):
    a = ann.loc[pg]
    if a.Arabidopsis_name: return a.Arabidopsis_name.split(";")[0]
    g = str(res.loc[pg, "Genes"])
    if g not in ("nan", "") and not g.startswith(";"): return g.split(";")[0]
    return str(res.loc[pg, "Description"]).split(";")[0][:30]
ann["Label"] = [label(pg) for pg in ann.index]
ann.to_csv(f"{BASE}/results/02_protein_annotation.tsv", sep="\t")
p2 = pd.DataFrame(p2go, columns=["ProteinGroup", "GO"])
p2["name"] = p2.GO.map(lambda t: terms[t]["name"]); p2["ns"] = p2.GO.map(lambda t: terms[t]["ns"])
p2.to_csv(f"{BASE}/results/02_protein2GO_propagated.tsv", sep="\t", index=False)

n = len(ann)
print(f"Protein groups: {n}")
print(f"  mapped to MorexV3 gene : {(ann.MorexV3_gene!='').sum()} ({100*(ann.MorexV3_gene!='').mean():.1f}%)")
print(f"  with >=1 GO term       : {(ann.n_GO_propagated>0).sum()} ({100*(ann.n_GO_propagated>0).mean():.1f}%)")
print(f"  with Arabidopsis ortholog: {(ann.Arabidopsis_ortholog!='').sum()} ({100*(ann.Arabidopsis_ortholog!='').mean():.1f}%)")
print(f"  GO annotations (propagated): {len(p2)}; unique terms: {p2.GO.nunique()}")

# =============================================================== KEGG pathways (organism code hvg = Hordeum vulgare)
# Files from KEGG REST: conv/uniprot/hvg, link/pathway/hvg, list/pathway/hvg (downloaded 2026-11-30).
# Protein group -> KEGG gene via (1) its UniProt accessions and (2) its NCBI LOC gene IDs (PG.Genes column).
# Global/overview maps (hvg011xx, hvg012xx, e.g. 'Metabolic pathways') are excluded as too broad.
ku = pd.read_csv(f"{A}/kegg_hvg_uniprot.tsv", sep="\t", header=None, names=["kegg", "up"])
ku["up"] = ku.up.str.replace("up:", "", regex=False)
up2kegg = ku.groupby("up")["kegg"].apply(set).to_dict()
kp = pd.read_csv(f"{A}/kegg_hvg_gene2pathway.tsv", sep="\t", header=None, names=["kegg", "path"])
kp["path"] = kp.path.str.replace("path:", "", regex=False)
kp = kp[~kp.path.str.match(r"hvg01[12]\d\d")]
kegg2path = kp.groupby("kegg")["path"].apply(set).to_dict()
pn = pd.read_csv(f"{A}/kegg_hvg_pathways.tsv", sep="\t", header=None, names=["path", "name"])
pn["name"] = pn.name.str.replace(r" - Hordeum vulgare.*$", "", regex=True)
pname = pn.set_index("path")["name"].to_dict()

krows = []
for pg, r in res.iterrows():
    accs = [a for a in str(r["Accessions"]).split(";") if a and a != "nan"]
    kg = {k for a in accs for k in up2kegg.get(a, ())}
    for g in str(r["Genes"]).split(";"):
        if g.startswith("LOC"):
            kg.add("hvg:" + g[3:])
    for p in {p for k in kg for p in kegg2path.get(k, ())}:
        krows.append((pg, p, pname.get(p, p), "KEGG"))
kk = pd.DataFrame(krows, columns=["ProteinGroup", "GO", "name", "ns"])   # same layout as the GO table
kk.to_csv(f"{BASE}/results/02_protein2KEGG.tsv", sep="\t", index=False)
kpath_str = kk.groupby("ProteinGroup")["name"].apply(lambda x: "; ".join(sorted(x)))
ann["KEGG_pathways"] = ann.index.map(kpath_str).fillna("")
ann.to_csv(f"{BASE}/results/02_protein_annotation.tsv", sep="\t")
print(f"  with >=1 KEGG pathway  : {kk.ProteinGroup.nunique()} ({100*kk.ProteinGroup.nunique()/n:.1f}%); pathways: {kk.GO.nunique()}")
