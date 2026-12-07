# Barley leaf proteome response to Brome mosaic virus (BMV) over 3, 5 and 7 days

Analysis of a DIA (data-independent acquisition) proteomics dataset from barley leaves infected with Brome mosaic virus (BMV) or mock-inoculated (CK), sampled at 3, 5 and 7 days.
The analysis follows **Figure 6c–i of Adekanye et al. 2026** (*Plant Physiology* 202: kiag557, "in-cell proteomics"):
PCA, an ANOVA heatmap with clusters, GO enrichment of the clusters, representative proteins and volcano plots.
It adds per-day Venn diagrams (in the style of Ahlawat et al. 2024, *Vegetable Research* 4: e010) and GO BP/CC/MF and KEGG enrichment based on the **MorexV3** barley genome annotation.

<p align="center"><img src="figures/Fig6d_heatmap_ANOVA_clusters.png" width="480"></p>

---

## 1. Experimental design

| | Day 3 | Day 5 | Day 7 |
|---|---|---|---|
| **BMV** (virus-inoculated) | BMV3 (rep1, 2, 3) | BMV5 (rep1, 3, 4) | BMV7 (rep1, 3, 4) |
| **CK** (mock) | CK3 (rep1, 2, 3) | CK5 (rep1, 3, 4) | CK7 (rep1, 3, 4) |

There are 18 LC-MS runs, processed in Spectronaut. The third CK7 sample is named rep4, rep5 or rep11 in different places of the input file. These are the same sample, and all are relabelled **rep4**.

## 2. Repository layout

```
.
├── run_all.sh                     # runs steps 0-3 in order
├── requirements.txt               # Python packages and versions
├── scripts/
│   ├── 00_download_annotation.sh  # step 0: MorexV3 / GO / KEGG annotation tables
│   ├── 01_prepare_and_stats.py    # step 1: tidy, filter, log2, impute, ANOVA + BMV-vs-CK tests
│   ├── 02_annotate_MorexV3.py     # step 2: protein -> MorexV3 gene -> GO, Arabidopsis ortholog, KEGG
│   └── 03_figures_and_GO.py       # step 3: all figures, Venn diagrams, GO/KEGG enrichment, Excel summary
├── annotation/                    # downloaded public annotation (go-basic.obo is re-downloaded, not committed)
├── results/                       # tables (.tsv), logs and the Excel summary workbook
└── figures/                       # PDF + PNG of every figure; figures/enrichment/ = GO and KEGG dot plots
```

## 3. Input data

| File | Where | Used by | Content |
|---|---|---|---|
| `VT_Barley_proteomics_summary_20260522.xlsx` | **not in this repository** (unpublished lab data). By default it is expected in the folder *above* this repository; or give its path on the command line | step 1 | Spectronaut export. Only sheet `Proteins_all` is used: 10,013 protein groups × 18 runs, columns `*.PG.Quantity` (protein intensity) and `*.PG.NrOfStrippedSequencesIdentified` (peptides), plus protein IDs, genes and descriptions |
| `annotation/morex_trembl.tsv`, `morex_swissprot.tsv` | Ensembl Plants BioMart, dataset `hvulgare_eg_gene` (MorexV3), downloaded 2026-11-24 | step 2 | UniProt accession ↔ MorexV3 gene ID |
| `annotation/morex_go.tsv` | same | step 2 | MorexV3 gene ↔ GO term (ID, name, domain) |
| `annotation/morex_athal.tsv` | same | step 2 | MorexV3 gene ↔ Arabidopsis ortholog (AGI and gene name) |
| `annotation/go-basic.obo` | geneontology.org (downloaded by step 0) | step 2 | GO hierarchy, used to propagate terms to parent terms |
| `annotation/kegg_hvg_*.tsv` | KEGG REST, organism `hvg` (barley), downloaded 2026-11-30 | step 2 | UniProt ↔ KEGG gene, KEGG gene ↔ pathway, pathway names |

## 4. How to run

```bash
git clone https://github.com/gaoyuwen631/Barley_BMV_proteomics.git
cd Barley_BMV_proteomics
pip install -r requirements.txt            # Python >= 3.10

# put the input Excel next to the repository folder, or give its path:
bash run_all.sh                            # or: bash run_all.sh /path/to/VT_Barley_proteomics_summary_20260522.xlsx
```

`run_all.sh` takes about 3–5 minutes. To run the steps one at a time:

```bash
bash   scripts/00_download_annotation.sh                 # add --force to re-download (databases change over time)
python scripts/01_prepare_and_stats.py [input.xlsx]  | tee results/01_log.txt
python scripts/02_annotate_MorexV3.py               | tee results/02_log.txt
python scripts/03_figures_and_GO.py                 | tee results/03_log.txt
```

Each step reads only the outputs of earlier steps, so you can rerun from any step. For example, after changing a plot, run step 3 only. Random steps (imputation, permutations) use a fixed seed (2026), so reruns give identical results.

*On Virginia Tech ARC (where this was run):* `PYTHON=/home/yuwen66/envs/rootscope-a100/bin/python bash run_all.sh`. The extra packages are installed in `pylib/` (not committed); the scripts add that folder to the Python path automatically.

---

## 5. Pipeline: what each step does, its inputs and outputs

### Step 0: `scripts/00_download_annotation.sh`
* **Input:** none (internet access)
* **Command:** `bash scripts/00_download_annotation.sh`
* **Output:** `annotation/*.tsv`, `annotation/go-basic.obo` (existing files are kept unless `--force` is given)

### Step 1: `scripts/01_prepare_and_stats.py`: filtering, imputation, statistics
* **Input:** `VT_Barley_proteomics_summary_20260522.xlsx` (sheet `Proteins_all`)
* **Command:** `python scripts/01_prepare_and_stats.py [input.xlsx]`
* **What it does**
  1. Reads `PG.Quantity` for the 18 runs, builds the sample table, applies log2.
  2. **Filter 1:** ≥2 valid values in at least one group → 9,936 proteins. **Filter 2:** ≥2 peptides → **8,724 proteins** (both counts are identical to the original summary slides).
  3. **Imputation (Perseus default):** missing values (6.5%) are replaced by random draws from a normal distribution 1.8 SD below each sample's mean, with width 0.3 SD.
  4. **6-group ANOVA (Fig. 6d):** SAM-style statistic with S0 = 0.5, permutation FDR (250 label permutations), significant at FDR < 0.01 → **2,608 proteins**.
  5. **BMV vs CK at each day:** (a) the paper's permutation t-test (S0 = 0.1, FDR < 0.05) and (b) a **limma-style moderated t-test** (one model with 6 group means, empirical-Bayes variance shrinkage, Benjamini–Hochberg (BH) FDR). **DEP** (differentially expressed protein) = BH < 0.05 and |log2FC| ≥ 1. With only 3 replicates, (a) finds no day-3 proteins, so (b) is used for the Venn diagrams, volcano plots and per-day enrichment.
* **Output** (`results/`)

| File | Content |
|---|---|
| `01_sample_metadata.tsv` | sample, group, treatment, day |
| `01_log2_filtered_noImpute.tsv` | log2 intensities, 8,724 proteins × 18 samples, missing = NaN |
| `01_log2_filtered_imputed.tsv` | same after imputation (used for all statistics and plots) |
| `01_imputed_mask.tsv` | TRUE where a value was imputed |
| `01_stats_all_proteins.tsv` | per protein: ANOVA statistic, p, permutation FDR, `ANOVA_sig`; group means and number of valid values; for each day (`D3_`, `D5_`, `D7_`): `log2FC_BMVvsCK`, `t_p`, `BH`, `permFDR`, `sig`, `direction` (paper's test), `modT_p`, `modT_BH`, **`DEP`** (up / down / ns) |
| `01_log.txt` | console summary (protein counts, numbers of significant proteins) |

### Step 2: `scripts/02_annotate_MorexV3.py`: functional annotation
* **Input:** `results/01_stats_all_proteins.tsv`, `annotation/*`
* **Command:** `python scripts/02_annotate_MorexV3.py`
* **What it does:** maps each protein group's UniProt accessions to **MorexV3 gene IDs**, then to GO terms (propagated to all parent terms with `go-basic.obo`) and Arabidopsis orthologs. KEGG pathways come from UniProt and NCBI LOC IDs. Overview maps such as "Metabolic pathways" (hvg011xx/012xx) are excluded.
  Coverage: MorexV3 gene 88.8%, GO 79.6%, Arabidopsis ortholog 68.5%, KEGG 32.4% of 8,724 proteins.
* **Output** (`results/`)

| File | Content |
|---|---|
| `02_protein_annotation.tsv` | per protein: `MorexV3_gene`, `MorexV3_description`, `Arabidopsis_ortholog`, `Arabidopsis_name`, number of GO terms, direct GO BP names, `KEGG_pathways`, and `Label` (readable name used in plots) |
| `02_protein2GO_propagated.tsv` | long table protein – GO ID – term name – ontology (BP / CC / MF) |
| `02_protein2KEGG.tsv` | long table protein – KEGG pathway ID – pathway name |
| `02_log.txt` | annotation coverage |

### Step 3: `scripts/03_figures_and_GO.py`: figures, Venn diagrams, enrichment, Excel summary
* **Input:** `results/01_log2_filtered_imputed.tsv`, `01_stats_all_proteins.tsv`, `01_sample_metadata.tsv`, `02_protein_annotation.tsv`, `02_protein2GO_propagated.tsv`, `02_protein2KEGG.tsv`
* **Command:** `python scripts/03_figures_and_GO.py`
* **Output:** all files in `figures/` (section 6) and the tables below

| File | Content |
|---|---|
| `results/Barley_BMV_proteomics_results.xlsx` | **summary workbook**: `README` (methods), `All_proteins` (statistics + annotation + heatmap cluster + Venn region), `Heatmap_clusters`, `DEP_D3`, `DEP_D5`, `DEP_D7`, `Venn_regions`, `GO_BP_FDR0.05`, `GO_CC_FDR0.05`, `GO_MF_FDR0.05`, `KEGG_FDR0.05`, `Enrichment_all` |
| `results/03_GO_enrichment_all_sets.tsv` | GO BP/CC/MF enrichment for every protein set (incl. non-significant terms) |
| `results/03_KEGG_enrichment_all_sets.tsv` | KEGG enrichment for every protein set |
| `results/03_representative_proteins.tsv` | proteins shown in Fig. 6g–h |
| `results/03_log.txt` | cluster sizes, Venn set sizes, number of significant terms per set |

Enrichment columns: `Set`, `ID`, `Term`, `Ontology`, `k_in_set` (proteins of the set in the term), `set_size_annotated`, `term_size_bg`, `bg_size`, `FoldEnrichment`, `p`, `FDR_BH`, `Proteins(first40)`.

---

## 6. Figure guide

All figures are made by `scripts/03_figures_and_GO.py` (the section in the script is named after the figure), saved as PDF (vector) and PNG (200 dpi).

| Figure file (`figures/`) | Paper panel | Input data | Method / thresholds |
|---|---|---|---|
| `Fig6c_PCA` | 6c | imputed log2 matrix, 8,724 proteins | PCA on mean-centred data; PC1 59%, PC2 16% |
| `Fig6d_heatmap_ANOVA_clusters` | **6d** | 2,608 ANOVA-significant proteins | row z-score; Ward hierarchical clustering (Euclidean), cut into 4 clusters; columns ordered by group |
| `Fig6d_cluster_profiles` | (supports 6d) | same | mean z-score of each cluster over day 3/5/7, BMV vs CK |
| `Venn_up_down_D3_D5_D7` | (Ahlawat 2024 Fig. 1) | `D3/D5/D7_DEP` | overlap of up- and down-regulated DEPs between days |
| `Fig6i_volcano_D3_D5_D7` | 6i | moderated t results | log2FC vs −log10 p; red/blue = DEP; top 4 up/down labelled (Arabidopsis ortholog name if available) |
| `Fig6gh_representative_proteins` | 6g–h | imputed log2 values | defence markers (chitinase, PR2, PR5, LOX2, PEN1-type syntaxin SYP121) and LHCB; the most significant ANOVA protein per marker; * = DEP on that day |
| `enrichment/Fig6ef_{BP,CC,MF,KEGG}_heatmap_clusters` | 6e–f | heatmap clusters C1–C4 | top 10 terms per cluster at FDR < 0.05 |
| `enrichment/{BP,CC,MF,KEGG}_up_per_day` | – | up DEPs at day 3, 5, 7 | as above |
| `enrichment/{BP,CC,MF,KEGG}_down_per_day` | – | down DEPs at day 3, 5, 7 | as above |
| `enrichment/{BP,CC,MF,KEGG}_Venn_regions` | – | Venn regions: up all 3 days, up day 5+7 only, up day 3 only, down all 3 days, down day 5+7 only | as above |

**Enrichment method:** hypergeometric test. Each database (GO BP, CC, MF and KEGG) is tested separately against its own background: the quantified proteins with ≥1 annotation in that database (BP 5,395; CC 5,057; MF 6,055; KEGG 2,826). Terms with 5–1,000 background proteins and ≥2 hits are tested, and the BH FDR is computed within each database and protein set. Dot size = number of proteins; colour = −log10 FDR.

## 7. Main results

| Heatmap cluster | n | Pattern | Top GO / KEGG |
|---|---|---|---|
| C1 | 116 | declines with age in CK (not infection-related) | carbohydrate metabolism, glycosidases |
| C2 | 484 | **down** in BMV at day 5–7 | photosynthesis, chlorophyll/porphyrin biosynthesis, Calvin cycle |
| C3 | 954 | **up** in BMV at day 5–7 | defence response, plant–pathogen interaction, MAPK signalling, protein kinases |
| C4 | 1,054 | **up** in BMV at day 5–7, also rises with age in CK | ER protein processing, N-glycan biosynthesis, Golgi vesicle transport, SNARE interactions |

| DEPs (BMV vs CK, BH < 0.05, \|log2FC\| ≥ 1) | Day 3 | Day 5 | Day 7 |
|---|---|---|---|
| up | 249 | 2,271 | 1,868 |
| down | 58 | 573 | 602 |

The response is weak at day 3: KEGG shows phenylpropanoid biosynthesis already up. It becomes very large at days 5–7, when photosynthesis goes down while defence signalling and the secretory pathway go up. This matches the SNARE/secretion defence module (PEN1/SYP121) described in Adekanye et al. 2026.

## 8. Caveats

* **Proteome-wide shift at day 5–7.** The median log2FC across all proteins is about +0.45, and about two-thirds of proteins are significant. This is probably real (photosynthetic proteins, which make up a large share of leaf protein, decrease), but the exact numbers depend on normalisation. Spectronaut's normalisation was kept unchanged.
* **Day 3 has low power** with 3 replicates. The paper's permutation t-test finds 0 proteins; the moderated t-test finds 307 DEPs.
* The ANOVA statistic approximates Perseus (S0 added to the pooled SD), so counts are close to Perseus but not identical.
* A few KEGG maps come from animal pathways through gene-family mapping (for example "IgSF CAM signaling" and "Neuroendocrine signaling") and are not meaningful in plants.
* Databases change over time. Re-downloading annotation (`--force`) can change the enrichment results slightly.
* Not done: Fig. 6j (STRING/Cytoscape protein network).

## 9. References

* Adekanye D, Parks J, Kusuru M, Caplan JL, Yu Y (2026) Toward simple, rapid, and deep plant proteome analysis with an in-cell proteomics strategy. *Plant Physiology* 202: kiag557. https://doi.org/10.1093/plphys/kiag557
* Ahlawat YK, Ghimire U, Li S, Timilsena P, Pliakoni ED, Brecht JK, Liu T (2024) Postharvest senescence profiling in broccoli using Tandem Mass Tag-based proteomics. *Vegetable Research* 4: e010. https://doi.org/10.48130/vegres-0024-0009
* Barley genome annotation: MorexV3 (Ensembl Plants, `hvulgare_eg_gene`); Gene Ontology (go-basic.obo); KEGG (organism `hvg`).
