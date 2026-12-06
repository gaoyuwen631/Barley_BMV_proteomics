#!/usr/bin/env bash
# Step 0: download public annotation used by steps 2-3 into annotation/
#   * MorexV3 (Ensembl Plants BioMart, dataset hvulgare_eg_gene): UniProt <-> gene, GO terms, Arabidopsis orthologs
#   * GO ontology (go-basic.obo) for propagating GO terms to parent terms
#   * KEGG barley (organism code hvg): UniProt <-> KEGG gene, gene <-> pathway, pathway names
#
# Usage:  bash scripts/00_download_annotation.sh          # only downloads files that are missing
#         bash scripts/00_download_annotation.sh --force  # re-download everything (databases change over time!)
#
# The versions used for the results in this repository were downloaded on 2026-11-24 (MorexV3, GO)
# and 2026-11-30 (KEGG). The MorexV3 and KEGG tables are committed; go-basic.obo (31 MB) is not.
set -euo pipefail
cd "$(dirname "$0")/../annotation" 2>/dev/null || { mkdir -p "$(dirname "$0")/../annotation"; cd "$(dirname "$0")/../annotation"; }
FORCE=${1:-}

get() {  # get <output file> <curl args...>
  local out=$1; shift
  if [[ -s $out && $FORCE != "--force" ]]; then echo "exists: $out"; return; fi
  echo "downloading: $out"; curl -sSL -m 900 "$@" -o "$out"
}
bm() {   # BioMart query on the MorexV3 gene dataset
  get "$2" -G --data-urlencode "query=<?xml version=\"1.0\" encoding=\"UTF-8\"?><!DOCTYPE Query><Query virtualSchemaName=\"plants_mart\" formatter=\"TSV\" header=\"1\" uniqueRows=\"1\"><Dataset name=\"hvulgare_eg_gene\" interface=\"default\">$1</Dataset></Query>" \
      https://plants.ensembl.org/biomart/martservice
}

bm '<Attribute name="ensembl_gene_id"/><Attribute name="uniprotsptrembl"/>' morex_trembl.tsv
bm '<Attribute name="ensembl_gene_id"/><Attribute name="uniprotswissprot"/>' morex_swissprot.tsv
bm '<Attribute name="ensembl_gene_id"/><Attribute name="go_id"/><Attribute name="name_1006"/><Attribute name="namespace_1003"/>' morex_go.tsv
bm '<Attribute name="ensembl_gene_id"/><Attribute name="description"/><Attribute name="athaliana_eg_homolog_ensembl_gene"/><Attribute name="athaliana_eg_homolog_associated_gene_name"/><Attribute name="athaliana_eg_homolog_orthology_type"/>' morex_athal.tsv
get go-basic.obo https://current.geneontology.org/ontology/go-basic.obo
get kegg_hvg_uniprot.tsv      https://rest.kegg.jp/conv/uniprot/hvg
get kegg_hvg_gene2pathway.tsv https://rest.kegg.jp/link/pathway/hvg
get kegg_hvg_pathways.tsv     https://rest.kegg.jp/list/pathway/hvg
wc -l *.tsv
