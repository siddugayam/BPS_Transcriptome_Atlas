#!/usr/bin/env python3
"""
09_pathway_enrichment.py — KEGG pathway mapping + GO/KEGG over-representation
analysis (hypergeometric, BH-FDR) for each co-expression module, each adaptive
module, and the in-host (host-up) gene programme.

Outputs data/modules/:
  gene_kegg_pathways.csv   Gene, pathway_id, pathway_name
  go_enrichment.csv        gene_set, GO_ID, aspect, term, k, n, N, M, pvalue, FDR
  kegg_enrichment.csv      gene_set, pathway_id, pathway_name, k, n, N, M, pvalue, FDR
"""
import os, re, urllib.request
import pandas as pd
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests

PKG = os.getcwd() if os.path.exists("database/bps_transcriptome.db") else os.path.join(os.getcwd(), "BPS_Transcriptome_Atlas")
G = os.path.join(PKG, "data", "genes")
MOD = os.path.join(PKG, "data", "modules")
DE = os.path.join(PKG, "data", "differential_expression")

def kget(path):
    with urllib.request.urlopen(f"https://rest.kegg.jp/{path}", timeout=120) as r:
        return r.read().decode()

# ---- KEGG gene -> pathway -------------------------------------------------
CACHE = os.path.join(MOD, "gene_kegg_pathways.csv")
if os.path.exists(CACHE):
    print("Reusing cached gene_kegg_pathways.csv (no external call) ...")
    kp = pd.read_csv(CACHE)
else:
    print("Fetching KEGG pathway mapping for organism bps ...")
    enr = pd.read_csv(os.path.join(G, "gene_annotation_enriched.csv"))
    kegg_map = {}
    for _, r in enr.dropna(subset=["KEGG"]).iterrows():
        kid = str(r["KEGG"]).strip().strip(";").split(";")[0]
        if kid:
            kegg_map[kid] = r["Gene"]
    link = kget("link/pathway/bps")          # bps:BPSS1394 \t path:bps00970
    names = {}
    for line in kget("list/pathway/bps").strip().split("\n"):
        if "\t" in line:
            pid, nm = line.split("\t", 1)
            names[pid.replace("path:", "")] = re.sub(r" - Burkholderia.*$", "", nm)
    rows = []
    for line in link.strip().split("\n"):
        if "\t" not in line:
            continue
        kid, pid = line.split("\t")
        pid = pid.replace("path:", "")
        g = kegg_map.get(kid)
        if g:
            rows.append({"Gene": g, "pathway_id": pid, "pathway_name": names.get(pid, pid)})
    kp = pd.DataFrame(rows).drop_duplicates()
    kp.to_csv(CACHE, index=False)
print(f"  gene_kegg_pathways: {len(kp)} rows, {kp.Gene.nunique()} genes, {kp.pathway_id.nunique()} pathways")

# ---- enrichment machinery -------------------------------------------------
def enrich(gene_set, term2genes, bg):
    """hypergeometric over-representation of gene_set within each term."""
    gene_set = set(gene_set) & bg
    M = len(bg); N = len(gene_set)
    out = []
    if N == 0:
        return pd.DataFrame()
    for term, genes in term2genes.items():
        genes = genes & bg
        n = len(genes)
        if n < 3:
            continue
        k = len(gene_set & genes)
        p = 1.0 if k == 0 else float(hypergeom.sf(k - 1, M, n, N))
        out.append({"term": term, "k": k, "n": n, "N": N, "M": M, "pvalue": p})
    df = pd.DataFrame(out)
    if len(df):
        df["FDR"] = multipletests(df["pvalue"], method="fdr_bh")[1]
        df = df[df["k"] >= 2].sort_values(["FDR", "pvalue"]).reset_index(drop=True)
    return df

# GO term -> genes (+ labels)
go = pd.read_csv(os.path.join(G, "gene_go_terms.csv"))
go_t2g = go.groupby("GO_ID").Gene.agg(set).to_dict()
go_label = go.drop_duplicates("GO_ID").set_index("GO_ID")[["aspect", "term"]].to_dict("index")
go_bg = set(go.Gene)
# KEGG pathway -> genes (+ labels)
kg_t2g = kp.groupby("pathway_id").Gene.agg(set).to_dict()
kg_label = kp.drop_duplicates("pathway_id").set_index("pathway_id")["pathway_name"].to_dict()
kg_bg = set(kp.Gene)

# ---- gene sets to test ----------------------------------------------------
sets = {}
mods = pd.read_csv(os.path.join(MOD, "network_modules.csv"))
for m, g in mods.groupby("Module"):
    if len(g) >= 5:
        sets[f"module:{m}"] = set(g.Gene)
amods = pd.read_csv(os.path.join(MOD, "adaptive_network_modules.csv"))
for m, g in amods.groupby("Adaptive_Module"):
    if len(g) >= 5:
        sets[f"adaptive_module:{m}"] = set(g.Gene)
# in-host programme: host-upregulated genes
dho = pd.read_csv(os.path.join(DE, "annotated_deseq2_results.csv"))
if "DE_Class" in dho:
    sets["in_host_upregulated"] = set(dho[dho.DE_Class == "Host_Upregulated"].Gene)
    sets["in_host_downregulated"] = set(dho[dho.DE_Class == "Host_Downregulated"].Gene)

# ---- run ------------------------------------------------------------------
go_all, kg_all = [], []
for name, gs in sets.items():
    e = enrich(gs, go_t2g, go_bg)
    if len(e):
        e["gene_set"] = name
        e["aspect"] = e.term.map(lambda t: go_label.get(t, {}).get("aspect"))
        e["GO_term"] = e.term.map(lambda t: go_label.get(t, {}).get("term"))
        go_all.append(e.rename(columns={"term": "GO_ID"}))
    e2 = enrich(gs, kg_t2g, kg_bg)
    if len(e2):
        e2["gene_set"] = name
        e2["pathway_name"] = e2.term.map(kg_label)
        kg_all.append(e2.rename(columns={"term": "pathway_id"}))

go_out = pd.concat(go_all, ignore_index=True) if go_all else pd.DataFrame()
kg_out = pd.concat(kg_all, ignore_index=True) if kg_all else pd.DataFrame()
if len(go_out):
    go_out = go_out[["gene_set", "GO_ID", "aspect", "GO_term", "k", "n", "N", "M", "pvalue", "FDR"]]
    go_out.to_csv(os.path.join(MOD, "go_enrichment.csv"), index=False)
if len(kg_out):
    kg_out = kg_out[["gene_set", "pathway_id", "pathway_name", "k", "n", "N", "M", "pvalue", "FDR"]]
    kg_out.to_csv(os.path.join(MOD, "kegg_enrichment.csv"), index=False)
print(f"GO enrichment rows: {len(go_out)} (sig FDR<0.05: {int((go_out.FDR<0.05).sum()) if len(go_out) else 0})")
print(f"KEGG enrichment rows: {len(kg_out)} (sig FDR<0.05: {int((kg_out.FDR<0.05).sum()) if len(kg_out) else 0})")
print("Sample — in-host upregulated, top KEGG:")
if len(kg_out):
    print(kg_out[kg_out.gene_set == "in_host_upregulated"].head(6)[["pathway_name", "k", "n", "FDR"]].to_string(index=False))
