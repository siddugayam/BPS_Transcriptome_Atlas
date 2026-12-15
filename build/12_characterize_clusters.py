#!/usr/bin/env python3
"""
12_characterize_clusters.py — give every gene-atlas cluster (GC1..) and
co-expression module a human-readable functional identity, using ONLY data
already in the database (no external API calls).

For each cluster/module: member count, top product keywords, and GO/KEGG
over-representation (hypergeometric, BH-FDR) computed locally from
gene_go_terms / gene_kegg_pathways. Writes:
  atlas_gene_clusters   Gene_Cluster, n_genes, label, top_kegg, top_go, top_products
  module_summary        Module, n_genes, label, top_kegg, top_go, top_products
"""
import os, re, sqlite3
from collections import Counter
import pandas as pd
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests

PKG = os.getcwd() if os.path.exists("database/bps_transcriptome.db") else os.path.join(os.getcwd(), "BPS_Transcriptome_Atlas")
DB = os.path.join(PKG, "database", "bps_transcriptome.db")
con = sqlite3.connect(DB)

go = pd.read_sql("SELECT Gene, GO_ID, aspect, term FROM gene_go_terms", con)
kg = pd.read_sql("SELECT Gene, pathway_id, pathway_name FROM gene_kegg_pathways", con)
genes = pd.read_sql("SELECT Gene, Gene_Name_Final, Product_Final FROM genes", con)
go_t2g = go.groupby("term").Gene.agg(set).to_dict()
go_bg = set(go.Gene)
kg_t2g = kg.groupby("pathway_name").Gene.agg(set).to_dict()
kg_bg = set(kg.Gene)

STOP = set(("protein family putative uncharacterized hypothetical domain domain-containing "
            "containing system subsystem the of and type related probable predicted conserved "
            "subunit component associated group with from putative- proteins").split())
# KEGG "global/overview" maps that are too generic to be a cluster's identity
GENERIC_TERMS = {"metabolic pathways", "biosynthesis of secondary metabolites",
                 "microbial metabolism in diverse environments", "biosynthesis of cofactors",
                 "carbon metabolism", "biosynthesis of amino acids",
                 "2-oxocarboxylic acid metabolism", "fatty acid metabolism",
                 "degradation of aromatic compounds", "biosynthesis of nucleotide sugars"}

def enrich(gene_set, t2g, bg, topn=3, skip_terms=None):
    gs = set(gene_set) & bg
    M, N = len(bg), len(gs)
    if N == 0:
        return []
    rows = []
    for term, gns in t2g.items():
        gns = gns & bg
        n = len(gns); k = len(gs & gns)
        if n < 3:
            continue
        p = 1.0 if k == 0 else float(hypergeom.sf(k - 1, M, n, N))
        rows.append((term, k, n, p))
    if not rows:
        return []
    df = pd.DataFrame(rows, columns=["term", "k", "n", "p"])
    df["FDR"] = multipletests(df.p, method="fdr_bh")[1]
    df = df[df["k"] >= 2].sort_values(["FDR", "p"])
    if skip_terms:
        spec = df[~df["term"].str.lower().isin(skip_terms)]
        if len(spec):
            df = pd.concat([spec, df[df["term"].str.lower().isin(skip_terms)]], ignore_index=True)
    return [(r.term, int(r.k), int(r.n), float(r.FDR)) for r in df.head(topn).itertuples()]

def top_products(gene_set):
    prods = genes[genes.Gene.isin(gene_set)].Product_Final.dropna()
    words = Counter()
    for p in prods:
        for w in re.findall(r"[A-Za-z][A-Za-z-]{3,}", str(p).lower()):
            if w not in STOP:
                words[w] += 1
    return "; ".join(w for w, _ in words.most_common(6))

def summarise(groups, id_col, out_table, desc):
    rows = []
    for cid, gdf in groups:
        gset = set(gdf.Gene)
        ke = enrich(gset, kg_t2g, kg_bg, skip_terms=GENERIC_TERMS)
        ge = enrich(gset, go_t2g, go_bg)
        # Only label a cluster by a function when a SPECIFIC term is significant
        # (FDR < 0.05). Skip KEGG global "catch-all" maps. Otherwise be honest:
        # the cluster is heterogeneous, not "Domain-Containing".
        def first_specific(enr_list):
            for term, k, n, fdr in enr_list:
                if fdr < 0.05 and term.lower() not in GENERIC_TERMS:
                    return term
            return None
        label = first_specific(ke) or first_specific(ge) or "Mixed / heterogeneous"
        rows.append({
            id_col: cid, "n_genes": len(gset), "label": label,
            "top_kegg": " | ".join(f"{t} (k={k}/{n}, FDR={f:.1e})" for t, k, n, f in ke) or "—",
            "top_go": " | ".join(f"{t} (FDR={f:.1e})" for t, k, n, f in ge) or "—",
            "top_products": top_products(gset) or "—"})
    out = pd.DataFrame(rows)
    out.to_sql(out_table, con, if_exists="replace", index=False)
    # registry
    reg = pd.read_sql("SELECT * FROM _tables", con)
    reg = reg[reg.table_name != out_table]
    reg = pd.concat([reg, pd.DataFrame([{"table_name": out_table, "n_rows": len(out),
        "n_cols": out.shape[1], "description": desc}])], ignore_index=True)
    reg.to_sql("_tables", con, if_exists="replace", index=False)
    con.commit()
    return out

# ---- gene atlas clusters ----
ga = pd.read_sql("SELECT Gene, Gene_Cluster FROM atlas_genes", con)
def cluster_key(c):
    m = re.search(r"(\d+)", str(c)); return int(m.group(1)) if m else 0
gc = summarise(sorted(ga.groupby("Gene_Cluster"), key=lambda x: cluster_key(x[0])),
               "Gene_Cluster", "atlas_gene_clusters",
               "Functional identity of each gene-atlas co-expression cluster (GC1..): label, "
               "size, enriched KEGG/GO, top product keywords.")
print("=== atlas_gene_clusters ===")
print(gc[["Gene_Cluster", "n_genes", "label"]].to_string(index=False))

# ---- co-expression modules ----
mods = pd.read_sql("SELECT Gene, Module FROM modules", con)
ms = summarise(sorted(mods.groupby("Module"), key=lambda x: cluster_key(x[0])),
               "Module", "module_summary",
               "Functional identity of each co-expression module: label, size, enriched KEGG/GO, "
               "top product keywords.")
print("\n=== module_summary ===")
print(ms[["Module", "n_genes", "label"]].to_string(index=False))
con.close()
print("\nDONE (local only — no external calls).")
