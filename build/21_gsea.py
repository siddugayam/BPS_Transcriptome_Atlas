#!/usr/bin/env python3
"""
21_gsea.py — condition-specific Gene Set Enrichment Analysis (GSEA, rank-based).

For each DESeq2 contrast, rank all genes by log2 fold-change and test GO terms &
KEGG pathways for enrichment using gseapy.prerank with a configurable number of
(gene-set) permutations — the permutation count can be pushed high because the
gene universe is small.

Usage:  python3 BPS_Transcriptome_Atlas/build/21_gsea.py [PERMS]   (default 1000)
Writes:  gsea_results table + data/modules/gsea_results.csv
"""
import os, sys, sqlite3
import pandas as pd
import gseapy as gp

PERMS = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
PKG = os.path.join(os.getcwd(), "BPS_Transcriptome_Atlas")
DB = os.path.join(PKG, "database", "bps_transcriptome.db")
con = sqlite3.connect(DB)

# gene sets (term -> gene list), size-filtered later by gseapy
go = pd.read_sql("SELECT Gene, term FROM gene_go_terms", con)
kg = pd.read_sql("SELECT Gene, pathway_name FROM gene_kegg_pathways", con)
SETS = {"GO": go.groupby("term").Gene.agg(list).to_dict(),
        "KEGG": kg.groupby("pathway_name").Gene.agg(list).to_dict()}

contrasts = pd.read_sql("SELECT DISTINCT contrast FROM differential_expression", con).contrast.tolist()
print(f"GSEA: {len(contrasts)} contrasts x {{GO,KEGG}}, permutations = {PERMS:,}")
out = []
for ct in contrasts:
    rnk = pd.read_sql("SELECT Gene, log2FoldChange FROM differential_expression "
                      "WHERE contrast=? AND log2FoldChange IS NOT NULL", con, params=[ct])
    rnk = rnk.dropna().sort_values("log2FoldChange", ascending=False).reset_index(drop=True)
    for coll, gmt in SETS.items():
        try:
            pre = gp.prerank(rnk=rnk, gene_sets=gmt, permutation_num=PERMS,
                             min_size=5, max_size=500, seed=42, threads=8,
                             outdir=None, no_plot=True, verbose=False)
            r = pre.res2d.copy()
            r.columns = [c.strip() for c in r.columns]
            r["contrast"] = ct; r["collection"] = coll
            out.append(r)
            nsig = (pd.to_numeric(r.get("FDR q-val"), errors="coerce") < 0.25).sum()
            print(f"  {ct:18s} {coll:5s}: {len(r)} sets, {nsig} at FDR<0.25", flush=True)
        except Exception as e:
            print(f"  {ct} {coll}: {str(e)[:80]}", flush=True)

res = pd.concat(out, ignore_index=True)
# normalise column names
ren = {"Term": "term", "ES": "ES", "NES": "NES", "NOM p-val": "pval", "FDR q-val": "FDR",
       "Lead_genes": "leading_edge", "Tag %": "tag_pct", "Gene %": "gene_pct"}
res = res.rename(columns={k: v for k, v in ren.items() if k in res.columns})
keep = ["contrast", "collection", "term", "ES", "NES", "pval", "FDR", "leading_edge"]
res = res[[c for c in keep if c in res.columns]]
for c in ["ES", "NES", "pval", "FDR"]:
    if c in res.columns:
        res[c] = pd.to_numeric(res[c], errors="coerce")
res = res.sort_values(["contrast", "collection", "FDR"])
res.to_csv(os.path.join(PKG, "data", "modules", "gsea_results.csv"), index=False)
res.to_sql("gsea_results", con, if_exists="replace", index=False)
con.execute("CREATE INDEX IF NOT EXISTS ix_gsea ON gsea_results(contrast, collection)")
reg = pd.read_sql("SELECT * FROM _tables", con); reg = reg[reg.table_name != "gsea_results"]
reg = pd.concat([reg, pd.DataFrame([{"table_name": "gsea_results", "n_rows": len(res), "n_cols": res.shape[1],
    "description": f"Condition-specific GSEA (rank-based, {PERMS:,} permutations): NES/FDR per GO term & "
    "KEGG pathway for each DESeq2 contrast. Positive NES = enriched in the first condition."}])],
    ignore_index=True)
reg.to_sql("_tables", con, if_exists="replace", index=False)
con.commit(); con.close()
print(f"\nDONE. gsea_results: {len(res)} rows | significant (FDR<0.25): {(res.FDR<0.25).sum()} "
      f"| permutations: {PERMS:,}")
