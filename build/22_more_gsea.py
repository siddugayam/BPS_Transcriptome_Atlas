#!/usr/bin/env python3
"""
22_more_gsea.py — extra GSEA flavours beyond GO/KEGG:
  (A) condition GSEA against CUSTOM biologically-meaningful gene sets (virulence
      programme, AMR, secretion systems, druggable families) and co-expression
      MODULES — appended to gsea_results.
  (B) ssGSEA — single-sample pathway activity (per-sample enrichment) → a
      sample × pathway score matrix + per-condition means (heatmap-ready).

Run AFTER 21_gsea.py finishes.  Usage: python3 .../22_more_gsea.py [PERMS]  (default 10000)
"""
import os, re, sys, sqlite3
import pandas as pd
import gseapy as gp

PERMS = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
PKG = os.path.join(os.getcwd(), "BPS_Transcriptome_Atlas")
DB = os.path.join(PKG, "database", "bps_transcriptome.db")
MOD = os.path.join(PKG, "data", "modules")
con = sqlite3.connect(DB)

genes = pd.read_sql("SELECT Gene, Product_Final, Is_Virulence, Is_AMR, Broad_Spectrum FROM genes", con)
def by_product(pat):
    return genes[genes.Product_Final.fillna("").str.contains(pat, case=False, regex=True)].Gene.tolist()

CUSTOM = {
    "Virulence factors (VFDB)": genes[genes.Is_Virulence == 1].Gene.tolist(),
    "Antimicrobial resistance (CARD)": genes[genes.Is_AMR == 1].Gene.tolist(),
    "Broad-spectrum conserved": genes[genes.Broad_Spectrum == 1].Gene.tolist(),
    "Type III secretion system": by_product(r"type[\s_-]*(iii|3)\b.*secret|T3SS|\bsct[a-z]|\bbsa[a-z]"),
    "Type VI secretion system": by_product(r"type[\s_-]*(vi|6)\b.*secret|T6SS|\btss[a-z]|\bhcp\b|vgrg"),
    "Flagellar / motility": by_product(r"flagell|chemotax|\bfli[a-z]|\bflg[a-z]|\bmot[a-z]"),
    "Ribosomal proteins": by_product(r"ribosomal (protein|subunit)"),
    "Efflux / transport": by_product(r"efflux|\bABC transporter|permease|MFS transporter"),
    "Iron acquisition / siderophore": by_product(r"siderophore|iron|ferric|ferrous|heme|TonB"),
}
# druggable families as sets
crf = pd.read_sql("SELECT Gene, Druggable_Family FROM drug_target_crossref WHERE Druggable_Family IS NOT NULL", con)
for fam, sub in crf.groupby("Druggable_Family"):
    CUSTOM[f"Target family: {fam}"] = sub.Gene.tolist()
CUSTOM = {k: v for k, v in CUSTOM.items() if len(set(v)) >= 5}

MODULES = {f"Module {m}": s.Gene.tolist() for m, s in
           pd.read_sql("SELECT Gene, Module FROM modules", con).groupby("Module") if len(s) >= 5}

print(f"Custom sets: {len(CUSTOM)} | Module sets: {len(MODULES)} | perms={PERMS:,}")

# ---- (A) condition GSEA on custom + module collections (append) ----------
contrasts = pd.read_sql("SELECT DISTINCT contrast FROM differential_expression", con).contrast.tolist()
new = []
for ct in contrasts:
    rnk = pd.read_sql("SELECT Gene, log2FoldChange FROM differential_expression WHERE contrast=? "
                      "AND log2FoldChange IS NOT NULL", con, params=[ct]).dropna() \
            .sort_values("log2FoldChange", ascending=False).reset_index(drop=True)
    for coll, gmt in [("Custom", CUSTOM), ("Module", MODULES)]:
        try:
            r = gp.prerank(rnk=rnk, gene_sets=gmt, permutation_num=PERMS, min_size=5, max_size=800,
                           seed=42, threads=8, outdir=None, no_plot=True, verbose=False).res2d.copy()
            r.columns = [c.strip() for c in r.columns]
            r = r.rename(columns={"Term": "term", "NOM p-val": "pval", "FDR q-val": "FDR", "Lead_genes": "leading_edge"})
            r["contrast"] = ct; r["collection"] = coll
            new.append(r[["contrast", "collection", "term", "ES", "NES", "pval", "FDR", "leading_edge"]])
        except Exception as e:
            print(f"  {ct} {coll}: {str(e)[:70]}")
addn = pd.concat(new, ignore_index=True)
for c in ["ES", "NES", "pval", "FDR"]:
    addn[c] = pd.to_numeric(addn[c], errors="coerce")
existing = pd.read_sql("SELECT * FROM gsea_results", con)
existing = existing[~existing.collection.isin(["Custom", "Module"])]   # idempotent
gsea = pd.concat([existing, addn], ignore_index=True)
gsea.to_sql("gsea_results", con, if_exists="replace", index=False)
con.execute("CREATE INDEX IF NOT EXISTS ix_gsea ON gsea_results(contrast, collection)")
print(f"  appended {len(addn)} custom/module GSEA rows (total {len(gsea)})")

# ---- (B) ssGSEA: per-sample pathway activity ------------------------------
bc = os.path.join(os.getcwd(), "counts", "vst_batch_corrected.csv")
expr = pd.read_csv(bc if os.path.exists(bc) else os.path.join(os.getcwd(), "counts", "deseq2_vst_counts.csv"))
expr = expr.rename(columns={expr.columns[0]: "Gene"}).set_index("Gene")
kegg = pd.read_sql("SELECT Gene, pathway_name FROM gene_kegg_pathways", con).groupby("pathway_name").Gene.agg(list).to_dict()
ss_sets = {**{k: v for k, v in kegg.items() if len(set(v) & set(expr.index)) >= 5}, **CUSTOM}
print(f"ssGSEA: {len(ss_sets)} sets x {expr.shape[1]} samples ...")
ss = gp.ssgsea(data=expr, gene_sets=ss_sets, sample_norm_method="rank", min_size=5, max_size=800,
               threads=8, outdir=None, no_plot=True, verbose=False)
sr = ss.res2d.copy(); sr.columns = [c.strip() for c in sr.columns]
sr = sr.rename(columns={"Name": "Sample_ID", "Term": "term", "ES": "es", "NES": "nes"})
sr["nes"] = pd.to_numeric(sr["nes"], errors="coerce")
sr = sr[["Sample_ID", "term", "nes"]]
sr.to_sql("ssgsea_scores", con, if_exists="replace", index=False)
con.execute("CREATE INDEX IF NOT EXISTS ix_ss ON ssgsea_scores(term)")
# per-condition means
meta = pd.read_sql("SELECT Sample_ID, Study_Class FROM samples", con)
cm = sr.merge(meta, on="Sample_ID").groupby(["term", "Study_Class"]).nes.mean().reset_index()
cm.to_sql("ssgsea_by_condition", con, if_exists="replace", index=False)

for t, d in [("gsea_results", f"Condition GSEA (rank-based): NES/FDR per gene set for each contrast; "
              f"collections GO, KEGG, Custom (virulence/AMR/secretion/target families), Module."),
             ("ssgsea_scores", "Single-sample GSEA: per-sample pathway-activity score (NES) for KEGG + custom sets."),
             ("ssgsea_by_condition", "Mean ssGSEA pathway-activity per condition class (heatmap-ready).")]:
    reg = pd.read_sql("SELECT * FROM _tables", con); reg = reg[reg.table_name != t]
    n = con.execute(f"SELECT COUNT(*) FROM {t}").fetchone()[0]
    cols = pd.read_sql(f"PRAGMA table_info({t})", con).shape[0]
    reg = pd.concat([reg, pd.DataFrame([{"table_name": t, "n_rows": n, "n_cols": cols, "description": d}])], ignore_index=True)
    reg.to_sql("_tables", con, if_exists="replace", index=False)
con.commit(); con.close()
print(f"DONE. ssgsea_scores: {len(sr)} | conditions x pathways: {len(cm)}")
