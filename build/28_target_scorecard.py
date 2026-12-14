#!/usr/bin/env python3
"""
28_target_scorecard.py — one integrated, rankable drug-target scorecard that
synthesises every line of evidence into a single Target_Priority (0-100):
  + host induction (log2FC inside host)   + network centrality
  + virulence-associated                  + broad-spectrum conservation
  + validated druggable family            + 3D structure available
  + surface/secreted accessibility        - AMR/resistance penalty
(+ essentiality when the essential-gene layer is present)

Output: target_scorecard table + data/drug_targets/target_scorecard.csv
"""
import os, sqlite3
import numpy as np
import pandas as pd

PKG = os.getcwd() if os.path.exists("database/bps_transcriptome.db") else os.path.join(os.getcwd(), "BPS_Transcriptome_Atlas")
DB = os.path.join(PKG, "database", "bps_transcriptome.db")
con = sqlite3.connect(DB)

def has(t): return len(pd.read_sql(f"SELECT 1 FROM sqlite_master WHERE type='table' AND name='{t}'", con)) > 0
g = pd.read_sql("SELECT Gene, Gene_Name_Final AS Symbol, Product_Final AS Product, UniProt, PDB, "
                "Is_Virulence, Is_AMR, Broad_Spectrum, Conservation_breadth FROM genes", con)
deg = pd.read_sql("SELECT Gene, log2FoldChange AS host_log2FC FROM deg_annotated", con)
cen = pd.read_sql("SELECT Gene, Centrality FROM core_network_centrality", con)
# Supplement missing core_network_centrality with normalized degree across host + coexpression networks
# so hub genes outside the 394-gene core subset still receive a valid network connectivity measure (0..1)
co_deg = pd.read_sql("""SELECT g AS Gene, COUNT(*) AS d FROM (
    SELECT source AS g FROM coexpression_edges UNION ALL SELECT target AS g FROM coexpression_edges
    UNION ALL SELECT Gene1 AS g FROM host_specific_edges UNION ALL SELECT Gene2 AS g FROM host_specific_edges
) GROUP BY g""", con)
if len(co_deg):
    co_deg["net_norm"] = co_deg["d"] / max(float(co_deg["d"].max()), 1.0)
    cen = pd.merge(cen, co_deg[["Gene", "net_norm"]], on="Gene", how="outer")
    max_core = float(cen["Centrality"].max()) if cen["Centrality"].notna().any() else 1.0
    # Scale supplementary network degree conservatively (0.5x max core centrality) so core hubs stay dominant
    cen["Centrality"] = cen["Centrality"].fillna((0.5 * max_core * cen["net_norm"]).round(4))
    cen = cen[["Gene", "Centrality"]]
fam = pd.read_sql("SELECT Gene, Druggable_Family, Known_Drug_Class FROM drug_target_crossref "
                  "WHERE Druggable_Family IS NOT NULL", con)
feat = pd.read_sql("SELECT Gene, Accessibility, n_binding_site FROM gene_protein_features", con) if has("gene_protein_features") else pd.DataFrame(columns=["Gene"])
ess = pd.read_sql("SELECT Gene, essential FROM essential_genes", con) if has("essential_genes") else pd.DataFrame(columns=["Gene", "essential"])

s = g.merge(deg, on="Gene", how="left").merge(cen, on="Gene", how="left") \
     .merge(fam, on="Gene", how="left").merge(feat, on="Gene", how="left").merge(ess, on="Gene", how="left")

def norm(x):
    x = pd.to_numeric(x, errors="coerce");
    return (x.clip(lower=0) / x.clip(lower=0).max()).fillna(0) if x.max() and x.max() > 0 else x.fillna(0) * 0

s["c_induction"] = 25 * norm(s.host_log2FC.clip(lower=0))
s["c_centrality"] = 20 * norm(s.Centrality)
s["c_virulence"] = 15 * s.Is_Virulence.fillna(0)
s["c_conservation"] = 15 * norm(s.Conservation_breadth)
s["c_druggable"] = 10 * s.Druggable_Family.notna()
s["c_structure"] = 8 * (s.UniProt.notna() | s.PDB.notna())
s["c_access"] = 7 * s.get("Accessibility", pd.Series(index=s.index)).isin(["Surface/secreted", "Membrane", "Extracytoplasmic"]).astype(float)
s["c_essential"] = 10 * pd.to_numeric(s.get("essential", 0), errors="coerce").fillna(0) if "essential" in s else 0
s["p_amr"] = -10 * s.Is_AMR.fillna(0)
COMP = ["c_induction", "c_centrality", "c_virulence", "c_conservation", "c_druggable", "c_structure", "c_access", "c_essential", "p_amr"]
s["Target_Priority"] = s[COMP].sum(axis=1).clip(lower=0).round(1)
s["Tier"] = pd.cut(s.Target_Priority, [-1, 25, 45, 65, 200],
                   labels=["Low", "Moderate", "Strong", "Top"])
s = s.sort_values("Target_Priority", ascending=False)

out = s[["Gene", "Symbol", "Product", "Target_Priority", "Tier", "host_log2FC", "Centrality",
         "Is_Virulence", "Broad_Spectrum", "Conservation_breadth", "Druggable_Family", "Known_Drug_Class",
         "Accessibility", "Is_AMR", "UniProt", "PDB"] + (["essential"] if "essential" in s else [])].copy()
out["host_log2FC"] = out.host_log2FC.round(2); out["Centrality"] = out.Centrality.round(3)
out.to_csv(os.path.join(PKG, "data", "drug_targets", "target_scorecard.csv"), index=False)
out.to_sql("target_scorecard", con, if_exists="replace", index=False)
con.execute("CREATE INDEX IF NOT EXISTS ix_score ON target_scorecard(Gene)")
reg = pd.read_sql("SELECT * FROM _tables", con); reg = reg[reg.table_name != "target_scorecard"]
reg = pd.concat([reg, pd.DataFrame([{"table_name": "target_scorecard", "n_rows": len(out), "n_cols": out.shape[1],
    "description": "Integrated drug-target scorecard: Target_Priority (0-100) combining host induction, "
    "centrality, virulence, conservation, druggable family, structure, accessibility, essentiality, minus AMR."}])],
    ignore_index=True)
reg.to_sql("_tables", con, if_exists="replace", index=False)
con.commit(); con.close()
print(f"DONE. target_scorecard: {len(out)} genes | Top tier: {(out.Tier=='Top').sum()} | Strong: {(out.Tier=='Strong').sum()}")
print(out.head(10)[["Symbol", "Product", "Target_Priority", "Tier", "host_log2FC", "Druggable_Family"]].to_string(index=False))
