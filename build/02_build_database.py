#!/usr/bin/env python3
"""
02_build_database.py — Assemble the curated data/ package into a single
queryable SQLite database: BPS_Transcriptome_Atlas/database/bps_transcriptome.db

Tables: samples, studies, genes, expression (long raw/cpm/tpm),
differential_expression (long, all contrasts), deg_annotated, modules,
module_activity, network edge tables, adaptive_state_scores, drug_targets,
structures, plus a _tables registry and gene/sample convenience views.

Run after 01_assemble_data.py:
    python3 BPS_Transcriptome_Atlas/build/02_build_database.py
"""
import os, sqlite3
import numpy as np
import pandas as pd

PKG = os.getcwd() if os.path.exists("data/MANIFEST.json") else os.path.join(os.getcwd(), "BPS_Transcriptome_Atlas")
DATA = os.path.join(PKG, "data")
DB = os.path.join(PKG, "database", "bps_transcriptome.db")

if not os.path.exists(os.path.join(DATA, "expression", "counts_raw.csv")):
    raise SystemExit("ABORT: data/expression/counts_raw.csv not found. Run from project root after 01_assemble_data.py.")

if os.path.exists(DB) and os.environ.get("ALLOW_DB_RESET") != "1":
    # Protect standalone users from accidentally wiping v1.1/v1.2 tables without running 03..39
    print("NOTE: Backing up existing DB to database/bps_transcriptome.db.bak before rebuild "
          "(set ALLOW_DB_RESET=1 to skip backup; run build/build_all.sh to populate all 65 tables).")
    import shutil
    shutil.copy2(DB, DB + ".bak")
if os.path.exists(DB):
    os.remove(DB)

def D(cat, name):
    return os.path.join(DATA, cat, name)

con = sqlite3.connect(DB)
registry = []

def write(df, table, desc, indexes=None):
    df.to_sql(table, con, if_exists="replace", index=False)
    if indexes:
        cur = con.cursor()
        for col in indexes:
            if isinstance(col, (list, tuple)):
                cur.execute(f'CREATE INDEX "idx_{table}_{"_".join(col)}" ON "{table}" ({",".join(col)})')
            else:
                cur.execute(f'CREATE INDEX "idx_{table}_{col}" ON "{table}" ("{col}")')
        con.commit()
    registry.append({"table_name": table, "n_rows": len(df), "n_cols": df.shape[1], "description": desc})
    print(f"  {table:28s} {len(df):>9,} rows  {df.shape[1]:>2} cols")

print("Building SQLite DB:", DB)

# ---- samples & studies -------------------------------------------------
samples = pd.read_csv(D("samples", "sample_metadata.csv"))
write(samples, "samples", "Per-sample metadata: SRA/ENA accessions, study, condition class, "
      "layout, QC tier (A=atlas-ready..D=host-associated) and featureCounts QC metrics.",
      indexes=["Sample_ID", "study_accession", "Study_Class", "QC_Tier"])

studies = (samples.groupby(["study_accession"], dropna=False)
           .agg(n_samples=("Sample_ID", "size"),
                study_title=("study_title", "first"),
                study_classes=("Study_Class", lambda s: ";".join(sorted(set(s.dropna().astype(str))))),
                median_assignment=("Assignment_Rate", "median"),
                scientific_names=("scientific_name", lambda s: ";".join(sorted(set(s.dropna().astype(str))))))
           .reset_index())
write(studies, "studies", "One row per BioProject/study: sample count, title, condition classes, "
      "median featureCounts assignment rate.", indexes=["study_accession"])

# ---- genes -------------------------------------------------------------
genes = pd.read_csv(D("genes", "gene_annotation.csv"))
lens = pd.read_csv(D("genes", "gene_lengths.csv"))
genes = genes.merge(lens, on="Gene", how="left")
write(genes, "genes", "Gene catalogue: locus tag, gene name, product, RefSeq protein ID, length (bp).",
      indexes=["Gene", "Protein_ID"])

# ---- expression (long: raw / cpm / tpm) --------------------------------
def long_expr(path, value_name):
    m = pd.read_csv(path)
    m = m.rename(columns={m.columns[0]: "Gene"})
    L = m.melt(id_vars="Gene", var_name="Sample_ID", value_name=value_name)
    return L

raw = long_expr(D("expression", "counts_raw.csv"), "count_raw")
cpm = long_expr(D("expression", "cpm.csv"), "cpm")
tpm = long_expr(D("expression", "tpm.csv"), "tpm")
expr = raw.merge(cpm, on=["Gene", "Sample_ID"]).merge(tpm, on=["Gene", "Sample_ID"])
expr["cpm"] = expr["cpm"].round(3)
expr["tpm"] = expr["tpm"].round(3)
write(expr, "expression", "Long-format expression for all genes x samples: raw counts, CPM, TPM.",
      indexes=["Gene", "Sample_ID", ["Gene", "Sample_ID"]])

# ---- differential expression (long, all contrasts) --------------------
DE_FILES = {"host_vs_nonhost": "deseq2_host_vs_nonhost.csv",
            "mouse_vs_pure": "deseq2_mouse_vs_pure.csv",
            "host_vs_pure": "deseq2_host_vs_pure.csv",
            "stress_vs_pure": "deseq2_stress_vs_pure.csv",
            "biofilm_vs_pure": "deseq2_biofilm_vs_pure.csv",
            "mouse_vs_human": "deseq2_mouse_vs_human.csv"}
de_all = []
for contrast, fn in DE_FILES.items():
    p = D("differential_expression", fn)
    if os.path.exists(p):
        d = pd.read_csv(p)
        d = d.rename(columns={d.columns[0]: "Gene"}) if "Gene" not in d.columns else d
        d.insert(1, "contrast", contrast)
        de_all.append(d)
de = pd.concat(de_all, ignore_index=True)
write(de, "differential_expression",
      "DESeq2 results for every contrast (long): baseMean, log2FoldChange, lfcSE, stat, pvalue, padj.",
      indexes=["Gene", "contrast", ["contrast", "padj"]])

deg_ann = pd.read_csv(D("differential_expression", "annotated_deseq2_results.csv"))
write(deg_ann, "deg_annotated", "Host-vs-nonhost DESeq2 results annotated with gene product, "
      "network module, hub degree and DE class.", indexes=["Gene", "DE_Class"])

core = pd.read_csv(D("differential_expression", "core_adaptive_genes.csv"))
write(core, "core_adaptive_genes", "Genes differentially expressed across all adaptive contrasts "
      "(shared host/stress/biofilm response).", indexes=["Gene"])

# ---- modules -----------------------------------------------------------
mods = pd.read_csv(D("modules", "network_modules.csv"))
write(mods, "modules", "Co-expression network module assignment per gene.", indexes=["Gene", "Module"])
write(pd.read_csv(D("modules", "module_activity_by_class.csv")), "module_activity_by_class",
      "Mean module activity per study/condition class.")
write(pd.read_csv(D("modules", "adaptive_module_biology.csv")), "adaptive_module_biology",
      "Functional keyword enrichment per adaptive module.")
write(pd.read_csv(D("modules", "functional_overrepresentation.csv")), "functional_overrepresentation",
      "Fisher overrepresentation of functional categories among core adaptive genes.")

# ---- networks (curated edge lists) ------------------------------------
co = pd.read_csv(D("networks", "gene_network_edges.csv"))
write(co, "coexpression_edges", "Gene co-expression network edges (|Spearman| > threshold): source, target, weight.",
      indexes=["source", "target"])
write(pd.read_csv(D("networks", "optimized_regulatory_network.csv")), "regulatory_edges",
      "Curated regulator->target edges (optimized regulatory network).", indexes=["Regulator", "Target"])
write(pd.read_csv(D("networks", "host_specific_network.csv")), "host_specific_edges",
      "Co-expression edges specific to host-associated samples.", indexes=["Gene1", "Gene2"])
write(pd.read_csv(D("networks", "core_adaptive_network.csv")), "core_adaptive_edges",
      "Regulatory edges among core adaptive genes.", indexes=["Regulator", "Target"])
write(pd.read_csv(D("networks", "core_network_centrality.csv")), "core_network_centrality",
      "Degree centrality of genes in the core adaptive network.", indexes=["Gene"])
write(pd.read_csv(D("networks", "top_regulatory_hubs.csv")), "top_regulatory_hubs",
      "Highest-degree hub genes in the regulatory network.", indexes=["Gene"])

# ---- adaptive states ---------------------------------------------------
ass = pd.read_csv(D("adaptive_states", "adaptive_state_scores.csv"))
ass = ass.rename(columns={ass.columns[0]: "Sample_ID"}) if "Sample_ID" not in ass.columns else ass
write(ass, "adaptive_state_scores", "Per-sample adaptive-axis activity scores (Transport, Secretion, "
      "Stress, Membrane, Motility, Regulation) + study class.", indexes=["Sample_ID"])
write(pd.read_csv(D("adaptive_states", "adaptive_axis_statistics.csv")), "adaptive_axis_statistics",
      "Statistical comparison of adaptive axes between condition classes.")
write(pd.read_csv(D("adaptive_states", "integrated_adaptive_model.csv")), "integrated_adaptive_model",
      "Integrated per-gene adaptive model (centrality + module + ranking features).", indexes=["Gene"])

# ---- drug targets ------------------------------------------------------
write(pd.read_csv(D("drug_targets", "drug_target_prioritization.csv")), "drug_target_prioritization",
      "Full drug-target prioritization with composite score and tier.", indexes=["Gene", "Target_Tier"])
write(pd.read_csv(D("drug_targets", "high_confidence_drug_targets.csv")), "high_confidence_drug_targets",
      "High-confidence targets (significant DEG x therapeutic bottleneck).", indexes=["Gene"])
write(pd.read_csv(D("drug_targets", "final_target_ranking.csv")), "final_target_ranking",
      "Final composite ranking (centrality + |log2FC| + adaptive features).", indexes=["Gene"])
write(pd.read_csv(D("drug_targets", "therapeutic_bottlenecks.csv")), "therapeutic_bottlenecks",
      "Central, multi-functional core genes acting as therapeutic bottlenecks.", indexes=["Gene"])

# ---- structures --------------------------------------------------------
write(pd.read_csv(D("structures", "structure_ready_targets.csv")), "structure_ready_targets",
      "Targets classified for structural/docking work with Protein_ID.", indexes=["Gene", "Protein_ID"])
write(pd.read_csv(D("structures", "elite_docking_targets.csv")), "elite_docking_targets",
      "Top elite docking candidates (virulence ATPases) with structure priority.", indexes=["Gene"])
write(pd.read_csv(D("structures", "alphafold_target_inventory.csv")), "alphafold_inventory",
      "Top-100 targets with AlphaFold/UniProt URLs for structure retrieval.", indexes=["Gene"])
write(pd.read_csv(D("structures", "manuscript_target_summary.csv")), "manuscript_target_summary",
      "Final manuscript-ready elite target table.", indexes=["Gene"])

# ---- registry & views --------------------------------------------------
write(pd.DataFrame(registry), "_tables", "Registry describing every table in this database.")

cur = con.cursor()
cur.executescript("""
DROP VIEW IF EXISTS v_gene_summary;
CREATE VIEW v_gene_summary AS
SELECT g.Gene, g.Gene_Name, g.Product, g.Protein_ID, g.Length_bp,
       m.Module,
       d.log2FoldChange AS host_log2FC, d.padj AS host_padj, d.DE_Class,
       c.Centrality AS core_centrality,
       f.Final_Target_Score
FROM genes g
LEFT JOIN modules m              ON g.Gene = m.Gene
LEFT JOIN deg_annotated d        ON g.Gene = d.Gene
LEFT JOIN core_network_centrality c ON g.Gene = c.Gene
LEFT JOIN final_target_ranking f ON g.Gene = f.Gene;

DROP VIEW IF EXISTS v_sample_summary;
CREATE VIEW v_sample_summary AS
SELECT s.Sample_ID, s.study_accession, s.Study_Class, s.QC_Tier,
       s.Assignment_Rate, s.Layout, s.instrument_model,
       a.Transport, a.Secretion, a.Stress, a.Membrane, a.Motility, a.Regulation
FROM samples s
LEFT JOIN adaptive_state_scores a ON s.Sample_ID = a.Sample_ID;
""")
con.commit()
print("  views: v_gene_summary, v_sample_summary")

con.execute("VACUUM")
con.close()
sz = os.path.getsize(DB)/1e6
print(f"\nDONE. {len(registry)} tables. DB size: {sz:.1f} MB -> {DB}")

# ---- compress the giant raw regulatory edge list to parquet ------------
big = D("networks", "regulatory_network_edges.csv")
if os.path.exists(big):
    print("\nCompressing raw 2M-edge regulatory network to parquet ...")
    rdf = pd.read_csv(big)
    rdf.to_parquet(big.replace(".csv", ".parquet"), index=False, compression="zstd")
    os.remove(big)
    print(f"  {os.path.getsize(big.replace('.csv','.parquet'))/1e6:.1f} MB parquet (CSV removed)")
