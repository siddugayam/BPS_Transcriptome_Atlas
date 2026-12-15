#!/usr/bin/env python3
"""
01_assemble_data.py — Curate the BPS RNA-seq pipeline outputs into a clean,
organized, self-contained data package.

Run from the project root (the directory that contains counts/ metadata/ results/):
    python3 BPS_Transcriptome_Atlas/build/01_assemble_data.py

Produces BPS_Transcriptome_Atlas/data/** : expression matrices (raw/filtered/
normalized/VST/CPM/TPM), harmonized + QC-tagged sample metadata, gene
annotation & lengths, and every downstream analysis table grouped by theme.
"""
import os, glob, shutil, json
import numpy as np
import pandas as pd

SRC = os.getcwd()                                   # project root
PKG = os.path.join(SRC, "BPS_Transcriptome_Atlas")
DATA = os.path.join(PKG, "data")

manifest = {"expression": [], "samples": [], "genes": [], "differential_expression": [],
            "networks": [], "modules": [], "adaptive_states": [], "drug_targets": [],
            "structures": [], "figures": []}

def norm_gene(df):
    """Ensure a 'Gene' column exists (handle unnamed first-column DESeq output)."""
    if "Gene" not in df.columns:
        df = df.rename(columns={df.columns[0]: "Gene"})
    return df

def save(df, category, name, gene_norm=False, parquet=False):
    if gene_norm:
        df = norm_gene(df)
    out = os.path.join(DATA, category, name)
    df.to_csv(out, index=False)
    rec = {"file": name, "rows": len(df), "cols": df.shape[1]}
    if parquet:
        pq = out.replace(".csv", ".parquet")
        try:
            df.to_parquet(pq, index=False)
            rec["parquet"] = os.path.basename(pq)
        except Exception as e:
            rec["parquet_error"] = str(e)
    manifest[category].append(rec)
    print(f"  [{category}] {name}  ({len(df)} x {df.shape[1]})")
    return df

# ============================================================
# 1. GENE LENGTHS  (from any featureCounts .txt — shared annotation)
# ============================================================
print("\n== Gene lengths & annotation ==")
fc = sorted(glob.glob(os.path.join(SRC, "counts", "*.txt")))
fc = [f for f in fc if not f.endswith(".summary")]
gl = pd.read_csv(fc[0], sep="\t", comment="#", usecols=["Geneid", "Length"])
gl = gl.rename(columns={"Geneid": "Gene", "Length": "Length_bp"})
save(gl, "genes", "gene_lengths.csv")

annot = pd.read_csv(os.path.join(SRC, "metadata", "gene_annotation_table.csv"))
annot = save(annot, "genes", "gene_annotation.csv", parquet=True)

# ============================================================
# 2. EXPRESSION MATRICES
# ============================================================
print("\n== Expression matrices ==")
raw = pd.read_csv(os.path.join(SRC, "counts", "master_counts_matrix.csv"))
raw = norm_gene(raw)
save(raw, "expression", "counts_raw.csv", parquet=True)

shutil.copy(os.path.join(SRC, "counts", "filtered_counts_matrix.csv"),
            os.path.join(DATA, "expression", "counts_filtered.csv"))
_n_filt = pd.read_csv(os.path.join(DATA, "expression", "counts_filtered.csv"), nrows=0).shape[1] - 1
manifest["expression"].append({"file": "counts_filtered.csv", "rows": "—",
                               "note": f"low-QC samples removed ({_n_filt} samples kept)"})

for src_name, dst in [("deseq2_normalized_counts.csv", "counts_deseq2_normalized.csv"),
                      ("deseq2_vst_counts.csv", "counts_vst.csv"),
                      ("vst_batch_corrected.csv", "counts_vst_batch_corrected.csv"),
                      ("normalized_log2_counts.csv", "counts_log2.csv")]:
    p = os.path.join(SRC, "counts", src_name)
    if os.path.exists(p):
        d = norm_gene(pd.read_csv(p))
        save(d, "expression", dst, parquet=True)

# --- CPM and TPM from raw counts + gene lengths ---
mat = raw.set_index("Gene")
mat = mat.apply(pd.to_numeric, errors="coerce").fillna(0)
libsize = mat.sum(axis=0)
cpm = mat.divide(libsize, axis=1) * 1e6
cpm = cpm.reset_index()
save(cpm, "expression", "cpm.csv", parquet=True)

lens = gl.set_index("Gene")["Length_bp"].reindex(mat.index).replace(0, np.nan)
rpk = mat.divide(lens, axis=0)                       # reads per kilobase (per-bp here; constant cancels)
tpm = rpk.divide(rpk.sum(axis=0), axis=1) * 1e6
tpm = tpm.fillna(0).reset_index()
save(tpm, "expression", "tpm.csv", parquet=True)

# ============================================================
# 3. SAMPLE METADATA  +  QC METRICS
# ============================================================
print("\n== Sample metadata & QC ==")
meta = pd.read_csv(os.path.join(SRC, "metadata", "final_master_metadata.csv"))

# featureCounts QC aggregated from .summary files (prefer post-strand counts_requant & counts_new)
qc_rows = []
for samp in raw.columns[1:]:
    cand = [os.path.join(SRC, sub, f"{samp}.txt.summary")
            for sub in ("counts_requant", "counts_new", "counts")]
    f = next((p for p in cand if os.path.exists(p)), None)
    if not f:
        continue
    d = {}
    with open(f) as fh:
        for line in fh:
            if "\t" in line and not line.startswith("Status"):
                k, v = line.rstrip("\n").split("\t")
                d[k] = int(v)
    tot = sum(d.values())
    qc_rows.append({"Sample_ID": samp, "FC_Total": tot, "FC_Assigned": d.get("Assigned", 0),
                    "FC_Pct_Assigned": round(100*d.get("Assigned", 0)/tot, 2) if tot else 0,
                    "FC_Pct_Unmapped": round(100*d.get("Unassigned_Unmapped", 0)/tot, 2) if tot else 0,
                    "FC_Pct_NoFeature": round(100*d.get("Unassigned_NoFeatures", 0)/tot, 2) if tot else 0,
                    "FC_Pct_MultiMap": round(100*d.get("Unassigned_MultiMapping", 0)/tot, 2) if tot else 0,
                    "FC_Pct_Ambiguity": round(100*d.get("Unassigned_Ambiguity", 0)/tot, 2) if tot else 0})
qc = pd.DataFrame(qc_rows)
save(qc, "samples", "qc_metrics.csv")

# harmonized sample table
samples = meta.merge(qc, on="Sample_ID", how="left")
samples["In_Filtered_Matrix"] = samples["Sample_ID"].isin(
    pd.read_csv(os.path.join(SRC, "counts", "filtered_counts_matrix.csv"), nrows=0).columns[1:])
# friendly QC tier label
tier_map = {"Tier_A_Atlas_Ready": "A", "Tier_B_Usable": "B",
            "Tier_C_LowSignal": "C", "Tier_D_Host_Associated": "D"}
samples["QC_Tier"] = samples["QC_Class"].map(tier_map).fillna("NA")
save(samples, "samples", "sample_metadata.csv", parquet=True)

# design / comparison metadata
cmp = os.path.join(SRC, "metadata", "comparison_ready_metadata.csv")
if os.path.exists(cmp):
    save(pd.read_csv(cmp), "samples", "design_metadata.csv")

# ============================================================
# 4. DOWNSTREAM ANALYSIS TABLES  (grouped by theme)
# ============================================================
# (source_dir, source_file) -> dest name ; gene_norm flag for DESeq-style files
GROUPS = {
 "differential_expression": [
    ("results", "deseq2_host_vs_nonhost.csv", True),
    ("results", "deseq2_mouse_vs_pure.csv", True),
    ("results", "deseq2_host_vs_pure.csv", True),
    ("results", "deseq2_stress_vs_pure.csv", True),
    ("results", "deseq2_biofilm_vs_pure.csv", True),
    ("results", "deseq2_mouse_vs_human.csv", True),
    ("results", "annotated_deseq2_results.csv", False),
    ("results", "annotated_significant_degs.csv", False),
    ("results", "functional_annotated_degs.csv", False),
    ("results", "deg_overlap_summary.csv", False),
    ("results", "core_adaptive_genes.csv", False),
    ("results", "conserved_virulence_core.csv", False),
 ],
 "networks": [
    ("metadata", "gene_network_edges.csv", False),
    ("metadata", "network_hub_genes.csv", False),
    ("results", "optimized_regulatory_network.csv", False),
    ("results", "top_regulatory_hubs.csv", False),
    ("metadata", "regulatory_network_edges.csv", False),
    ("results", "host_specific_network.csv", False),
    ("results", "host_network_hubs.csv", False),
    ("results", "annotated_host_network_hubs.csv", False),
    ("results", "core_adaptive_network.csv", False),
    ("results", "core_network_centrality.csv", False),
 ],
 "modules": [
    ("metadata", "network_modules.csv", False),
    ("metadata", "annotated_network_modules.csv", False),
    ("metadata", "module_activity_matrix.csv", False),
    ("metadata", "module_activity_zscores.csv", False),
    ("metadata", "module_activity_by_class.csv", False),
    ("metadata", "differential_module_activation.csv", False),
    ("results", "adaptive_network_modules.csv", False),
    ("results", "adaptive_module_biology.csv", False),
    ("results", "module_function_identity.csv", False),
    ("results", "module_host_bias.csv", False),
    ("results", "functional_overrepresentation.csv", False),
 ],
 "adaptive_states": [
    ("results", "adaptive_state_scores.csv", False),
    ("results", "adaptive_state_class_means.csv", False),
    ("results", "adaptive_axis_statistics.csv", False),
    ("results", "adaptive_axis_summary.csv", False),
    ("results", "adaptive_transition_deltas.csv", False),
    ("results", "integrated_adaptive_model.csv", False),
 ],
 "drug_targets": [
    ("results", "drug_target_prioritization.csv", False),
    ("results", "high_confidence_drug_targets.csv", False),
    ("results", "high_priority_drug_targets.csv", False),
    ("results", "therapeutic_bottlenecks.csv", False),
    ("results", "final_target_ranking.csv", False),
    ("results", "final_target_rankings.csv", False),
    ("results", "master_regulators.csv", False),
    ("results", "top_virulence_targets.csv", False),
    ("results", "top_novel_targets.csv", False),
    ("results", "top_regulatory_targets.csv", False),
 ],
 "structures": [
    ("results", "structure_ready_targets.csv", False),
    ("results", "elite_docking_targets.csv", False),
    ("results", "alphafold_target_inventory.csv", False),
    ("results", "pdb_structure_queries.csv", False),
    ("results", "atpase_motif_analysis.csv", False),
    ("results", "structure_preparation_plan.csv", False),
    ("results", "antivirulence_ligand_classes.csv", False),
    ("results", "docking_strategy_table.csv", False),
    ("results", "manuscript_target_summary.csv", False),
 ],
}
for cat, items in GROUPS.items():
    print(f"\n== {cat} ==")
    for sub, fname, gnorm in items:
        p = os.path.join(SRC, sub, fname)
        if not os.path.exists(p):
            print(f"  [skip missing] {sub}/{fname}")
            continue
        save(pd.read_csv(p), cat, fname, gene_norm=gnorm)

# ============================================================
# 5. KEY FIGURES
# ============================================================
print("\n== Figures ==")
FIGS = [("metadata", "pca_plot.png"), ("metadata", "pca_by_class.png"),
        ("metadata", "sample_clustering_heatmap.png"), ("metadata", "gene_coexpression_network.png"),
        ("metadata", "module_activity_heatmap.png"), ("metadata", "regulatory_network.png"),
        ("results", "core_adaptive_network.png"), ("results", "host_specific_network.png"),
        ("results", "optimized_regulatory_network.png"), ("results", "functional_enrichment_heatmap.png"),
        ("results", "adaptive_state_scores_heatmap.png"), ("results", "adaptive_transition_heatmap.png")]
for sub, fname in FIGS:
    p = os.path.join(SRC, sub, fname)
    if os.path.exists(p):
        shutil.copy(p, os.path.join(PKG, "figures", fname))
        manifest["figures"].append(fname)
        print(f"  [figure] {fname}")

# ============================================================
# 6. MANIFEST
# ============================================================
with open(os.path.join(DATA, "MANIFEST.json"), "w") as f:
    json.dump(manifest, f, indent=2)
n = sum(len(v) for v in manifest.values())
print(f"\nDONE. {n} artifacts written. Manifest -> data/MANIFEST.json")
