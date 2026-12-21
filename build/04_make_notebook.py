#!/usr/bin/env python3
"""
04_make_notebook.py — Generate the comprehensive "Python book"
(notebooks/BPS_Transcriptome_Atlas.ipynb): loads the SQLite database and walks
through the entire Burkholderia pseudomallei transcriptome atlas — dataset,
QC, expression, differential expression, networks/modules, adaptive states,
drug targets, structures, and the UMAP atlas — with runnable code + figures.

    python3 BPS_Transcriptome_Atlas/build/04_make_notebook.py
"""
import os
import nbformat as nbf
from nbformat.v4 import new_notebook, new_markdown_cell, new_code_cell

PKG = os.getcwd() if os.path.exists("database/bps_transcriptome.db") else os.path.join(os.getcwd(), "BPS_Transcriptome_Atlas")
OUT = os.path.join(PKG, "notebooks", "BPS_Transcriptome_Atlas.ipynb")

cells = []
def md(t): cells.append(new_markdown_cell(t))
def code(t): cells.append(new_code_cell(t))

md("""# 🧬 *Burkholderia pseudomallei* Transcriptome Atlas

**A unified, queryable database of the *B. pseudomallei* (BPS) transcriptome across public RNA-seq studies.**

This notebook is the guided tour of the atlas. Everything you see here is read from a single
self-contained SQLite database (`database/bps_transcriptome.db`) that bundles:

| Layer | What it contains |
|-------|------------------|
| **Expression** | Raw counts, CPM and TPM for 6,375 genes × 212 samples |
| **Samples** | Harmonised metadata + 4-tier QC for every SRA/ENA run, across 18 BioProjects |
| **Differential expression** | DESeq2 results for 6 biological contrasts |
| **Networks & modules** | Co-expression / regulatory / STRING PPI networks and functional modules |
| **Adaptive states** | Per-sample activity of 6 adaptive axes (transport, secretion, stress…) |
| **Drug targets & Essentiality** | Target Scorecard (`88` tables total), UniProt biochemistry/Rhea (`gene_biochemistry_xrefs`), experimental K96243 essentiality (`PMC3950516`), RDKit CNS MPO/eNTRY & ChEMBL QSAR/SALI |
| **Structures & MM-GBSA** | 333 RCSB PDBs, InterPro-N, AlphaFold PAE, Foldseek, SiteMap, Glide SP & Prime MM-GBSA human `ATP5F1B` selectivity |
| **Clinical & Host** | 23 ClinicalTrials.gov trials, 23 US openFDA SPL labels, 27 PubChem monographs, 32 Open Targets/HPA host-directed therapy targets, 268 Europe PMC/PubMed papers |
| **Atlas** | GPU-computed UMAP embeddings + clusters of samples and genes |

> Built from already-aligned featureCounts tables (B. pseudomallei K96243 reference, NC_006350/NC_006351).
> See `docs/METHODS.md` and `docs/QC_REPORT.md` for full provenance.
""")

md("## 0 · Setup — connect to the database")
code("""import os, sqlite3
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
pd.set_option("display.max_columns", 60); pd.set_option("display.width", 160)

# locate the DB whether we run from notebooks/ or the package root
CAND = ["../database/bps_transcriptome.db", "database/bps_transcriptome.db",
        "BPS_Transcriptome_Atlas/database/bps_transcriptome.db"]
DB = next((p for p in CAND if os.path.exists(p)), CAND[0])
con = sqlite3.connect(DB)
def q(sql, **kw): return pd.read_sql(sql, con, **kw)
print("Connected:", DB)
q("SELECT table_name, n_rows, n_cols, description FROM _tables ORDER BY table_name")""")

md("""## 1 · Dataset overview

The atlas aggregates **212 RNA-seq runs** spanning pure-culture, stress, biofilm, mutant and
*in-vivo* infection conditions. Each row in `samples` is one sequencing run with its SRA/ENA
accessions, study, condition class and QC tier.""")
code("""samples = q("SELECT * FROM samples")
print("Samples:", len(samples), "| Studies:", samples.study_accession.nunique(),
      "| Genes:", q("SELECT COUNT(*) n FROM genes").n[0])
display(q('''SELECT Study_Class, COUNT(*) AS n,
                   ROUND(AVG(Assignment_Rate),1) AS mean_assign_pct
            FROM samples GROUP BY Study_Class ORDER BY n DESC'''))

fig, ax = plt.subplots(1, 2, figsize=(14, 4.5))
samples.Study_Class.value_counts().plot.bar(ax=ax[0], color="#3b7dd8")
ax[0].set_title("Samples per condition class"); ax[0].set_ylabel("runs")
samples.groupby("study_accession").size().sort_values().plot.barh(ax=ax[1], color="#6aa84f")
ax[1].set_title("Samples per BioProject"); ax[1].set_xlabel("runs")
plt.tight_layout(); plt.show()""")

md("""## 2 · Quality control — read the QC tier before you use a sample ⚠️

featureCounts assignment rate is **bimodal**. Reads either map well to the bacterial genome
(*Tier A*, ~70–95 % assigned) or barely at all. Crucially, the low-assignment samples are **not
all technical failures** — many are *in-vivo* infection samples where most RNA is **host
(mouse/human)**, so little maps to the *B. pseudomallei* genome. This is the biological signal
behind the host-vs-non-host contrast.

| Tier | Meaning | Assignment |
|------|---------|------------|
| **A** `Atlas_Ready` | clean pure-culture / mutant | 72–95 % |
| **B** `Usable` | usable, moderate depth | 27–46 % |
| **C** `LowSignal` | low bacterial signal | 5–10 % |
| **D** `Host_Associated` | host-dominated *in-vivo* | 0–5 % |
""")
code("""display(q('''SELECT QC_Tier, COUNT(*) n, ROUND(MIN(Assignment_Rate),1) min_a,
                     ROUND(AVG(Assignment_Rate),1) mean_a, ROUND(MAX(Assignment_Rate),1) max_a
              FROM samples GROUP BY QC_Tier ORDER BY QC_Tier'''))

fig, ax = plt.subplots(1, 2, figsize=(14, 4.3))
ax[0].hist(samples.Assignment_Rate, bins=30, color="#d8843b"); ax[0].set_title("Assignment-rate distribution (bimodal)")
ax[0].set_xlabel("% reads assigned to genes"); ax[0].set_ylabel("samples")
for t, g in samples.groupby("QC_Tier"):
    ax[1].scatter(g.FC_Pct_Unmapped, g.FC_Pct_Assigned, label=f"Tier {t}", alpha=.75, s=30)
ax[1].set_xlabel("% unmapped (→host/contam)"); ax[1].set_ylabel("% assigned"); ax[1].set_title("Mapping vs assignment by tier"); ax[1].legend()
plt.tight_layout(); plt.show()""")

md("""## 3 · Expression explorer

Expression is stored long-format (`expression`: Gene × Sample with `count_raw`, `cpm`, `tpm`).
Use **TPM** for cross-sample comparison. Example: the Type-III secretion ATPase **SctN**
(`BPS_RS26365`) — a virulence factor induced inside the host.""")
code("""GENE = "BPS_RS26365"   # SctN, T3SS ATPase
info = q(f"SELECT Gene, Gene_Name, Product, Protein_ID, Length_bp FROM genes WHERE Gene='{GENE}'")
display(info)
expr = q(f'''SELECT e.tpm, s.Study_Class FROM expression e
             JOIN samples s ON e.Sample_ID=s.Sample_ID WHERE e.Gene='{GENE}' ''')
order = expr.groupby("Study_Class").tpm.median().sort_values().index
fig, ax = plt.subplots(figsize=(9, 4.5))
ax.boxplot([expr[expr.Study_Class==c].tpm for c in order], labels=order, vert=True)
ax.set_ylabel("TPM"); ax.set_title(f"{info.Gene_Name[0] or GENE} expression by condition"); plt.xticks(rotation=20)
plt.tight_layout(); plt.show()

print("Top 10 most highly expressed genes (median TPM):")
display(q('''SELECT e.Gene, g.Product, ROUND(AVG(e.tpm),1) mean_tpm
             FROM expression e JOIN genes g ON e.Gene=g.Gene
             GROUP BY e.Gene ORDER BY mean_tpm DESC LIMIT 10'''))""")

md("""## 4 · Differential expression

DESeq2 results for every contrast live in `differential_expression` (long, keyed by `contrast`).
The flagship contrast is **host vs non-host**.""")
code("""print("Significant DEGs (padj<0.05 & |log2FC|>1) per contrast:")
display(q('''SELECT contrast, COUNT(*) total,
        SUM(CASE WHEN padj<0.05 AND ABS(log2FoldChange)>1 THEN 1 ELSE 0 END) sig
        FROM differential_expression GROUP BY contrast'''))

de = q("SELECT * FROM differential_expression WHERE contrast='host_vs_nonhost' AND padj IS NOT NULL")
de["neglog10padj"] = -np.log10(de.padj.clip(lower=1e-300))
sig = (de.padj<0.05) & (de.log2FoldChange.abs()>1)
fig, ax = plt.subplots(figsize=(8.5, 5.5))
ax.scatter(de.log2FoldChange[~sig], de.neglog10padj[~sig], s=6, c="#bbbbbb", alpha=.5)
ax.scatter(de.log2FoldChange[sig], de.neglog10padj[sig], s=8, c="#cc3333", alpha=.6)
ax.axhline(-np.log10(0.05), ls="--", c="k", lw=.6); ax.axvline(1, ls="--", c="k", lw=.6); ax.axvline(-1, ls="--", c="k", lw=.6)
ax.set_xlabel("log2 fold-change (host / non-host)"); ax.set_ylabel("-log10 padj")
ax.set_title("Host vs non-host volcano"); plt.tight_layout(); plt.show()

print("Top host-induced genes:")
display(q('''SELECT Gene, Product, ROUND(log2FoldChange,2) log2FC, padj, DE_Class
             FROM deg_annotated WHERE DE_Class='Host_Upregulated'
             ORDER BY log2FoldChange DESC LIMIT 12'''))""")

md("""## 5 · Co-expression networks & functional modules

Genes are organised into co-expression **modules** and a regulatory network. `modules` maps
each gene to a module; `coexpression_edges` / `regulatory_edges` hold the wiring.""")
code("""print("Network sizes:")
for t in ["coexpression_edges","regulatory_edges","host_specific_edges","core_adaptive_edges"]:
    print(f"  {t:22s}: {q(f'SELECT COUNT(*) n FROM {t}').n[0]:>7,} edges")
print("\\nLargest co-expression modules:")
display(q('''SELECT Module, COUNT(*) n_genes FROM modules GROUP BY Module ORDER BY n_genes DESC LIMIT 8'''))
print("Functional overrepresentation among core adaptive genes:")
display(q("SELECT * FROM functional_overrepresentation ORDER BY FDR"))""")

md("""## 6 · Adaptive states

Each sample is scored along 6 **adaptive axes** (mean VST expression of curated gene sets).
`adaptive_state_scores` holds per-sample scores; the heatmap shows the average state per class.""")
code("""ax_cols = ["Transport","Secretion","Stress","Membrane","Motility","Regulation"]
asc = q("SELECT * FROM adaptive_state_scores")
present = [c for c in ax_cols if c in asc.columns]
M = asc.groupby("Study_Class")[present].mean()
fig, ax = plt.subplots(figsize=(8, 4.2))
im = ax.imshow(M.values, cmap="coolwarm", aspect="auto")
ax.set_xticks(range(len(present))); ax.set_xticklabels(present, rotation=30, ha="right")
ax.set_yticks(range(len(M))); ax.set_yticklabels(M.index)
fig.colorbar(im, label="mean axis score"); ax.set_title("Adaptive-state axes by condition class")
plt.tight_layout(); plt.show()
display(M.round(2))""")

md("""## 7 · Drug targets

The pipeline ranks **host-induced, network-central, druggable virulence genes**. `final_target_ranking`
is the composite ranking; `elite_docking_targets` is the structure-ready short-list.""")
code("""print("Drug-target tiers:")
display(q('''SELECT Target_Tier, COUNT(*) n FROM drug_target_prioritization GROUP BY Target_Tier ORDER BY n DESC'''))
print("\\nElite docking candidates (structure-ready virulence ATPases):")
display(q('''SELECT Gene, Protein_ID, Product, ROUND(Final_Target_Score,1) score
             FROM elite_docking_targets ORDER BY Final_Target_Score DESC'''))""")

md("""## 7b · Functional annotation (UniProt / GO / KEGG)

Every gene is cross-referenced to **UniProt** (accession, curated names, function, EC), **GO**,
**KEGG pathways**, **Pfam/InterPro** domains, plus **AMR (CARD)** and **virulence (VFDB)** flags
and **orthology** to other pathogens. Free-text search is available via an FTS5 index.""")
code("""g = q("SELECT * FROM v_gene_summary WHERE Gene='BPS_RS26365'").iloc[0]
print("UniProt:", g.UniProt, "| EC:", g.EC_Number, "| KEGG:", g.KEGG, "| Pfam:", g.Pfam)
print("Virulence:", bool(g.Is_Virulence), "| Broad-spectrum:", bool(g.Broad_Spectrum),
      "| family:", g.Druggable_Family)
print("\\nAnnotation coverage across the genome:")
display(q('''SELECT
  SUM(UniProt IS NOT NULL) AS with_uniprot, SUM(EC_Number IS NOT NULL) AS with_EC,
  SUM(Pfam IS NOT NULL) AS with_Pfam, SUM(Is_AMR) AS AMR, SUM(Is_Virulence) AS virulence,
  SUM(Broad_Spectrum) AS broad_spectrum FROM genes'''))
print("\\nFull-text search 'gyrase':")
display(q("SELECT s.Gene, g.Gene_Name_Final, g.Product_Final FROM gene_search s "
          "JOIN genes g ON s.Gene=g.Gene WHERE gene_search MATCH 'gyrase' LIMIT 5"))""")

md("""## 7c · Cross-species known drug targets

Prioritised targets are mapped to **validated antibacterial / anti-virulence target families**
(e.g. DNA gyrase → fluoroquinolones; T3SS/T6SS → anti-virulence) and to conserved orthologs,
giving cross-species, structure-aware drug-target evidence.""")
code("""display(q('''SELECT Druggable_Family, Known_Drug_Class, COUNT(*) n
             FROM drug_target_crossref WHERE Druggable_Family IS NOT NULL
             GROUP BY Druggable_Family ORDER BY n DESC'''))
print("Broad-spectrum, virulence-associated, host-induced targets:")
display(q('''SELECT Gene, Product_Final, Conservation_breadth, Druggable_Family
             FROM drug_target_crossref
             WHERE Broad_Spectrum=1 AND Is_Virulence=1 ORDER BY Priority_Index DESC LIMIT 10'''))""")

md("""## 7d · Pathogen-in-host program

The genes *B. pseudomallei* switches **on inside the host** (host vs non-host up-regulated),
with their pathway enrichment — the transcriptional logic of infection.""")
code("""display(q("SELECT Gene, Gene_Name, Product, log2FoldChange, Is_Virulence "
          "FROM v_in_host_program WHERE Is_Virulence=1 LIMIT 10"))
print("Pathways enriched in the in-host programme:")
display(q('''SELECT pathway_name, k_overlap, n_term, FDR FROM kegg_enrichment
             WHERE gene_set='in_host_upregulated' ORDER BY FDR LIMIT 8'''))""")

md("""## 8 · The transcriptome atlas (GPU UMAP)

`atlas_samples` and `atlas_genes` hold UMAP coordinates + clusters computed on the A4000 GPU
(PCA/correlation in cupy). Samples separate by biological condition; genes by co-expression.""")
code("""sa = q("SELECT * FROM atlas_samples"); ga = q("SELECT * FROM atlas_genes")
fig, ax = plt.subplots(1, 3, figsize=(20, 5.6))
for k, g in sa.groupby("Study_Class"):
    ax[0].scatter(g.UMAP1, g.UMAP2, s=45, alpha=.8, label=k)
ax[0].set_title("Samples — condition"); ax[0].legend(fontsize=7)
for k, g in sa.groupby("QC_Tier"):
    ax[1].scatter(g.UMAP1, g.UMAP2, s=45, alpha=.8, label=f"Tier {k}")
ax[1].set_title("Samples — QC tier"); ax[1].legend(fontsize=7)
for k, g in ga.groupby("Gene_Cluster"):
    ax[2].scatter(g.UMAP1, g.UMAP2, s=7, alpha=.6)
ax[2].set_title("Genes — co-expression clusters")
for a in ax: a.set_xlabel("UMAP1"); a.set_ylabel("UMAP2")
plt.tight_layout(); plt.show()""")

md("""## 8b · Gene-cluster identities

Each gene-atlas cluster (GC1…GC12) is labelled by its enriched function (local GO/KEGG
over-representation) — "what does this co-expression neighbourhood do".""")
code("""display(q("SELECT Gene_Cluster, n_genes, label, top_kegg FROM atlas_gene_clusters"))
display(q("SELECT Module, n_genes, label FROM module_summary"))""")

md("""## 8c · Host, infection source & study design""")
code("""display(q("SELECT Specimen_Context, COUNT(*) n FROM samples GROUP BY Specimen_Context ORDER BY n DESC"))
display(q("SELECT Host_Organism, COUNT(*) n FROM samples GROUP BY Host_Organism"))
display(q('''SELECT study_accession, context, host, n_control, n_case, comparable
             FROM study_design ORDER BY n_samples DESC LIMIT 8'''))""")

md("""## 8d · Antimicrobial resistance (AMR)""")
code("""display(q('''SELECT g.Gene, g.Gene_Name_Final AS Symbol, g.AMR_hit AS CARD_determinant,
             d.log2FoldChange AS host_log2FC FROM genes g LEFT JOIN deg_annotated d ON g.Gene=d.Gene
             WHERE g.Is_AMR=1 ORDER BY d.log2FoldChange DESC LIMIT 12'''))
print("Antibiotic-exposure samples:", len(q("SELECT 1 FROM samples WHERE Antibiotic IS NOT NULL")))""")

md("""## 8e · Translational, Clinical, Biochemistry & Structural Layers (v1.3.0–v1.5.0)

ClinicalTrials.gov melioidosis/ARV-1801 studies, official US openFDA SPL drug labels, genome-wide UniProt biochemistry (`gene_biochemistry_xrefs`), RDKit CNS MPO / Gram-negative eNTRY drug profiles, 333 experimental RCSB PDB structures, Open Targets / HPA host-directed therapy targets, and 268 Europe PMC / PubMed papers.""")
code("""display(q("SELECT nct_id, phase, overall_status, enrollment, matched_atlas_drugs, brief_title FROM clinical_trials ORDER BY enrollment DESC LIMIT 8"))
display(q("SELECT compound, generic_name, application_number, route, has_boxed_warning, pharm_class_moa FROM openfda_drug_labels LIMIT 10"))
display(q("SELECT Gene, Symbol, UniProt, EC_Number, Rhea_IDs, Cofactors, Metabolic_Pathway FROM gene_biochemistry_xrefs WHERE Gene IN ('BPS_RS26365','BPS_RS23870','BPS_RS19195','BPS_RS01955')"))
display(q("SELECT compound, category, ROUND(CNS_MPO,2) CNS_MPO, ROUND(QED,2) QED, gram_neg_entry_favorable, PAINS_alerts FROM medchem_descriptors ORDER BY CNS_MPO DESC LIMIT 10"))
display(q("SELECT pdb_id, Symbol, Gene, ROUND(Target_Priority,1) Target_Priority, resolution_A, bound_ligands FROM experimental_pdb_structures WHERE bound_ligands IS NOT NULL ORDER BY Target_Priority DESC LIMIT 10"))
display(q("SELECT human_symbol, functional_role, max_clinical_phase, known_hdt_drugs, ROUND(mouse_mean_tpm,1) mouse_tpm FROM host_directed_targets ORDER BY mouse_mean_tpm DESC LIMIT 8"))
print("Curated Europe PMC + PubMed papers:", q("SELECT COUNT(*) n FROM curated_literature").n[0])""")

md("""## 8f · Experimental Essentiality, Prime MM-GBSA Selectivity & QSAR/SALI (v1.4.0)

Experimental K96243 essentiality (`PMC3950516`), Schrödinger Prime MM-GBSA counter-screening against
human mitochondrial F1-ATPase (`ATP5F1B`), and scaffold-split ChEMBL QSAR + SALI activity cliffs.""")
code("""display(q("SELECT essential_experimental, essential_in_silico, COUNT(*) n FROM essential_genes GROUP BY 1,2"))
sel = q('''SELECT Target_Symbol, Compound, MMGBSA_dG_Bind_kcal_mol, Human_ATP5F1B_dG_Bind_kcal_mol,
                  ddG_Selectivity_vs_ATP5F1B, Selectivity_Window
           FROM schrodinger_mmgbsa_selectivity
           WHERE Target_Symbol<>'ATP5F1B_human'
           ORDER BY ddG_Selectivity_vs_ATP5F1B DESC LIMIT 12''')
display(sel)

fig, ax = plt.subplots(figsize=(8, 4.2))
top_sel = sel.head(10).iloc[::-1]
ax.barh(top_sel["Target_Symbol"] + " · " + top_sel["Compound"], top_sel["ddG_Selectivity_vs_ATP5F1B"], color="#0E7490")
ax.axvline(3.0, color="#b06000", linestyle="--", linewidth=1, label="Selectivity threshold (+3 kcal/mol)")
ax.set_xlabel("ΔΔG Selectivity vs Human ATP5F1B (kcal/mol)")
ax.set_title("Top Bacterial-Selective Hits (Prime MM-GBSA Counter-Screen)")
ax.legend(frameon=False); plt.tight_layout(); plt.show()

display(q("SELECT Target, Feature_Set, Model, ROUND(Train_CV_R2,3) CV_R2, ROUND(Test_R2,3) Test_R2, ROUND(Test_RMSE,3) Test_RMSE FROM qsar_model_benchmarks GROUP BY Target HAVING Train_CV_R2=MAX(Train_CV_R2)"))
display(q("SELECT Endpoint, Compound_1, Compound_2, ROUND(Delta_Activity,2) dAct, ROUND(Similarity,3) Sim, ROUND(SALI,1) SALI FROM sali_activity_cliffs ORDER BY SALI DESC LIMIT 8"))""")

md("""## 9 · Query recipes

The whole resource is plain SQL. A few patterns to build on:""")
code('''# (a) one gene, everything we know about it
display(q("SELECT * FROM v_gene_summary WHERE Gene='BPS_RS19195'").T)

# (b) host-induced AND central AND druggable (Target Scorecard 0-100)
display(q("""SELECT v.Gene, v.Gene_Name, v.Product, v.host_log2FC, v.core_centrality, v.Target_Priority, v.Target_Tier
            FROM v_gene_summary v
            WHERE v.host_log2FC > 2 AND v.Target_Priority IS NOT NULL
            ORDER BY v.Target_Priority DESC LIMIT 10"""))

# (c) expression matrix for a gene set (pivot)
genes = ("BPS_RS26365","BPS_RS19195","BPS_RS27110")
m = q(f"""SELECT Gene, Sample_ID, tpm FROM expression WHERE Gene IN {genes}""")
display(m.pivot(index="Gene", columns="Sample_ID", values="tpm").iloc[:, :6])''')

md("""## 10 · How to use & cite

- **Programmatic:** open `database/bps_transcriptome.db` with any SQLite client / `pandas.read_sql`.
- **Flat files:** every table is also under `data/**` as CSV (+ Parquet for big matrices).
- **Interactive:** launch the web explorer — `streamlit run webapp/app.py`.
- **Reproduce:** `pipeline/run_pipeline.sh` regenerates all analysis outputs from counts; `build/*.py` rebuilds this package.

See `README.md`, `docs/DATA_DICTIONARY.md` and `docs/DATABASE_SCHEMA.md` for full documentation.

*This atlas reuses public RNA-seq data; cite the original BioProjects (see `studies` table) alongside this resource.*
""")
code("""con.close()
print("End of tour — database connection closed.")""")

nb = new_notebook(cells=cells, metadata={
    "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
    "language_info": {"name": "python"}})
with open(OUT, "w") as f:
    nbf.write(nb, f)
print("Wrote", OUT, "with", len(cells), "cells")
