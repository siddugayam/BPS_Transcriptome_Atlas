# 🧬 BPS Transcriptome Atlas

> 🌐 **Live Interactive Web Portal (v1.5.0):** https://siddugayam.github.io/BPS_Transcriptome_Atlas/  
> 📖 **Technical & KaTeX Mathematical Manual (Equations F1–F18):** https://siddugayam.github.io/BPS_Transcriptome_Atlas/manual.html  
> 🔌 **Static REST JSON v1 API (All 6,425 K96243 Genes):** https://siddugayam.github.io/BPS_Transcriptome_Atlas/api/v1/index.json  
> 📥 **Direct GitHub Release Assets (`bps_transcriptome_v1.5.0.db.gz` & Data Tarball):** https://github.com/siddugayam/BPS_Transcriptome_Atlas/releases/tag/v1.5.0  
> 📦 **Google Drive Release Mirror:** https://drive.google.com/drive/folders/1Ydozb6S0UQMJqrKxLtBcCmOgWrFVK-Gn

**A unified, public, queryable database of the *Burkholderia pseudomallei* (BPS) transcriptome
across public RNA-seq studies — from raw expression to drug targets.**

*Burkholderia pseudomallei* is the causative agent of melioidosis, a severe and frequently
fatal infection with high intrinsic antibiotic resistance. This resource harmonises **212
public RNA-seq runs** across **18 BioProjects** into a single, documented, analysis-ready atlas:
expression matrices, differential expression, co-expression networks, functional modules,
adaptive-state scores, prioritised drug targets, and a GPU-computed transcriptome map.

> Everything is bundled in one **SQLite database** (`database/bps_transcriptome.db`, ~195 MB),
> mirrored as flat **CSV/Parquet** files under `data/`, explorable in a **Jupyter notebook**
> and an interactive **Streamlit web app**.

---

## 📦 What's inside

```
BPS_Transcriptome_Atlas/
├── README.md                     ← you are here
├── database/
│   └── bps_transcriptome.db      ← the whole atlas in one SQLite file (88 tables, FTS5 search, 3 views)
├── data/                         ← same content as flat files, grouped by theme
│   ├── expression/   raw counts, CPM, TPM, DESeq2-normalised, VST, batch-corrected VST (CSV + Parquet)
│   ├── samples/      harmonised metadata + QC metrics for every run
│   ├── genes/        gene catalogue + lengths + UniProt biochemistry/Rhea/cofactors + GO terms
│   ├── annotation/   AMR (CARD) / virulence (VFDB) / ortholog homology flags
│   ├── differential_expression/  DESeq2 results, 6 contrasts (incl. mouse_vs_pure)
│   ├── networks/     co-expression, regulatory & STRING (2,052) PPI edge lists
│   ├── modules/      module assignments + activity + GO/KEGG enrichment
│   ├── adaptive_states/  per-sample adaptive-axis scores
│   ├── drug_targets/ scorecard + ChEMBL (847 MIC/IC50/Ki) + RDKit CNS MPO/eNTRY + QikProp 3D ADMET
│   ├── structures/   333 RCSB PDBs + InterPro/InterPro-N + AlphaFold PAE + Foldseek + SiteMap & Glide SP
│   ├── clinical/     23 ClinicalTrials.gov trials + 23 openFDA SPL labels + 27 PubChem pharmacology monographs
│   ├── host_response/ 604 Reactome host immune pathways + 32 Open Targets/HPA host-directed therapy targets
│   ├── literature/   268 Europe PMC + PubMed curated translational melioidosis papers
│   └── atlas/        UMAP embeddings + clusters (samples & genes)
├── notebooks/
│   └── BPS_Transcriptome_Atlas.ipynb   ← the guided "Python book" (runnable, with figures)
├── webapp/
│   └── app.py                    ← interactive Streamlit explorer
├── pipeline/
│   ├── scripts/                  ← the full analysis pipeline (Python + R)
│   └── run_pipeline.sh           ← reproduce all analysis outputs from counts
├── build/                        ← scripts that assemble this package (01→05)
├── figures/                      ← key static figures
└── docs/                         ← METHODS, DATA_DICTIONARY, DATABASE_SCHEMA, QC_REPORT, DEPLOYMENT
```

---

## 🚀 Quick start

### Option A — explore interactively (web app)
```bash
cd BPS_Transcriptome_Atlas
pip install -r webapp/requirements.txt
streamlit run webapp/app.py        # → http://localhost:8501
```

### Option B — the guided notebook
```bash
pip install -r build/requirements.txt
jupyter lab notebooks/BPS_Transcriptome_Atlas.ipynb
```

### Option C — query the database directly
```python
import sqlite3, pandas as pd
con = sqlite3.connect("database/bps_transcriptome.db")

# Everything known about one gene (the T3SS ATPase SctN)
pd.read_sql("SELECT * FROM v_gene_summary WHERE Gene='BPS_RS26365'", con)

# Host-induced, central, druggable targets (Target Scorecard 0–100)
pd.read_sql("""SELECT Gene, Gene_Name, Product, host_log2FC, Target_Priority, Target_Tier
               FROM v_gene_summary
               WHERE host_log2FC > 2 AND Target_Priority IS NOT NULL
               ORDER BY Target_Priority DESC LIMIT 20""", con)
```

```bash
# or from the shell
sqlite3 database/bps_transcriptome.db "SELECT table_name, n_rows FROM _tables;"
```

### Option D — REST API (programmatic access)
```bash
pip install fastapi "uvicorn[standard]"
uvicorn webapp.api:app --port 8000        # interactive docs at http://localhost:8000/docs
# e.g.  GET /genes/BPS_RS26365 · /genes/search?q=gyrase · /drug-targets?known_only=true · /in-host
```

### Option E — Zero-server static web portal (GitHub Pages / offline)
Open `site/index.html` directly in any browser (or visit https://siddugayam.github.io/BPS_Transcriptome_Atlas/) for the 7-tab zero-server scientific web server featuring bundled `3Dmol.js` + 115 offline Glide SP docked ligand poses (`site/struct3d/`), bundled `KaTeX` equations (`F1–F18`) & `site/manual.html`, 212-run Sample & 12-cluster Gene UMAPs, 6-contrast Volcano/MA plotter, GSEA leading-edge & ssGSEA explorers, 3-layer STRING/TF/co-expression networks, 145 genomic islands, AMR dual-role workbench, Prime MM-GBSA vs. human `ATP5F1B` selectivity, 165 RDKit 2D chemical depictions for QSAR/SALI/MMPA & CNS MPO pharmacology, client-side exact hypergeometric ORA enrichment, in-browser SQL `SELECT` console, and all 6,425 per-gene static REST JSON endpoints (`site/api/v1/genes/{BPS_RS*}.json`).

---

## 🔬 The dataset at a glance

| | |
|---|---|
| **Organism** | *Burkholderia pseudomallei* (reference: K96243, NCBI locus tags `BPS_RS*`) |
| **Samples** | 212 RNA-seq runs (SRA/ENA), 18 BioProjects |
| **Genes** | 6,375 quantified (6,425 annotated) |
| **Conditions** | pure culture, stress response, biofilm, mutant panels, mouse in-vivo infection & ex-vivo human serum |
| **Contrasts** | 6 DESeq2 contrasts: host vs non-host, mouse (in-vivo) vs pure, human-serum/stress/biofilm vs pure, mouse vs human-serum |
| **Annotation** | UniProt acc + curated names/function, EC, GO, KEGG, Pfam/InterPro for ~5,000 genes; FTS5 search |
| **Cross-species targets** | validated drug-target families (gyrase→fluoroquinolones, T3SS/T6SS→anti-virulence…), ChEMBL/DrugBank, orthologs in *P. aeruginosa / E. coli / M. tuberculosis / B. mallei* (broad-spectrum) |
| **Structural & ADMET (Schrödinger)** | PrepWizard + SiteMap pocket druggability (`sctN` `Dscore = 1.18`), Glide SP + Prime MM-GBSA ($\Delta G_{\text{bind}}$ & human `ATP5F1B` selectivity counter-screen), LigPrep + QikProp 3D ADMET (22 drugs/probes) |
| **QSAR & SAR Cliffs** | Scaffold-split QSAR benchmarks (`pKi_CanB`, `pKi_CanG`, `pActivity_Mip`, `pMIC_WholeCell`), Tukey HSD tiering, and Hussain-Rea MMPA / SALI activity cliffs across 183 ChEMBL compounds |
| **In-host program** | 2,515 genes BPS significantly up-regulates inside the host (`padj < 0.05 & log2FC > 1`) + KEGG/GO enrichment (siderophores, quorum sensing, ABC transporters, secretion) |
| **AMR / virulence** | 104 CARD resistance + 534 VFDB virulence homologs flagged |
| **Compute** | featureCounts → DESeq2 (R) → Python network/module/adaptive/target analysis; GPU (A4000) atlas; UniProt/KEGG/CARD/VFDB enrichment |

### ⚠️ Read the QC tier before using a sample
Read counts were re-quantified per sample with auto-detected strandedness/layout (mean assignment
44.9 % → **77.0 %**; 58 samples rescued). Each sample carries a `QC_Tier`:

| Tier | Meaning | % reads assigned | n |
|------|---------|------------------|---|
| **A** | Atlas-ready (clean pure culture / mutant) | 70–95 % | 171 |
| **B** | Usable | 31–70 % | 30 |
| **C** | Low signal | 12–19 % | 3 |
| **D** | Host-associated (*in-vivo*; mostly host RNA) | 0–9 % | 8 |

Tier D samples are **biologically meaningful, not failures** — they are infection samples where
most reads are host (mouse/human). See [`docs/QC_REPORT.md`](docs/QC_REPORT.md).

---

## 🧪 Reproducibility

- **Analysis pipeline:** `pipeline/run_pipeline.sh` regenerates every analysis table from the
  count matrices (DESeq2 in R → ~60 Python steps). See [`docs/METHODS.md`](docs/METHODS.md).
- **Package build:** `build/build_all.sh` (`01..39_*.py`) curates the outputs → flat files → SQLite → atlas → enrichment/scorecard/AMR → docs (run from the upstream working tree; see [`STANDALONE_NOTE.md`](STANDALONE_NOTE.md)).
- **Provenance:** `data/MANIFEST.json` lists every artifact; `_tables` table documents every DB table.

```bash
# full package build from the upstream project root (contains counts/ metadata/ results/)
bash BPS_Transcriptome_Atlas/build/build_all.sh
```

---

## 📖 Documentation

| Doc | Contents |
|-----|----------|
| [`docs/DATA_DESCRIPTOR.md`](docs/DATA_DESCRIPTOR.md) | **Start here** — citable overview: abstract, methods, records, validation, limitations |
| [`docs/METHODS.md`](docs/METHODS.md) | Full analysis methodology & pipeline order |
| [`docs/DATA_DICTIONARY.md`](docs/DATA_DICTIONARY.md) | Every flat file, row/column counts |
| [`docs/DATABASE_SCHEMA.md`](docs/DATABASE_SCHEMA.md) | Every table/view + columns (auto-generated) |
| [`docs/QC_REPORT.md`](docs/QC_REPORT.md) | Quality control findings & the tier system |
| [`docs/DEPLOYMENT.md`](docs/DEPLOYMENT.md) | Hosting the web resource (Docker, Streamlit Cloud) |

---

## 📝 Citation & licence

This atlas **re-analyses public data**. If you use it, please cite **both** this resource **and the
original BioProjects** (listed in the `studies` table / Overview page). Underlying sequence data
remain under their original repository terms. The derived tables, code and documentation here are
provided for research use.

*Built as an open scientific resource for the melioidosis / Burkholderia research community.*
