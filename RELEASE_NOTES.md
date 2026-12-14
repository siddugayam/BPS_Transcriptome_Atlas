# Release notes

## v1.0.0 — 2026-06-14
First public release of the **BPS Transcriptome Atlas**.

- 173 RNA-seq runs from 16 public BioProjects, aligned to *B. pseudomallei* K96243.
- Expression (raw / CPM / TPM / DESeq2-normalised / VST); 5 DESeq2 contrasts.
- Co-expression & regulatory networks; functional modules; adaptive-state scores.
- Pathogen-in-host programme; antimicrobial-resistance (CARD) & virulence (VFDB) flags;
  cross-species conservation; prioritised drug targets with known-drug-family cross-references.
- Full annotation: UniProt, GO, KEGG, Pfam/InterPro; FTS5 search.
- GPU-computed sample & gene UMAP atlases with functionally-labelled clusters.
- Single SQLite database (30+ tables + views), flat CSV/Parquet, guided notebook,
  Streamlit web app, FastAPI REST API.

Known limitations: infection body-site granularity is rarely recorded upstream; per-study
control/case auto-classification is approximate (use the Differential Expression contrasts);
AMR flags are sequence-homology predictions, not phenotypes.

## v1.1.0 — 2026-06-15
- **Data correctness:** per-sample strandedness/layout re-quantification (mean read assignment 45%→76%; atlas-ready samples 69→137; 58 rescued). Study **batch-effect correction** (limma) for the sample atlas.
- **Clinician-friendly UI:** tabbed per-gene "target report" (Summary / Expression / Structure & sites / Regulation & network / Targeting & drugs / Function), plain-English glossary, blanks shown as "—".
- **New data layers:** interactive 3D AlphaFold structure viewer + PDB links; protein binding/active sites, PTMs, signal peptide/transmembrane, subcellular location & druggability (UniProt); transcription-factor regulators per gene; curated melioidosis **drug catalogue** + gene→drug links; **predicted operons**; genomic/operon context; co-expressed-gene and bulk-lookup tools.
- Deployment: Docker (app + API), Zenodo deposit metadata.

## v1.2.0 — 2026-06-18
- **Expanded to 212 samples / 18 BioProjects** (added 2 stress/mutant studies, re-quantified + batch-corrected).
- **Host dual-RNA-seq** (infected-mouse transcriptome); **comparative genomics** vs avirulent *B. thailandensis* & clonal *B. mallei*; **genomic islands / HGT**; **expressed strain variants**.
- **Integrated Target Scorecard**; **function prediction** for uncharacterised genes; **GSEA (100k perm) + ssGSEA + leading-edge**; **drug molecules + drug-likeness**; **3D structures + binding sites/PTMs**; **interactive network explorer**; **live PubMed**.
- Added a **Data Descriptor** (`docs/DATA_DESCRIPTOR.md`); Dockerfile now includes pyvis/networkx.

## v1.3.0 — 2026-12-06
- **Translational, Clinical & Multi-Database Expansion (`81` tables + `3` views):**
  - **ClinicalTrials.gov & FDA/PubChem Pharmacology:** 13 registered melioidosis clinical trials (`29,899` participants) linked to Atlas drugs (`clinical_trials`), plus 27 PubChem PUG-View FDA pharmacology & GHS safety monographs (`drug_fda_pharmacology`).
  - **ChEMBL Bioactivities & RDKit MedChem:** 31 drug/black-box warning profiles (`chembl_drugs_and_warnings`), 847 *B. pseudomallei* whole-cell MIC (`578`) and purified enzyme IC50/Ki (`269`) bioactivities (`chembl_bioactivities`), and 29 RDKit CNS MPO + SA_Score + PAINS + Gram-negative eNTRY porin profiles (`medchem_descriptors`).
  - **Experimental PDB, InterPro/InterPro-N, AlphaFold PAE & Foldseek:** 333 experimental RCSB PDB structures across 122 K96243 genes (`experimental_pdb_structures`), 317 domain/active-site intervals incl. deep-learning `InterPro-N` rescues (`interpro_target_domains`), AlphaFold v6 PAE rigid-domain boundaries (`alphafold_pae_domains`), and 853 Foldseek 3D homologs resolving `bsaT` (SctO/YscO stalk) and 130-aa `tssI` (`A5PM34` PAAR spike tip).
  - **STRING PPIs, Host-Directed Therapy & Open-Access Literature:** 2,052 STRING physical/functional PPI edges (`string_ppi_edges`), 604 Reactome host immune pathways (`host_reactome_pathways`), 32 Open Targets + HPA host-directed therapy targets (`host_directed_targets`), and 90 Europe PMC translational papers (`curated_literature`).
  - **19-page Streamlit UI & expanded FastAPI (`v1.3.0`):** new *Clinical Trials & Literature* page and 8 new REST endpoints.

## v1.4.0 — 2026-12-06
- **Experimental K96243 Gene Essentiality (`essential_genes`):** Replaced the *in-silico* housekeeping proxy (`297` genes) with experimental K96243 essentiality from Moule et al. (2014, *mBio* `PMC3950516` Table S1: `501/505` loci mapped to `BPS_RS*` via `legacy_locus_map.csv`, KEGG, STRING, and UniProt) and re-scored `target_scorecard` (`12` Top-tier, `213` Strong-tier targets).
- **Prime MM-GBSA & Human Mitochondrial ATP5F1B Counter-Screen (`schrodinger_mmgbsa_selectivity`):** Physics-based binding free energies ($\Delta G_{\text{bind}}$) and bacterial-vs-human selectivity ($\Delta\Delta G$) across `sctN`, `bsaS`, `tssH`, `penA`, and human mitochondrial F1-ATPase (`ATP5F1B`, `P06576`).
- **Scaffold-Split QSAR & MMPA / SALI SAR Modeling:** Curated `183` unique ChEMBL *B. pseudomallei* compounds across `pKi_CanB`, `pKi_CanG`, `pActivity_Mip`, and whole-cell `pMIC_WholeCell` (`qsar_model_benchmarks`, `qsar_tukey_tiers`, `qsar_predictions`, `mmpa_matched_pairs`, `sali_activity_cliffs`).
- **API, UI & Compatibility:** Added `/schrodinger/selectivity` and `/chembl/qsar` REST endpoints in `webapp/api.py`, integrated MM-GBSA selectivity and QSAR/SALI expanders in `webapp/app.py`, and migrated all `use_container_width` calls to Streamlit `width="stretch"`.
