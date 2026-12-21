# Data Descriptor — BPS Transcriptome Atlas

*An integrated transcriptome, regulatory-network and drug-target resource for*
***Burkholderia pseudomallei*** *(melioidosis pathogen).*

Version 1.5.0 · 212 RNA-seq samples · 18 BioProjects · 6,425 genes · 88 tables + 3 views.

---

## Abstract
*Burkholderia pseudomallei* (BPS) causes melioidosis, a severe, intrinsically antibiotic-resistant
infection. Despite many public RNA-seq studies, no integrated, analysis-ready transcriptome resource
existed. The **BPS Transcriptome Atlas** harmonises **212 public RNA-seq runs** across **18 BioProjects**
(pure culture, stress, biofilm, mutant panels, mouse in-vivo infection, and ex-vivo human-serum exposure) into one openly queryable
package. It provides per-sample expression, differential expression, co-expression and regulatory
networks, functional modules, adaptive-state scores, the pathogen-in-host programme, prioritised drug
targets with structures and known-drug cross-references, antimicrobial-resistance and virulence
annotation, comparative genomics against avirulent *B. thailandensis* and clonal *B. mallei*, genomic
islands, expressed strain variants, and predicted function for >1,400 uncharacterised genes — fully
cross-referenced to UniProt, GO and KEGG, and accessible as a SQLite database, flat files, a Jupyter
notebook, a web application, and a REST API.

## Background & summary
Reads were processed from raw FASTQ to per-sample gene counts (featureCounts, *B. pseudomallei* K96243
reference). A key correction was applied: the original quantification used a uniform reverse-stranded,
paired-end setting, which mis-counted ~half the libraries; per-sample auto-detection of strandedness and
layout raised mean read assignment from **44.9% to 75.9%** across the initial 173 runs (**77.0%** across all 212 runs) and rescued 58 samples from "low-signal" to
usable. Study-of-origin batch effects (which dominated the raw sample embedding) were corrected with
limma for the sample atlas. All downstream layers were then computed and packaged.

## Methods
- **Alignment & quantification** — bowtie2 → BAM; featureCounts (`-t gene -g locus_tag`) with per-sample
  auto-detected strand (`build/13,23`). Re-quantified matrix: `counts/master_counts_matrix.csv`.
- **Expression** — raw counts, CPM, TPM (gene-length-normalised), DESeq2 size-factor-normalised, VST,
  and limma batch-corrected VST.
- **Differential expression** — DESeq2, six contrasts (`host_vs_nonhost`; `mouse_vs_pure` *in-vivo* mouse vs pure; `host_vs_pure` human-serum vs pure; `stress_vs_pure`; `biofilm_vs_pure`; `mouse_vs_human`). Significant: padj < 0.05 & |log2FC| > 1.
- **Networks & modules** — Spearman co-expression network; regulator→target network; greedy-modularity
  modules, each functionally labelled by GO/KEGG over-representation.
- **Adaptive states** — per-sample scores on six curated axes (transport, secretion, stress, membrane,
  motility, regulation).
- **Functional enrichment** — ORA (hypergeometric) and **GSEA** (gseapy.prerank, 100,000 permutations)
  per contrast across GO, KEGG, custom (virulence/AMR/secretion) and module gene sets; **ssGSEA** for
  per-sample pathway activity; leading-edge genes recorded.
- **Drug targets** — composite prioritisation; an **integrated Target Scorecard** (host induction +
  centrality + virulence + conservation + druggable family + structure + accessibility − AMR); curated
  melioidosis drug catalogue with PubChem structures & drug-likeness; elite docking short-list.
- **Structures, SiteMap druggability & Glide docking** — RefSeq/UniProt mapping; AlphaFold 3D models + **333 experimental RCSB PDB structures** (`122` K96243 genes); UniProt active/binding/DNA sites, PTMs, signal peptide, transmembrane, subcellular location; **InterPro / InterPro-N** domains, **AlphaFold PAE** rigid-domain boundaries, **Foldseek** 3D homology (`PDB100`, `CATH50`, `AFDB-SwissProt`); **Schrödinger 2026-3** `PrepWizard` + `SiteMap` pocket druggability (`SiteScore`, `Dscore`), `Glide SP` molecular docking (`92` complexes), `LigPrep` + `QikProp` 3D ADMET (`22` drugs & anti-virulence probes), and **Prime MM-GBSA** ($\Delta G_{\text{bind}}$) + human mitochondrial F1-ATPase (`ATP5F1B`, `P06576`) selectivity counter-screening ($\Delta\Delta G$, `115` receptor-ligand evaluations).
- **Translational, Clinical, Biochemistry, QSAR & Host-Directed Therapy (`v1.3–1.5`)** — **Genome-wide UniProt biochemistry** (`gene_biochemistry_xrefs`, `6,425 × 28`: catalysis, Rhea IDs, cofactors, regulation, metabolic pathways, quaternary subunits, PTM processing, gene-level PMIDs); **Experimental essentiality** (`501/505` K96243 loci mapped from Moule et al. 2014 `PMC3950516`); **ClinicalTrials.gov** (`23` trials) & **official US openFDA SPL drug labels + FAERS** (`openfda_drug_labels`, `23` drugs) alongside **PubChem/FDA** monographs (`27` compounds); **ChEMBL** bioactivities (`578` whole-cell MIC + `269` enzyme IC50/Ki/Kd records), **RDKit** CNS MPO / eNTRY porin profiles (`29` compounds), **scaffold-split QSAR** benchmarks (`183` molecules across 4 endpoints, `0` NULL `Compound_ID`s) with Tukey HSD tiering, and **Hussain-Rea MMPA / SALI** activity cliffs (`262` pairs, `673` cliffs); **STRING** PPI edges (`2,052`), **Reactome** host immune pathways (`604`), **Open Targets + HPA** host-directed therapy targets (`32`), and **Europe PMC + PubMed** curated translational literature (`268` papers).
- **Host dual-RNA-seq** — unmapped reads from infected mouse tissue quantified against GRCm39 (salmon)
  → infected-tissue host expression (`host_mouse_expression`).
- **Comparative genomics** — reciprocal-best-hit orthology to *B. thailandensis* (avirulent) and
  *B. mallei* (clonal pathogen); genes absent in *B. thailandensis* but present in *B. mallei* are
  pathogenicity-determinant candidates. **Genomic islands** from GC/GC3 anomaly + acquired-region runs.
- **Strain variants** — bcftools variant calls over 171 high-coverage BAMs; per-gene variant burden.
- **Function prediction** — guilt-by-association from co-expression neighbours for uncharacterised genes.
- **Annotation** — UniProt, GO, KEGG, Pfam/InterPro, STRING, CARD (AMR), VFDB (virulence), orthologs.

## Data records
Single SQLite database `database/bps_transcriptome.db` (88 registered tables + 3 views, ~195 MB) — mirrored as CSV/Parquet
under `data/**`. Key tables: `samples`, `genes`, `expression`, `differential_expression`,
`coexpression_edges`/`regulatory_edges`, `modules`, `adaptive_state_scores`, `gsea_results`,
`ssgsea_*`, `drug_target_prioritization`/`target_scorecard`, `drug_molecules`, `structure_*`,
`gene_protein_features`, `host_mouse_expression`, `species_comparison`, `genomic_islands`,
`variant_genes`, `predicted_function`, `atlas_samples`/`atlas_genes`. Full schema:
`docs/DATABASE_SCHEMA.md`; per-file dictionary: `docs/DATA_DICTIONARY.md`.

## Technical validation
- **Alignment** verified by flagstat (Tier-A sample 95% mapped; host-dominated sample 0.03%).
- **QC tiers A–D** (atlas-ready → host-associated) capture the bimodal assignment distribution.
- **Biological sanity checks** all hold: siderophore biosynthesis (NES 1.89, FDR < 0.001) and the Type III secretion system (NES 1.83, FDR = 0.0001) are the top GSEA hits in the
  host-vs-non-host contrast; the *wcb* capsule cluster is recovered as a
  pathogenicity island (low GC, absent in avirulent *B. thailandensis*); the host side shows the
  neutrophil/inflammation marker *S100a9* among the most expressed mouse genes.

## Usage notes
- **SQLite:** `sqlite3` / `pandas.read_sql` against `database/bps_transcriptome.db`.
- **Web app:** `streamlit run webapp/app.py` (19 pages, incl. a per-gene target report).
- **Static Web Portal:** `site/index.html` + `site/manual.html` + `site/api/v1/*.json` (7-tab zero-server GitHub Pages / offline browser server covering all 6,425 per-gene JSON endpoints).
- **REST API:** `uvicorn webapp.api:app` (`/docs`).
- **Notebook:** `notebooks/BPS_Transcriptome_Atlas.ipynb`.
- **Rebuild:** `pipeline/run_pipeline.sh` (counts→analysis); `build/01..50` (package).

## Limitations
- Cross-study **batch effects** are corrected for visualisation and co-expression analyses, but because 15/18 studies span a single
  condition class, batch and biology are partly confounded — interpret cross-study contrasts cautiously.
- **Strandedness** was auto-detected per sample; a few low-depth libraries may remain sub-optimal.
- **Experimental essentiality** (`501/505` K96243 loci mapped from Moule et al. 2014 `PMC3950516`) reflects rich-medium laboratory growth rather than *in-vivo* essentiality (conserved-housekeeping heuristic retained as `essential_in_silico`).
- **Expressed variants** are RNA-seq-derived (transcribed regions only), not whole-genome genotypes.
- **Host (mouse) profile** lacks an uninfected control — descriptive, not differential.
- Function predictions are co-expression inferences, not experimental.

## Citation & data availability
This atlas **re-analyses public data**; please cite **both** this resource **and the original
BioProjects** (listed in the `studies` table). Derived data: CC-BY-4.0; code: MIT (see `LICENSE`,
`CITATION.cff`, `.zenodo.json`). Underlying raw reads remain under their original SRA/ENA terms.
