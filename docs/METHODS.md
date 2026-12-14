# Methods

## 1. Source data
212 public *Burkholderia pseudomallei* RNA-seq runs were collected from the SRA/ENA across 18
BioProjects spanning pure culture, stress response, biofilm, transposon/deletion mutant panels,
mouse in-vivo infection, and ex-vivo human-serum exposure. Per-sample provenance (run/study/experiment/sample accessions,
library strategy, instrument, titles) is in `data/samples/sample_metadata.csv` and the `samples`
table.

## 2. Alignment & quantification
Reads were aligned to the *B. pseudomallei* K96243 reference genome (bowtie2) and quantified with
**featureCounts** (subread v2.0.3), gene-level, keyed by `locus_tag` (`BPS_RS*`).

Strandedness and library layout were **auto-detected per sample**: a subsample of each library was
counted under unstranded / forward / reverse settings and the setting that maximised gene
assignment was chosen (single- vs paired-end inferred from the BAM). This corrected an initial
uniform reverse-stranded, paired-end run (`-s 2 -p`) that mis-counted roughly half the libraries;
per-sample re-quantification raised the mean read-assignment rate from **44.9 % to 77.0 %** and
rescued 58 samples from "low-signal" to usable (see `QC_REPORT.md`).

```
featureCounts -T 12 [-p --countReadPairs] -s {0|1|2, auto} -t gene -g locus_tag -a reference_genome/genes.gff ...
```

- Per-sample assignment statistics are aggregated from the featureCounts `.summary` files into
  `data/samples/qc_metrics.csv`.
- The atlas starts from the resulting re-quantified count matrix (`counts_raw`, 6,375 genes ×
  212 samples). For the full set of integrated layers see `docs/DATA_DESCRIPTOR.md`.

## 3. Expression matrices
From raw counts we derive, per sample:
- **CPM** = count / library size × 10⁶
- **TPM** = (count / gene length) normalised to 10⁶ per sample (gene lengths from featureCounts)
- **DESeq2 size-factor-normalised counts** and **VST** (variance-stabilising transform), produced
  by `pipeline/scripts/deseq2_execution_template.R`.

Use **TPM** for cross-sample/gene comparison; **VST** for distances, clustering and networks.
Because most BioProjects contribute a single condition, study-of-origin batch effects were removed
from the VST matrix with `limma::removeBatchEffect` (preserving condition) for the sample atlas and
co-expression analyses (`counts/vst_batch_corrected.csv`).

## 4. Differential expression
**DESeq2** (R) on the integer count matrix (`master_counts_matrix.csv`, all 212 samples so low-bacterial-fraction *in-vivo* mouse runs are retained), computing six contrasts:
`host_vs_nonhost` (`Host_State`: Host vs NonHost), `mouse_vs_pure` (`Mouse_Infection` *in-vivo* vs `Pure_Bacterial`), `host_vs_pure` (`Human_Associated` serum vs `Pure_Bacterial`), `stress_vs_pure`, `biofilm_vs_pure`, `mouse_vs_human`.
Significant DEGs: `padj < 0.05` and `|log2FoldChange| > 1`. Results are stored long-format in the
`differential_expression` table (keyed by `contrast`) and annotated in `deg_annotated`.

## 5. Co-expression & regulatory networks
- **Gene co-expression network:** pairwise Spearman rank correlation (GPU-accelerated) of `limma` batch-corrected VST profiles across the 201 Tier A/B (`≥20%` assigned) samples over the top 2,000 most variable genes; edges retained at `|ρ| ≥ 0.85` (`coexpression_edges`: 13,813 edges across 1,072 genes).
- **Regulatory network:** candidate regulators (TFs/sigma factors by product keyword) correlated
  against all genes; the full edge set (|r| ≥ 0.75, p < 0.001) is in
  `data/networks/regulatory_network_edges.parquet`; a curated/optimised network in `regulatory_edges`.
- **Host-specific network** and **core adaptive network** restrict to host-associated samples and
  to the conserved core-adaptive gene set respectively.
- Degree centrality identifies hub genes (`top_regulatory_hubs`, `core_network_centrality`).

## 6. Functional modules
Greedy-modularity community detection on the networks yields co-expression **modules**
(`modules`) and **adaptive modules** (`adaptive_network_modules`). Modules are functionally
characterised by keyword enrichment of member-gene products (`adaptive_module_biology`,
`module_function_identity`) and per-class activity (`module_activity_by_class`). Fisher's exact
test gives functional-category overrepresentation among core adaptive genes
(`functional_overrepresentation`, BH-FDR).

## 7. Adaptive states
Each sample is scored along six **adaptive axes** (Transport, Secretion, Stress, Membrane,
Motility, Regulation) as the mean VST expression of curated keyword gene sets
(`adaptive_state_scores`). Class-level means, axis statistics and transitions describe how the
transcriptome reconfigures between conditions.

## 8. Drug-target prioritisation
Targets are scored by combining host induction (|log2FC|), network centrality, virulence
association and functional category into a composite **Priority_Index** with tiers
(`drug_target_prioritization`). The intersection of significant host-induced DEGs and central
"therapeutic bottleneck" core genes gives `high_confidence_drug_targets`; a final composite
ranking (`final_target_ranking`) feeds the structure branch.

## 9. Structure, SiteMap druggability & Glide docking branch
High-priority targets are mapped to **UniProt** and **RefSeq protein IDs**, evaluated for P-loop / Walker A & B motifs (`atpase_motif_analysis.csv`), and validated in 3D with **Schrödinger Suite 2026-3**:
- **Receptor preparation & SiteMap druggability** (`schrodinger_sitemap`): AlphaFold models (`sctN`, `tssL`, `sctV`, `bsaS`, `tssH`) and the `PenA` 1.55 Å crystal structure (`3W4P`) were prepared with `PrepWizard` and evaluated with `SiteMap` (`SiteScore`, `Dscore`, pocket volume, residue lists — confirming `sctN` `Dscore = 1.175` and `tssH` `Dscore = 1.040`).
- **LigPrep, QikProp 3D ADMET & Glide SP docking** (`schrodinger_admet`, `schrodinger_docking`): 22 melioidosis drugs and anti-virulence probes were protonated/minimised at pH 7.0±2.0 (`LigPrep` + `Epik`, OPLS4), profiled with `QikProp`, and docked into the top binding pockets using `Glide SP` (`92` target-ligand complexes).

## 10. Transcriptome atlas (GPU)
`build/03_build_atlas.py` computes, on the NVIDIA A4000 (cupy; CPU fallback):
- **Sample atlas:** top-2,000 variable genes → standardised PCA (50 PCs, GPU SVD) → UMAP →
  KMeans (k=8). Stored in `atlas_samples`.
- **Gene atlas:** top-3,000 variable genes → GPU gene–gene correlation → UMAP (precomputed
  distance) → KMeans (k=12). Stored in `atlas_genes`.

## 11. Software
Python 3.13 (pandas 3.0, numpy 2.4, scipy, scikit-learn, networkx, statsmodels, umap-learn,
cupy-cuda12x, matplotlib/seaborn/plotly), R 4.5 (DESeq2, tidyverse), SQLite, Streamlit.
The exact pipeline order is in `pipeline/run_pipeline.sh`.

## 12. Annotation & enrichment layers (added)
- **UniProt mapping** (`build/06,07`): each gene's RefSeq protein (WP_*) was mapped to UniProtKB
  (ID-mapping API), taking the richest-annotated entry per protein. Added: UniProt accession,
  curated gene/protein name, function text, EC, GO (BP/MF/CC), KEGG, STRING, Pfam, InterPro, PDB,
  keywords. Protein sequences for homology search were translated from the reference CDS.
- **GO / KEGG over-representation** (`build/09`): hypergeometric test (BH-FDR) of each
  co-expression/adaptive module and the in-host gene set against GO terms and KEGG pathways
  (KEGG `bps` organism mapping via the KEGG REST API).
- **AMR / virulence / orthology** (`build/08`): blastp of all 6,425 proteins vs **CARD**
  (protein homolog models, AMR), **VFDB setA** (virulence), and the reference proteomes of
  *P. aeruginosa, E. coli, M. tuberculosis, B. mallei*. Hits at ≥40 % identity (CARD/VFDB) /
  ≥30 % (orthologs) flag AMR/virulence and give a conservation breadth → broad-spectrum flag
  (conserved in ≥3 of 4 pathogens).
- **Cross-species drug targets** (`build/10`): prioritised targets are matched to a curated set of
  validated antibacterial / anti-virulence target families (DNA gyrase, RNA polymerase, ribosome,
  PBPs, DHFR/DHPS, MurA, FabI, T3SS, T6SS, quorum sensing…), combined with UniProt ChEMBL/DrugBank
  cross-references and ortholog breadth → `drug_target_crossref`.
- **Pathogen-in-host program** (`build/10`): host-up-regulated genes assembled with annotation,
  virulence flag, network centrality and target score into `in_host_program` / `v_in_host_program`.
- **Full-text search**: SQLite **FTS5** index over gene locus tag, name, product and function.
