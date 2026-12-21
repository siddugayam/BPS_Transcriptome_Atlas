# Database Schema — `bps_transcriptome.db`

Auto-generated from the live SQLite database. 94 tables + 3 views.

### `_tables` 
Rows: **88**

| column | type |
|--------|------|
| `table_name` | TEXT |
| `n_rows` | INTEGER |
| `n_cols` | INTEGER |
| `description` | TEXT |

### `adaptive_axis_statistics` 
_Statistical comparison of adaptive axes between condition classes._  
Rows: **30**

| column | type |
|--------|------|
| `Comparison` | TEXT |
| `Axis` | TEXT |
| `Mean_A` | REAL |
| `Mean_B` | REAL |
| `Delta` | REAL |
| `P_Value` | REAL |
| `FDR` | REAL |

### `adaptive_module_biology` 
_Functional keyword enrichment per adaptive module._  
Rows: **78**

| column | type |
|--------|------|
| `Adaptive_Module` | TEXT |
| `Functional_Axis` | TEXT |
| `Keyword_Score` | INTEGER |
| `Module_Size` | INTEGER |

### `adaptive_state_scores` 
_Per-sample adaptive-axis activity scores (Transport, Secretion, Stress, Membrane, Motility, Regulation) + study class._  
Rows: **212**

| column | type |
|--------|------|
| `Sample_ID` | TEXT |
| `Transport` | REAL |
| `Secretion` | REAL |
| `Stress` | REAL |
| `Membrane` | REAL |
| `Motility` | REAL |
| `Regulation` | REAL |
| `Study_Class` | TEXT |

Indexed: 1 index(es).

### `alphafold_inventory` 
_Top-100 targets with UniProt-resolved AlphaFold URLs for 3D structure retrieval._  
Rows: **100**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Host_Network_Degree` | INTEGER |
| `Gene_Name` | TEXT |
| `Product` | TEXT |
| `log2FoldChange` | REAL |
| `padj` | REAL |
| `Functional_Category` | TEXT |
| `Module` | TEXT |
| `Global_Network_Degree` | REAL |
| `DE_Class` | TEXT |
| `Virulence_Associated` | TEXT |
| `Target_Score` | REAL |
| `Priority_Index` | REAL |
| `Target_Tier` | TEXT |
| `Protein_ID` | TEXT |
| `Structure_Class` | TEXT |
| `Structure_Priority` | TEXT |
| `Conservation_Score` | REAL |
| `Human_Homology_Risk` | TEXT |
| `Final_Target_Score` | REAL |
| `AlphaFold_URL` | TEXT |
| `UniProt` | TEXT |

### `alphafold_pae_domains` 
_AlphaFold DB v6 pLDDT confidence, disorder assessment, and Predicted Aligned Error (PAE) rigid-domain boundaries for flagship targets._  
Rows: **9**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Symbol` | TEXT |
| `uniprot_acc` | TEXT |
| `seq_length` | INTEGER |
| `mean_plddt` | REAL |
| `pct_very_high_plddt` | REAL |
| `pct_disordered_low` | REAL |
| `confidence_assessment` | TEXT |
| `n_rigid_domains` | REAL |
| `rigid_domain_boundaries` | TEXT |
| `interdomain_pae_summary` | TEXT |

Indexed: 2 index(es).

### `amr_host_profile` 
_AMR / resistance genes integrated with in-host survival: host induction (host_vs_nonhost log2FC+padj), in-host programme, virulence, essentiality, variant burden, curated resistance mechanism/drugs; dual_role flags resistance determinants switched on in the host._  
Rows: **108**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Symbol` | TEXT |
| `Product` | TEXT |
| `Is_AMR` | INTEGER |
| `has_curated_mechanism` | INTEGER |
| `resistance_drugs` | TEXT |
| `resistance_mechanism` | TEXT |
| `amrfinder_symbol` | TEXT |
| `amrfinder_class` | TEXT |
| `host_lfc` | REAL |
| `host_padj` | REAL |
| `host_induced` | INTEGER |
| `in_host_program` | INTEGER |
| `in_host_class` | TEXT |
| `Is_Virulence` | INTEGER |
| `essential` | INTEGER |
| `Target_Priority` | REAL |
| `Tier` | TEXT |
| `n_variants` | INTEGER |
| `n_missense` | INTEGER |
| `dual_role` | INTEGER |

Indexed: 1 index(es).

### `amrfinder_hits` 
_NCBI AMRFinderPlus resistance/stress/virulence determinants detected in the reference proteome (element symbol, class/subclass, method, %id/%cov); already_in_card flags overlap with the 104 CARD-homolog AMR genes._  
Rows: **4**

| column | type |
|--------|------|
| `protein` | TEXT |
| `symbol` | TEXT |
| `name` | TEXT |
| `scope` | TEXT |
| `etype` | TEXT |
| `esub` | TEXT |
| `cls` | TEXT |
| `subcls` | TEXT |
| `method` | TEXT |
| `ident` | TEXT |
| `cov` | TEXT |
| `locus_tag` | TEXT |
| `already_in_card` | INTEGER |

Indexed: 1 index(es).

### `atlas_gene_clusters` 
_Functional identity of each gene-atlas co-expression cluster (GC1..): label, size, enriched KEGG/GO, top product keywords._  
Rows: **12**

| column | type |
|--------|------|
| `Gene_Cluster` | TEXT |
| `n_genes` | INTEGER |
| `label` | TEXT |
| `top_kegg` | TEXT |
| `top_go` | TEXT |
| `top_products` | TEXT |

### `atlas_genes` 
_Gene atlas: UMAP coords (GPU corr distance) + KMeans cluster (k=12) for top-3000 variable genes._  
Rows: **3,000**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `UMAP1` | REAL |
| `UMAP2` | REAL |
| `Gene_Cluster` | TEXT |
| `Gene_Name` | TEXT |
| `Product` | TEXT |
| `Module` | TEXT |

Indexed: 1 index(es).

### `atlas_samples` 
_Sample atlas: PCA/UMAP coords + KMeans cluster (k=8, silhouette 0.38) over limma batch-corrected VST._  
Rows: **212**

| column | type |
|--------|------|
| `Sample_ID` | TEXT |
| `PC1` | REAL |
| `PC2` | REAL |
| `PC3` | REAL |
| `UMAP1` | REAL |
| `UMAP2` | REAL |
| `Atlas_Cluster` | TEXT |
| `study_accession` | TEXT |
| `Study_Class` | TEXT |
| `QC_Tier` | TEXT |
| `Assignment_Rate` | REAL |

Indexed: 1 index(es).

### `bmallei_expression` 
_Comparative mean expression (CPM) across 6 B. mallei RNA-seq runs mapped to the B. pseudomallei K96243 reference._  
Rows: **6,375**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Bmallei_mean_CPM` | REAL |

Indexed: 1 index(es).

### `chembl_bioactivities` 
_ChEMBL quantitative & censored bioactivity records for B. pseudomallei targets and whole-cell MIC assays (with is_exact_measurement indicator)._  
Rows: **847**

| column | type |
|--------|------|
| `activity_id` | INTEGER |
| `molecule_chembl_id` | TEXT |
| `compound_name` | TEXT |
| `smiles` | TEXT |
| `standard_type` | TEXT |
| `standard_relation` | TEXT |
| `standard_value` | REAL |
| `standard_units` | TEXT |
| `normalized_value_nM` | REAL |
| `pchembl_value` | REAL |
| `target_chembl_id` | TEXT |
| `target_name` | TEXT |
| `target_type` | TEXT |
| `uniprot_acc` | TEXT |
| `Gene` | TEXT |
| `assay_description` | TEXT |
| `document_year` | INTEGER |
| `pubmed_id` | INTEGER |
| `is_exact_measurement` | INTEGER |

Indexed: 2 index(es).

### `chembl_drugs_and_warnings` 
_ChEMBL drug profiles (max clinical phase, approval year, oral/parenteral route, ATC codes, US black-box & regulatory safety warnings)._  
Rows: **31**

| column | type |
|--------|------|
| `compound` | TEXT |
| `canonical_smiles` | TEXT |
| `chembl_id` | TEXT |
| `max_phase` | REAL |
| `first_approval` | REAL |
| `molecule_type` | TEXT |
| `oral` | INTEGER |
| `parenteral` | INTEGER |
| `black_box_warning` | INTEGER |
| `atc_codes` | TEXT |
| `action_type` | TEXT |
| `mechanism_of_action` | TEXT |
| `target_name` | TEXT |
| `approved_indications` | TEXT |
| `regulatory_warnings` | TEXT |
| `chembl_url` | TEXT |

Indexed: 2 index(es).

### `clinical_trials` 
_ClinicalTrials.gov v2 registry of melioidosis, ARV-1801, and Burkholderia interventional, diagnostic, and observational clinical studies._  
Rows: **23**

| column | type |
|--------|------|
| `nct_id` | TEXT |
| `brief_title` | TEXT |
| `overall_status` | TEXT |
| `phase` | TEXT |
| `study_type` | TEXT |
| `enrollment` | INTEGER |
| `start_date` | TEXT |
| `completion_date` | TEXT |
| `lead_sponsor` | TEXT |
| `countries` | TEXT |
| `interventions` | TEXT |
| `matched_atlas_drugs` | TEXT |
| `primary_outcome` | TEXT |
| `has_results` | INTEGER |
| `brief_summary` | TEXT |
| `trial_url` | TEXT |
| `std_ages` | TEXT |
| `clinical_scope` | TEXT |

Indexed: 1 index(es).

### `coexpression_edges` 
_Gene co-expression network edges (|Spearman rho| >= 0.85 on limma batch-corrected VST across 201 Tier A/B samples, top 2,000 HVGs): source, target, weight._  
Rows: **13,813**

| column | type |
|--------|------|
| `source` | TEXT |
| `target` | TEXT |
| `weight` | REAL |

Indexed: 2 index(es).

### `core_adaptive_edges` 
_Regulatory edges among core adaptive genes._  
Rows: **900**

| column | type |
|--------|------|
| `Regulator` | TEXT |
| `Target` | TEXT |
| `Correlation` | REAL |

Indexed: 2 index(es).

### `core_adaptive_genes` 
_Genes differentially expressed across all adaptive contrasts (shared host/stress/biofilm response)._  
Rows: **1,156**

| column | type |
|--------|------|
| `Gene` | TEXT |

Indexed: 1 index(es).

### `core_network_centrality` 
_Degree centrality of genes in the core adaptive network._  
Rows: **394**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Centrality` | REAL |

Indexed: 1 index(es).

### `curated_literature` 
_Peer-reviewed Burkholderia pseudomallei and melioidosis bibliography (Europe PMC + NCBI PubMed) with direct PubMed links, DOIs, abstracts, and matched gene/drug entities._  
Rows: **268**

| column | type |
|--------|------|
| `pmid` | TEXT |
| `pmcid` | TEXT |
| `doi` | TEXT |
| `title` | TEXT |
| `first_author` | TEXT |
| `journal` | TEXT |
| `pub_year` | INTEGER |
| `cited_by_count` | INTEGER |
| `topic_category` | TEXT |
| `matched_entities` | TEXT |
| `europepmc_url` | TEXT |
| `pubmed_url` | TEXT |
| `abstract_snippet` | TEXT |

Indexed: 1 index(es).

### `deg_annotated` 
_Host-vs-nonhost DESeq2 results annotated with gene product, network module, hub degree and DE class._  
Rows: **6,375**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `baseMean` | REAL |
| `log2FoldChange` | REAL |
| `lfcSE` | REAL |
| `stat` | REAL |
| `pvalue` | REAL |
| `padj` | REAL |
| `Gene_Name` | TEXT |
| `Product` | TEXT |
| `Protein_ID` | TEXT |
| `Module` | TEXT |
| `Degree` | REAL |
| `DE_Class` | TEXT |

Indexed: 2 index(es).

### `differential_expression` 
_DESeq2 results across 6 contrasts (host_vs_nonhost, mouse_vs_pure, host_vs_pure, stress_vs_pure, biofilm_vs_pure, mouse_vs_human): baseMean, log2FoldChange, lfcSE, stat, pvalue, padj._  
Rows: **38,250**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `contrast` | TEXT |
| `baseMean` | REAL |
| `log2FoldChange` | REAL |
| `lfcSE` | REAL |
| `stat` | REAL |
| `pvalue` | REAL |
| `padj` | REAL |

Indexed: 3 index(es).

### `drug_fda_pharmacology` 
_PubChem PUG-View FDA clinical pharmacology, indications, mechanism of action, pharmacodynamics, trade names & GHS safety for 27 compounds._  
Rows: **27**

| column | type |
|--------|------|
| `compound` | TEXT |
| `atlas_drug` | TEXT |
| `pubchem_cid` | REAL |
| `formula` | TEXT |
| `mol_weight` | REAL |
| `fda_indications` | TEXT |
| `mechanism_of_action` | TEXT |
| `pharmacodynamics` | TEXT |
| `ghs_safety_summary` | TEXT |
| `trade_names` | TEXT |
| `pubchem_url` | TEXT |

Indexed: 2 index(es).

### `drug_molecules` 
_Chemical structures for the drug catalogue (PubChem CID, SMILES, formula, MW, 2D image URL)._  
Rows: **16**

| column | type |
|--------|------|
| `drug` | TEXT |
| `pubchem_cid` | REAL |
| `smiles` | TEXT |
| `formula` | TEXT |
| `mol_weight` | TEXT |
| `iupac_name` | TEXT |
| `image_url` | TEXT |
| `XLogP` | REAL |
| `HBD` | REAL |
| `HBA` | REAL |
| `RotBonds` | REAL |
| `TPSA` | REAL |
| `Lipinski_violations` | REAL |
| `Drug_like` | INTEGER |

### `drug_target_crossref` 
_Full-genome drug-target cross-reference (all 6,425 loci) mapped to validated antibacterial/anti-virulence families, ChEMBL/DrugBank, and cross-species orthologs._  
Rows: **6,425**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Gene_Name_Final` | TEXT |
| `Product_Final` | TEXT |
| `UniProt` | TEXT |
| `Priority_Index` | REAL |
| `Druggable_Family` | TEXT |
| `Known_Drug_Class` | TEXT |
| `Example_Drugs` | TEXT |
| `Has_ChEMBL` | INTEGER |
| `Has_DrugBank` | INTEGER |
| `ChEMBL` | TEXT |
| `DrugBank` | TEXT |
| `Pfam` | TEXT |
| `InterPro` | TEXT |
| `Conservation_breadth` | INTEGER |
| `Broad_Spectrum` | INTEGER |
| `Ortholog_organisms` | TEXT |
| `Is_AMR` | INTEGER |
| `Is_Virulence` | INTEGER |
| `Known_Target_Evidence` | INTEGER |
| `Target_Tier` | TEXT |

Indexed: 1 index(es).

### `drug_target_prioritization` 
_Full drug-target prioritization with composite score and tier._  
Rows: **1,487**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Host_Network_Degree` | INTEGER |
| `Gene_Name` | TEXT |
| `Product` | TEXT |
| `log2FoldChange` | REAL |
| `padj` | REAL |
| `Functional_Category` | TEXT |
| `Module` | TEXT |
| `Global_Network_Degree` | REAL |
| `DE_Class` | TEXT |
| `Virulence_Associated` | TEXT |
| `Target_Score` | REAL |
| `Priority_Index` | REAL |
| `Target_Tier` | TEXT |

Indexed: 2 index(es).

### `drugs` 
_Antibacterial / anti-virulence drug catalogue (class, target family, melioidosis clinical status)._  
Rows: **16**

| column | type |
|--------|------|
| `drug` | TEXT |
| `drug_class` | TEXT |
| `target_family` | TEXT |
| `clinical_status` | TEXT |

### `elite_docking_targets` 
_Top elite docking candidates (virulence ATPases) with structure priority._  
Rows: **5**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Host_Network_Degree` | INTEGER |
| `Gene_Name` | TEXT |
| `Product` | TEXT |
| `log2FoldChange` | REAL |
| `padj` | REAL |
| `Functional_Category` | TEXT |
| `Module` | REAL |
| `Global_Network_Degree` | REAL |
| `DE_Class` | TEXT |
| `Virulence_Associated` | TEXT |
| `Target_Score` | REAL |
| `Priority_Index` | REAL |
| `Target_Tier` | TEXT |
| `Protein_ID` | TEXT |
| `Structure_Class` | TEXT |
| `Structure_Priority` | TEXT |
| `Conservation_Score` | REAL |
| `Human_Homology_Risk` | TEXT |
| `Final_Target_Score` | REAL |

Indexed: 1 index(es).

### `essential_genes` 
_Experimental B. pseudomallei K96243 essentiality (Moule et al. 2014, mBio PMC3950516 Table S1) mapped to BPS_RS* locus tags, with in-silico conserved-housekeeping reference._  
Rows: **6,425**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `essential` | INTEGER |
| `evidence` | TEXT |
| `essential_experimental` | INTEGER |
| `essential_in_silico` | INTEGER |
| `old_locus_tag` | TEXT |

Indexed: 1 index(es).

### `experimental_pdb_structures` 
_All 333 experimental RCSB PDB structures (X-ray, NMR, cryo-EM) of B. pseudomallei proteins mapped to 122 K96243 genes with bound ligands & resolution._  
Rows: **333**

| column | type |
|--------|------|
| `pdb_id` | TEXT |
| `Gene` | TEXT |
| `Symbol` | TEXT |
| `uniprot_acc` | TEXT |
| `Target_Priority` | REAL |
| `Target_Tier` | TEXT |
| `title` | TEXT |
| `method` | TEXT |
| `resolution_A` | REAL |
| `bound_ligands` | TEXT |
| `release_date` | TEXT |
| `pubmed_id` | REAL |
| `rcsb_url` | TEXT |

Indexed: 3 index(es).

### `expression` 
_Long-format expression for all genes x samples: raw counts, CPM, TPM._  
Rows: **1,351,500**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Sample_ID` | TEXT |
| `count_raw` | INTEGER |
| `cpm` | REAL |
| `tpm` | REAL |

Indexed: 3 index(es).

### `final_target_ranking` 
_Final composite ranking (centrality + |log2FC| + adaptive features)._  
Rows: **213**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Gene_Name` | TEXT |
| `Product` | TEXT |
| `Centrality` | REAL |
| `Adaptive_Features` | TEXT |
| `Therapeutic_Score` | REAL |
| `baseMean` | REAL |
| `log2FoldChange` | REAL |
| `lfcSE` | REAL |
| `stat` | REAL |
| `pvalue` | REAL |
| `padj` | REAL |
| `Drug_Target_Score` | REAL |
| `Norm_Centrality` | REAL |
| `Norm_LogFC` | REAL |
| `Feature_Count` | INTEGER |
| `Norm_Features` | REAL |
| `Final_Target_Score` | REAL |

Indexed: 1 index(es).

### `foldseek_structural_homologs` 
_Foldseek 3D structural homology alignments against PDB100, CATH50, and AFDB-SwissProt resolving dark-matter virulence folds and off-target homologs._  
Rows: **853**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Symbol` | TEXT |
| `uniprot_acc` | TEXT |
| `database` | TEXT |
| `rank` | INTEGER |
| `target_id` | TEXT |
| `description` | TEXT |
| `prob` | REAL |
| `seq_identity` | REAL |
| `evalue` | REAL |
| `query_cov` | REAL |

Indexed: 2 index(es).

### `functional_overrepresentation` 
_Fisher overrepresentation of functional categories among core adaptive genes._  
Rows: **7**

| column | type |
|--------|------|
| `Category` | TEXT |
| `Core_Genes` | INTEGER |
| `Background_Genes` | INTEGER |
| `Odds_Ratio` | REAL |
| `P_Value` | REAL |
| `FDR` | REAL |

### `gene_biochemistry_xrefs` 
_Full-genome per-gene biochemical catalysis, Rhea reactions, cofactors, metabolic pathways, subunit stoichiometry, molecule processing spans, curated PubMed PMIDs, and external resource URLs._  
Rows: **6,425**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Legacy_Locus` | TEXT |
| `Symbol` | TEXT |
| `UniProt` | TEXT |
| `Reviewed_Status` | TEXT |
| `Mass_Da` | REAL |
| `EC_Number` | TEXT |
| `Rhea_IDs` | TEXT |
| `Catalytic_Activity` | TEXT |
| `Cofactors` | TEXT |
| `Activity_Regulation` | TEXT |
| `Metabolic_Pathway` | TEXT |
| `Subunit_Structure` | TEXT |
| `PTM_Notes` | TEXT |
| `Processing_Summary` | TEXT |
| `Signal_Peptide_Span` | TEXT |
| `Mature_Chain_Span` | TEXT |
| `Lipidation_Sites` | TEXT |
| `Disulfide_Bonds` | TEXT |
| `Curated_PMIDs` | TEXT |
| `N_Locus_Specific_PMIDs` | INTEGER |
| `PubMed_Search_URL` | TEXT |
| `UniProt_URL` | TEXT |
| `AlphaFold_URL` | TEXT |
| `NCBI_Protein_URL` | TEXT |
| `KEGG_Gene_URL` | TEXT |
| `InterPro_URL` | TEXT |
| `STRING_URL` | TEXT |

Indexed: 1 index(es).

### `gene_coordinates` 
_Genomic coordinates (replicon, start, end, strand, order) per gene — for operon / genomic-neighbour context._  
Rows: **6,425**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Chr` | TEXT |
| `Start` | INTEGER |
| `End` | INTEGER |
| `Strand` | TEXT |
| `Gene_order` | INTEGER |

Indexed: 2 index(es).

### `gene_drugs` 
_Gene -> drug links via validated target family (curated + ChEMBL-augmented)._  
Rows: **88**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Symbol` | TEXT |
| `Druggable_Family` | TEXT |
| `drug` | TEXT |
| `drug_class` | TEXT |
| `clinical_status` | TEXT |
| `source` | TEXT |

Indexed: 1 index(es).

### `gene_go_terms` 
_Gene Ontology terms per gene (BP/MF/CC)._  
Rows: **12,013**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `GO_ID` | TEXT |
| `aspect` | TEXT |
| `term` | TEXT |

Indexed: 2 index(es).

### `gene_kegg_pathways` 
_KEGG pathway membership per gene._  
Rows: **4,596**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `pathway_id` | TEXT |
| `pathway_name` | TEXT |

Indexed: 2 index(es).

### `gene_protein_features` 
_Protein-level features from UniProt: active/binding/DNA sites, PTMs, signal peptide, transmembrane, subcellular location, druggability accessibility._  
Rows: **6,425**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Protein_ID` | TEXT |
| `UniProt` | TEXT |
| `n_active_site` | REAL |
| `n_binding_site` | REAL |
| `binding_ligands` | TEXT |
| `n_dna_binding` | REAL |
| `n_ptm` | REAL |
| `ptm_detail` | TEXT |
| `signal_peptide` | REAL |
| `n_transmembrane` | REAL |
| `subcellular_location` | TEXT |
| `Accessibility` | TEXT |

Indexed: 1 index(es).

### `gene_search` 
_FTS5 full-text index over gene locus tag, name, product and function._  
Rows: **6,425**

| column | type |
|--------|------|
| `Gene` | NUM |
| `Gene_Name` | NUM |
| `Product` | NUM |
| `Function` | NUM |

### `gene_search_config` 
Rows: **1**

| column | type |
|--------|------|
| `k` | NUM |
| `v` | NUM |

Indexed: 1 index(es).

### `gene_search_content` 
Rows: **6,425**

| column | type |
|--------|------|
| `id` | INTEGER |
| `c0` | NUM |
| `c1` | NUM |
| `c2` | NUM |
| `c3` | NUM |

### `gene_search_data` 
Rows: **115**

| column | type |
|--------|------|
| `id` | INTEGER |
| `block` | BLOB |

### `gene_search_docsize` 
Rows: **6,425**

| column | type |
|--------|------|
| `id` | INTEGER |
| `sz` | BLOB |

### `gene_search_idx` 
Rows: **105**

| column | type |
|--------|------|
| `segid` | NUM |
| `term` | NUM |
| `pgno` | NUM |

Indexed: 1 index(es).

### `genes` 
_Gene catalogue enriched with UniProt accession, gene/protein names, EC, function, KEGG, STRING, Pfam, InterPro, PDB, GO; plus AMR/virulence/orthology flags & conservation breadth._  
Rows: **6,425**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Gene_Name` | TEXT |
| `Product` | TEXT |
| `Protein_ID` | TEXT |
| `Length_bp` | REAL |
| `UniProt` | TEXT |
| `UniProt_Gene` | TEXT |
| `UniProt_Protein_Name` | TEXT |
| `EC_Number` | TEXT |
| `Function` | TEXT |
| `KEGG` | TEXT |
| `STRING` | TEXT |
| `Pfam` | TEXT |
| `InterPro` | TEXT |
| `PDB` | TEXT |
| `ChEMBL` | TEXT |
| `DrugBank` | TEXT |
| `UniProt_Keywords` | TEXT |
| `Gene_Name_Final` | TEXT |
| `Product_Final` | TEXT |
| `AMR_hit` | TEXT |
| `Virulence_hit` | TEXT |
| `Ortholog_organisms` | TEXT |
| `Conservation_breadth` | INTEGER |
| `Is_AMR` | INTEGER |
| `Is_Virulence` | INTEGER |
| `Broad_Spectrum` | INTEGER |
| `Chr` | TEXT |
| `Start` | INTEGER |
| `End` | INTEGER |
| `Strand` | TEXT |
| `Gene_order` | INTEGER |
| `Operon_ID` | TEXT |
| `GC` | REAL |
| `GC3` | REAL |
| `GC_deviation` | REAL |
| `Island_ID` | TEXT |

Indexed: 2 index(es).

### `genomic_islands` 
_Predicted genomic islands: contiguous runs of genes absent in avirulent B. thailandensis (horizontally-acquired); those with virulence genes are candidate pathogenicity islands. + per-gene GC/GC3._  
Rows: **145**

| column | type |
|--------|------|
| `Island_ID` | TEXT |
| `Chr` | TEXT |
| `n_genes` | INTEGER |
| `Start` | INTEGER |
| `End` | INTEGER |
| `mean_GC` | REAL |
| `n_virulence` | INTEGER |
| `members` | TEXT |
| `pathogenicity_island` | INTEGER |

### `go_enrichment` 
_GO over-representation per module / in-host set (exact hypergeometric tail, unbiased full-term BH-FDR)._  
Rows: **770**

| column | type |
|--------|------|
| `gene_set` | TEXT |
| `GO_ID` | TEXT |
| `aspect` | TEXT |
| `GO_term` | TEXT |
| `k_overlap` | INTEGER |
| `n_term` | INTEGER |
| `N` | INTEGER |
| `M` | INTEGER |
| `pvalue` | REAL |
| `FDR` | REAL |

Indexed: 1 index(es).

### `gsea_results` 
_Condition-specific GSEA (GPU rank-permutation, 10,000 perms): NES/FDR per GO, KEGG, Custom, and Module gene set across all 6 DESeq2 contrasts._  
Rows: **2,904**

| column | type |
|--------|------|
| `contrast` | TEXT |
| `collection` | TEXT |
| `term` | TEXT |
| `ES` | REAL |
| `NES` | REAL |
| `pval` | REAL |
| `FDR` | REAL |
| `leading_edge` | TEXT |

Indexed: 1 index(es).

### `high_confidence_drug_targets` 
_High-confidence targets (significant DEG x therapeutic bottleneck)._  
Rows: **213**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Gene_Name` | TEXT |
| `Product` | TEXT |
| `Centrality` | REAL |
| `Adaptive_Features` | TEXT |
| `Therapeutic_Score` | REAL |
| `baseMean` | REAL |
| `log2FoldChange` | REAL |
| `lfcSE` | REAL |
| `stat` | REAL |
| `pvalue` | REAL |
| `padj` | REAL |
| `Drug_Target_Score` | REAL |

Indexed: 1 index(es).

### `host_directed_targets` 
_Open Targets + Human Protein Atlas Host-Directed Therapy (HDT) scorecard: druggability, clinical drugs (IL-1B, COX-2, MMP8, NLRP3, TLR2/4) & immune localization._  
Rows: **32**

| column | type |
|--------|------|
| `mouse_symbol` | TEXT |
| `mouse_gene_ens` | TEXT |
| `mouse_mean_tpm` | REAL |
| `human_symbol` | TEXT |
| `human_ensembl_id` | TEXT |
| `functional_role` | TEXT |
| `hpa_subcellular_location` | TEXT |
| `hpa_tissue_immune_summary` | TEXT |
| `sm_tractable` | TEXT |
| `ab_tractable` | TEXT |
| `known_hdt_drugs` | TEXT |
| `max_clinical_phase` | TEXT |
| `safety_notes` | TEXT |
| `opentargets_url` | TEXT |
| `hpa_url` | TEXT |

Indexed: 3 index(es).

### `host_mouse_expression` 
_Dual-RNA-seq HOST side: mouse gene expression (TPM, salmon/GRCm39) in BPS-infected mouse tissue (PRJEB49023, 4 samples). Descriptive infected-tissue profile (no uninfected control)._  
Rows: **35,506**

| column | type |
|--------|------|
| `Gene_ENS` | TEXT |
| `Symbol` | TEXT |
| `ERR7428441` | REAL |
| `ERR7428442` | REAL |
| `ERR7428443` | REAL |
| `ERR7428444` | REAL |

Indexed: 1 index(es).

### `host_reactome_pathways` 
_Human-projected Reactome immune & cellular pathways significantly enriched (FDR <= 0.05) among top expressed infected-host dual-RNA-seq genes._  
Rows: **604**

| column | type |
|--------|------|
| `stId` | TEXT |
| `pathway_name` | TEXT |
| `entities_found` | INTEGER |
| `entities_total` | INTEGER |
| `entities_ratio` | REAL |
| `p_value` | REAL |
| `fdr` | REAL |
| `reactions_found` | INTEGER |
| `reactions_total` | INTEGER |
| `reactome_url` | TEXT |

Indexed: 1 index(es).

### `host_specific_edges` 
_Co-expression edges specific to host-associated samples._  
Rows: **35,910**

| column | type |
|--------|------|
| `Gene1` | TEXT |
| `Gene2` | TEXT |
| `Correlation` | REAL |

Indexed: 2 index(es).

### `in_host_program` 
_Pathogen-in-host transcriptional programme: 2,515 genes BPS significantly up-regulates inside the host (padj < 0.05 & log2FC > 1), with virulence, centrality and target priority._  
Rows: **2,515**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `log2FoldChange` | REAL |
| `padj` | REAL |
| `DE_Class` | TEXT |
| `Degree` | REAL |
| `Module` | TEXT |
| `Gene_Name_Final` | TEXT |
| `Product_Final` | TEXT |
| `UniProt` | TEXT |
| `Is_Virulence` | REAL |
| `Conservation_breadth` | REAL |
| `Broad_Spectrum` | REAL |
| `Centrality` | REAL |
| `Target_Priority` | REAL |
| `Target_Tier` | TEXT |
| `Final_Target_Score` | REAL |

Indexed: 1 index(es).

### `integrated_adaptive_model` 
_Integrated per-gene adaptive model (centrality + module + ranking features)._  
Rows: **6,425**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Gene_Name` | TEXT |
| `Product` | TEXT |
| `Protein_ID` | TEXT |
| `Centrality` | REAL |
| `Adaptive_Module` | TEXT |
| `Module_Size` | REAL |
| `Final_Target_Score` | REAL |

Indexed: 1 index(es).

### `interpro_target_domains` 
_Residue-level InterPro & deep-learning InterPro-N domain, family, superfamily, and catalytic site intervals across 40 prioritized targets._  
Rows: **317**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Symbol` | TEXT |
| `uniprot_acc` | TEXT |
| `accession` | TEXT |
| `source_db` | TEXT |
| `entry_name` | TEXT |
| `entry_type` | TEXT |
| `start_pos` | INTEGER |
| `end_pos` | INTEGER |
| `is_interpro_n` | INTEGER |

Indexed: 3 index(es).

### `kegg_enrichment` 
_KEGG pathway over-representation per module / in-host set (exact hypergeometric tail, unbiased full-term BH-FDR)._  
Rows: **307**

| column | type |
|--------|------|
| `gene_set` | TEXT |
| `pathway_id` | TEXT |
| `pathway_name` | TEXT |
| `k_overlap` | INTEGER |
| `n_term` | INTEGER |
| `N` | INTEGER |
| `M` | INTEGER |
| `pvalue` | REAL |
| `FDR` | REAL |

Indexed: 1 index(es).

### `manuscript_target_summary` 
_Final manuscript-ready elite target table._  
Rows: **5**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Protein_ID` | TEXT |
| `Product` | TEXT |
| `Final_Target_Score` | REAL |
| `Interpretation` | TEXT |

Indexed: 1 index(es).

### `medchem_descriptors` 
_RDKit 13 canonical descriptors, Pfizer CNS MPO (neuro-melioidosis BBB), SA_Score, PAINS/Brenk alerts, pH 7.4 charge & Gram-negative eNTRY porin flags._  
Rows: **29**

| column | type |
|--------|------|
| `compound` | TEXT |
| `category` | TEXT |
| `chembl_id` | TEXT |
| `canonical_smiles` | TEXT |
| `MW` | REAL |
| `cLogP` | REAL |
| `TPSA` | REAL |
| `HBD` | INTEGER |
| `HBA` | INTEGER |
| `RotB` | INTEGER |
| `Fsp3` | REAL |
| `HeavyAtoms` | INTEGER |
| `Rings` | INTEGER |
| `AromaticRings` | INTEGER |
| `AliphaticRings` | INTEGER |
| `QED` | REAL |
| `SA_Score` | REAL |
| `CNS_MPO` | REAL |
| `Lipinski_violations` | INTEGER |
| `Veber_pass` | INTEGER |
| `PAINS_alerts` | TEXT |
| `Brenk_alerts` | TEXT |
| `pH74_smiles` | TEXT |
| `pH74_formal_charge` | INTEGER |
| `is_zwitterion` | INTEGER |
| `has_primary_amine` | INTEGER |
| `gram_neg_entry_favorable` | INTEGER |

Indexed: 2 index(es).

### `mmpa_matched_pairs` 
_Hussain-Rea 1-cut/2-cut matched molecular pair transformations (4-sig-fig Fold_Change, Delta_Activity, Delta_cLogP, Delta_TPSA)._  
Rows: **262**

| column | type |
|--------|------|
| `Endpoint` | TEXT |
| `Compound_1` | TEXT |
| `Compound_2` | TEXT |
| `SMILES_1` | TEXT |
| `SMILES_2` | TEXT |
| `Core` | TEXT |
| `R1` | TEXT |
| `R2` | TEXT |
| `Transformation` | TEXT |
| `Delta_RotB` | REAL |
| `Delta_Rings` | INTEGER |
| `Delta_MaxRingSize` | INTEGER |
| `Delta_CNS_MPO` | REAL |
| `Delta_MW` | REAL |
| `Delta_cLogP` | REAL |
| `Delta_TPSA` | REAL |
| `Activity_1` | REAL |
| `Activity_2` | REAL |
| `Delta_Activity` | REAL |
| `Abs_Delta_Activity` | REAL |
| `Fold_Change` | REAL |

### `module_activity_by_class` 
_Mean library-normalized log2(TPM+1) module activity per study condition class across all 38 co-expression modules._  
Rows: **6**

| column | type |
|--------|------|
| `Study_Class` | TEXT |
| `Module_1` | REAL |
| `Module_2` | REAL |
| `Module_3` | REAL |
| `Module_4` | REAL |
| `Module_5` | REAL |
| `Module_6` | REAL |
| `Module_7` | REAL |
| `Module_8` | REAL |
| `Module_9` | REAL |
| `Module_10` | REAL |
| `Module_11` | REAL |
| `Module_12` | REAL |
| `Module_13` | REAL |
| `Module_14` | REAL |
| `Module_15` | REAL |
| `Module_16` | REAL |
| `Module_17` | REAL |
| `Module_18` | REAL |
| `Module_19` | REAL |
| `Module_20` | REAL |
| `Module_21` | REAL |
| `Module_22` | REAL |
| `Module_23` | REAL |
| `Module_24` | REAL |
| `Module_25` | REAL |
| `Module_26` | REAL |
| `Module_27` | REAL |
| `Module_28` | REAL |
| `Module_29` | REAL |
| `Module_30` | REAL |
| `Module_31` | REAL |
| `Module_32` | REAL |
| `Module_33` | REAL |
| `Module_34` | REAL |
| `Module_35` | REAL |
| `Module_36` | REAL |
| `Module_37` | REAL |
| `Module_38` | REAL |

### `module_summary` 
_Functional identity of each co-expression module: label, size, enriched KEGG/GO, top product keywords._  
Rows: **38**

| column | type |
|--------|------|
| `Module` | TEXT |
| `n_genes` | INTEGER |
| `label` | TEXT |
| `top_kegg` | TEXT |
| `top_go` | TEXT |
| `top_products` | TEXT |

### `modules` 
_Co-expression network module assignment per gene._  
Rows: **1,072**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Module` | TEXT |
| `Module_Size` | INTEGER |

Indexed: 2 index(es).

### `notable_variants` 
_Expressed variants located in drug-target / AMR genes._  
Rows: **2,558**

| column | type |
|--------|------|
| `Chr` | TEXT |
| `POS` | INTEGER |
| `REF` | TEXT |
| `ALT` | TEXT |
| `AC` | INTEGER |
| `AN` | INTEGER |
| `Gene` | TEXT |
| `Symbol` | TEXT |
| `Product` | TEXT |

### `openfda_drug_labels` 
_Official US FDA SPL drug labels (NDA/ANDA/BLA, Boxed Warnings, Indications, Mechanism, Microbiology, Pharmacology, Dosing, DailyMed links) and top FAERS MedDRA adverse events via openFDA._  
Rows: **23**

| column | type |
|--------|------|
| `compound` | TEXT |
| `drug_role` | TEXT |
| `generic_name` | TEXT |
| `brand_names` | TEXT |
| `application_number` | TEXT |
| `spl_set_id` | TEXT |
| `route` | TEXT |
| `pharm_class_epc` | TEXT |
| `pharm_class_moa` | TEXT |
| `unii` | TEXT |
| `has_boxed_warning` | INTEGER |
| `boxed_warning` | TEXT |
| `indications_and_usage` | TEXT |
| `mechanism_of_action` | TEXT |
| `microbiology_summary` | TEXT |
| `clinical_pharmacology` | TEXT |
| `dosage_and_administration` | TEXT |
| `warnings_and_precautions` | TEXT |
| `drug_interactions` | TEXT |
| `faers_top5_reactions` | TEXT |
| `dailymed_url` | TEXT |
| `openfda_label_id` | TEXT |

Indexed: 1 index(es).

### `operons` 
_Predicted operons (co-transcribed gene units; same strand, intergenic gap <=50bp)._  
Rows: **4,250**

| column | type |
|--------|------|
| `Operon_ID` | TEXT |
| `Chr` | TEXT |
| `Strand` | TEXT |
| `n_genes` | INTEGER |
| `Start` | INTEGER |
| `End` | INTEGER |
| `members` | TEXT |
| `gene_ids` | TEXT |

Indexed: 1 index(es).

### `ortholog_hits` 
_Best blastp ortholog of each gene in 5 key pathogens._  
Rows: **12,753**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `organism` | TEXT |

Indexed: 1 index(es).

### `predicted_function` 
_Guilt-by-association function prediction for uncharacterised genes: inferred KEGG pathway / GO process / product theme from co-expression neighbours (|r|>=0.6)._  
Rows: **1,456**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `n_neighbours` | INTEGER |
| `max_corr` | REAL |
| `predicted_pathway` | TEXT |
| `predicted_process` | TEXT |
| `predicted_theme` | TEXT |
| `top_neighbours` | TEXT |
| `confidence` | REAL |

Indexed: 1 index(es).

### `qsar_model_benchmarks` 
_Scaffold-split & nested-CV QSAR benchmark metrics across ChEMBL B. pseudomallei targets (pKi_CanB, pKi_CanG, pActivity_Mip) and whole-cell pMIC._  
Rows: **40**

| column | type |
|--------|------|
| `Target` | TEXT |
| `Feature_Set` | TEXT |
| `Model` | TEXT |
| `Validation_Protocol` | TEXT |
| `N_Train` | INTEGER |
| `N_Test` | INTEGER |
| `N_Features` | INTEGER |
| `Train_CV_R2` | REAL |
| `Train_CV_RMSE` | REAL |
| `Train_CV_r` | REAL |
| `Test_R2` | REAL |
| `Test_RMSE` | REAL |
| `Test_MAE` | REAL |
| `Test_Pearson_r` | REAL |
| `Test_Spearman_rho` | REAL |

Indexed: 3 index(es).

### `qsar_predictions` 
_Out-of-fold CV and scaffold-holdout QSAR predictions for all 183 curated ChEMBL B. pseudomallei compounds (100% non-null Compound_IDs)._  
Rows: **732**

| column | type |
|--------|------|
| `Compound_ID` | TEXT |
| `SMILES` | TEXT |
| `canonical_smiles` | TEXT |
| `Target` | TEXT |
| `Split` | TEXT |
| `Actual` | REAL |
| `Prediction` | REAL |
| `Predicted` | REAL |
| `Residual` | REAL |
| `Predicted_pKi` | REAL |
| `Best_Model` | TEXT |
| `Best_Feature_Set` | TEXT |
| `Train_CV_R2` | REAL |
| `Train_CV_r` | REAL |
| `Test_R2` | REAL |
| `Test_Pearson_r` | REAL |
| `Compound_Name` | TEXT |

Indexed: 2 index(es).

### `qsar_tukey_tiers` 
_Tukey HSD family-wise statistical model tiering (alpha=0.05) over QSAR CV/holdout residuals._  
Rows: **40**

| column | type |
|--------|------|
| `Target` | TEXT |
| `Model_Key` | TEXT |
| `Mean_Abs_Error` | REAL |
| `Tier` | TEXT |
| `p_vs_Best` | REAL |
| `Distinguishable_From_Best` | INTEGER |

Indexed: 2 index(es).

### `regulatory_edges` 
_Curated regulator->target edges (optimized regulatory network)._  
Rows: **15,963**

| column | type |
|--------|------|
| `Regulator` | TEXT |
| `Target` | TEXT |
| `Correlation` | REAL |

Indexed: 2 index(es).

### `resistance_mutations` 
_Curated, PubMed-verified known B. pseudomallei antimicrobial-resistance mutations/mechanisms (gene, locus tag, drug, mechanism, specific change, effect, evidence, PMID+DOI)._  
Rows: **18**

| column | type |
|--------|------|
| `gene` | TEXT |
| `locus_tag` | TEXT |
| `drug` | TEXT |
| `drug_class` | TEXT |
| `mechanism_type` | TEXT |
| `change` | TEXT |
| `effect` | TEXT |
| `evidence` | TEXT |
| `pmid` | TEXT |
| `doi` | TEXT |
| `reference` | TEXT |
| `source` | TEXT |

Indexed: 2 index(es).

### `sali_activity_cliffs` 
_Structure-Activity Landscape Index (SALI) activity-cliff pairs across ChEMBL B. pseudomallei enzyme and whole-cell MIC series._  
Rows: **673**

| column | type |
|--------|------|
| `Endpoint` | TEXT |
| `Compound_1` | TEXT |
| `Compound_2` | TEXT |
| `idx_i` | INTEGER |
| `idx_j` | INTEGER |
| `smiles_i` | TEXT |
| `smiles_j` | TEXT |
| `Activity_1` | REAL |
| `Activity_2` | REAL |
| `Delta_Activity` | REAL |
| `Similarity` | REAL |
| `SALI` | REAL |

Indexed: 3 index(es).

### `samples` 
_Per-sample metadata: SRA/ENA accessions, study, condition class, layout, QC tier (A=atlas-ready..D=host-associated) and featureCounts QC metrics._  
Rows: **212**

| column | type |
|--------|------|
| `Sample_ID` | TEXT |
| `FASTQ` | TEXT |
| `Layout` | TEXT |
| `Pair` | TEXT |
| `Size` | REAL |
| `Total_Reads` | REAL |
| `Assigned` | REAL |
| `Assignment_Rate` | REAL |
| `QC_Class` | TEXT |
| `run_accession` | TEXT |
| `study_accession` | TEXT |
| `experiment_accession` | TEXT |
| `sample_accession` | TEXT |
| `scientific_name` | TEXT |
| `library_strategy` | TEXT |
| `library_source` | TEXT |
| `library_selection` | TEXT |
| `instrument_platform` | TEXT |
| `instrument_model` | TEXT |
| `study_title` | TEXT |
| `sample_title` | TEXT |
| `fastq_ftp` | TEXT |
| `Study_Class` | TEXT |
| `Assignment_Rate_prestrand` | REAL |
| `QC_Class_prestrand` | TEXT |
| `Layout_detected` | TEXT |
| `Strand_setting` | INTEGER |
| `FC_Total` | REAL |
| `FC_Assigned` | REAL |
| `FC_Pct_Assigned` | REAL |
| `FC_Pct_Unmapped` | REAL |
| `FC_Pct_NoFeature` | REAL |
| `FC_Pct_MultiMap` | REAL |
| `FC_Pct_Ambiguity` | REAL |
| `In_Filtered_Matrix` | INTEGER |
| `QC_Tier` | TEXT |
| `Host_Organism` | TEXT |
| `Specimen_Context` | TEXT |
| `Isolation_Source` | TEXT |
| `Sample_Role` | TEXT |
| `Perturbation` | TEXT |
| `Antibiotic` | TEXT |

Indexed: 6 index(es).

### `schrodinger_admet` 
_Schrödinger 2026-3 LigPrep (Epik pH 7.0, OPLS4) + QikProp 3D pharmaceutical ADMET properties (QPlogPo/w, QPlogS, QPPCaco, QPlogBB CNS, QPlogHERG, % oral absorption, #stars) for 22 drugs & probes._  
Rows: **22**

| column | type |
|--------|------|
| `compound` | TEXT |
| `category` | TEXT |
| `mol_MW` | REAL |
| `qikprop_stars` | INTEGER |
| `CNS_activity` | INTEGER |
| `SASA` | REAL |
| `volume` | REAL |
| `donorHB` | REAL |
| `accptHB` | REAL |
| `QPlogPo_w` | REAL |
| `QPlogS` | REAL |
| `QPPCaco_nm_s` | REAL |
| `QPlogBB_CNS` | REAL |
| `QPPMDCK_nm_s` | REAL |
| `QPlogKhsa` | REAL |
| `QPlogHERG` | REAL |
| `Pct_Human_Oral_Absorption` | REAL |
| `PSA_3D` | REAL |
| `Lipinski_RO5_violations` | INTEGER |
| `Jorgensen_RO3_violations` | INTEGER |

Indexed: 1 index(es).

### `schrodinger_docking` 
_Schrödinger 2026-3 Glide SP molecular docking scores (kcal/mol, Emodel, H-bond, lipophilic terms) across druggable virulence ATPases (sctN, bsaS, tssH) and PenA (3W4P)._  
Rows: **92**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Target_Symbol` | TEXT |
| `Structure_ID` | TEXT |
| `Pocket` | TEXT |
| `Compound` | TEXT |
| `Docking_Score_kcal_mol` | REAL |
| `Glide_GScore` | REAL |
| `Glide_Emodel` | REAL |
| `Glide_Energy` | REAL |
| `Glide_HBond` | REAL |
| `Glide_Lipo` | REAL |

Indexed: 1 index(es).

### `schrodinger_mmgbsa_selectivity` 
_Schrodinger Glide SP + Prime MM-GBSA binding free energies (dG_Bind) and human mitochondrial F1-ATPase (ATP5F1B, P06576) counter-screen selectivity (ddG)._  
Rows: **115**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Target_Symbol` | TEXT |
| `Structure_ID` | TEXT |
| `Pocket` | TEXT |
| `Compound` | TEXT |
| `Scoring_Method` | TEXT |
| `Docking_Score_kcal_mol` | REAL |
| `Glide_Emodel` | REAL |
| `Glide_Energy` | REAL |
| `MMGBSA_dG_Bind_kcal_mol` | REAL |
| `MMGBSA_Coulomb` | REAL |
| `MMGBSA_Lipo` | REAL |
| `MMGBSA_vdW` | REAL |
| `MMGBSA_Solv_GB` | REAL |
| `Lig_Strain_kcal_mol` | REAL |
| `Human_ATP5F1B_Docking_kcal_mol` | REAL |
| `Human_ATP5F1B_dG_Bind_kcal_mol` | REAL |
| `ddG_Selectivity_vs_ATP5F1B` | REAL |
| `dDocking_Selectivity_vs_ATP5F1B` | REAL |
| `Selectivity_Window` | TEXT |

Indexed: 3 index(es).

### `schrodinger_sitemap` 
_Schrödinger 2026-3 PrepWizard + SiteMap binding-pocket druggability evaluation (SiteScore, Dscore, volume, hydrophobic/hydrophilic balance, pocket residues) across 6 flagship targets._  
Rows: **18**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Symbol` | TEXT |
| `Structure_Source` | TEXT |
| `Mean_pLDDT` | REAL |
| `Role` | TEXT |
| `Site_Rank` | INTEGER |
| `Site_Title` | TEXT |
| `SiteScore` | REAL |
| `Dscore` | REAL |
| `Druggability_Class` | TEXT |
| `Volume_A3` | REAL |
| `Site_Points` | REAL |
| `Hydrophobic` | REAL |
| `Hydrophilic` | REAL |
| `Balance` | REAL |
| `Center_X` | REAL |
| `Center_Y` | REAL |
| `Center_Z` | REAL |
| `Pocket_Residues` | TEXT |

Indexed: 1 index(es).

### `species_comparison` 
_Comparative genomics vs avirulent B. thailandensis (RBH ortholog + % identity) and B. mallei (non-CDS loci excluded from protein BLAST orthology calls)._  
Rows: **6,425**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Symbol` | TEXT |
| `Product` | TEXT |
| `Is_Virulence` | INTEGER |
| `Bthai_pident` | REAL |
| `Bthai_ortholog` | REAL |
| `In_Bmallei` | INTEGER |
| `Pathogenicity_candidate` | INTEGER |

Indexed: 1 index(es).

### `ssgsea_by_condition` 
_Mean ssGSEA pathway-activity per condition class (heatmap-ready)._  
Rows: **714**

| column | type |
|--------|------|
| `term` | TEXT |
| `Study_Class` | TEXT |
| `nes` | REAL |

### `ssgsea_scores` 
_Single-sample GSEA: per-sample pathway-activity score (NES) for KEGG + custom sets._  
Rows: **25,228**

| column | type |
|--------|------|
| `Sample_ID` | TEXT |
| `term` | TEXT |
| `nes` | REAL |

Indexed: 1 index(es).

### `string_ppi_edges` 
_STRING (taxon 272560) physical & functional protein-protein interaction edges across 222 prioritized targets cross-checked against RNA-seq co-expression & operons._  
Rows: **2,052**

| column | type |
|--------|------|
| `Gene_A` | TEXT |
| `Symbol_A` | TEXT |
| `Gene_B` | TEXT |
| `Symbol_B` | TEXT |
| `stringId_A` | TEXT |
| `stringId_B` | TEXT |
| `combined_score` | REAL |
| `escore` | REAL |
| `dscore` | REAL |
| `nscore` | REAL |
| `fscore` | REAL |
| `pscore` | REAL |
| `ascore` | REAL |
| `tscore` | REAL |
| `in_atlas_coexpression` | INTEGER |
| `same_operon` | INTEGER |

Indexed: 2 index(es).

### `structure_ready_targets` 
_Targets classified for structural/docking work with Protein_ID._  
Rows: **106**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Host_Network_Degree` | INTEGER |
| `Gene_Name` | TEXT |
| `Product` | TEXT |
| `log2FoldChange` | REAL |
| `padj` | REAL |
| `Functional_Category` | TEXT |
| `Module` | TEXT |
| `Global_Network_Degree` | REAL |
| `DE_Class` | TEXT |
| `Virulence_Associated` | TEXT |
| `Target_Score` | REAL |
| `Priority_Index` | REAL |
| `Target_Tier` | TEXT |
| `Protein_ID` | TEXT |
| `Structure_Class` | TEXT |
| `Structure_Priority` | TEXT |

Indexed: 2 index(es).

### `studies` 
_One row per BioProject/study: sample count, title, condition classes, median featureCounts assignment rate._  
Rows: **18**

| column | type |
|--------|------|
| `study_accession` | TEXT |
| `n_samples` | INTEGER |
| `study_title` | TEXT |
| `study_classes` | TEXT |
| `median_assignment` | REAL |
| `scientific_names` | TEXT |

Indexed: 1 index(es).

### `study_design` 
_Per-study experimental design: context, host, control vs case counts, perturbations, antibiotics, comparability._  
Rows: **18**

| column | type |
|--------|------|
| `study_accession` | TEXT |
| `n_samples` | INTEGER |
| `study_title` | TEXT |
| `context` | TEXT |
| `host` | TEXT |
| `n_control` | INTEGER |
| `n_case` | INTEGER |
| `perturbations` | TEXT |
| `antibiotics` | TEXT |
| `has_controls` | INTEGER |
| `comparable` | INTEGER |

### `study_methodology` 
_Per-study (BioProject) methodology: treatment/condition, exposure/timing, strain, and full sequencing approach (platform, instrument, library strategy/selection, SE/PE, strandedness, read length, depth/bases from ENA), n_samples and QC._  
Rows: **18**

| column | type |
|--------|------|
| `study_accession` | TEXT |
| `study_title` | TEXT |
| `study_class` | TEXT |
| `n_samples` | INTEGER |
| `strain` | TEXT |
| `treatment_condition` | TEXT |
| `exposure_timing` | TEXT |
| `perturbation` | TEXT |
| `antibiotic` | TEXT |
| `platform` | TEXT |
| `instrument_model` | TEXT |
| `library_strategy` | TEXT |
| `library_selection` | TEXT |
| `layout` | TEXT |
| `strandedness` | TEXT |
| `read_length_bp` | INTEGER |
| `mean_reads_M` | REAL |
| `total_bases_Gbp` | REAL |
| `median_assignment_pct` | REAL |
| `qc_tiers` | TEXT |
| `paper_reference` | TEXT |
| `paper_pmid` | TEXT |
| `paper_doi` | TEXT |
| `ena_url` | TEXT |

Indexed: 1 index(es).

### `target_scorecard` 
_Integrated drug-target scorecard: Target_Priority combining host induction, centrality, virulence, conservation, druggable family, structure, accessibility, essentiality, minus AMR._  
Rows: **6,425**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Symbol` | TEXT |
| `Product` | TEXT |
| `Target_Priority` | REAL |
| `Tier` | TEXT |
| `host_log2FC` | REAL |
| `Centrality` | REAL |
| `Is_Virulence` | INTEGER |
| `Broad_Spectrum` | INTEGER |
| `Conservation_breadth` | INTEGER |
| `Druggable_Family` | TEXT |
| `Known_Drug_Class` | TEXT |
| `Accessibility` | TEXT |
| `Is_AMR` | INTEGER |
| `UniProt` | TEXT |
| `PDB` | TEXT |
| `essential` | INTEGER |

Indexed: 1 index(es).

### `therapeutic_bottlenecks` 
_Central, multi-functional core genes acting as therapeutic bottlenecks._  
Rows: **394**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Gene_Name` | TEXT |
| `Product` | TEXT |
| `Centrality` | REAL |
| `Adaptive_Features` | TEXT |
| `Therapeutic_Score` | REAL |

Indexed: 1 index(es).

### `top_regulatory_hubs` 
_Highest-degree hub genes in the regulatory network._  
Rows: **3,351**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Degree` | INTEGER |

Indexed: 1 index(es).

### `variant_annotations` 
_RNA-seq variants in drug-target/AMR genes translated to amino-acid changes (missense/synonymous/nonsense/indel), flagged for AMR genes and matches to curated known resistance mutations (resistance_mutations)._  
Rows: **2,558**

| column | type |
|--------|------|
| `Chr` | TEXT |
| `POS` | INTEGER |
| `REF` | TEXT |
| `ALT` | TEXT |
| `AC` | INTEGER |
| `AN` | INTEGER |
| `Gene` | TEXT |
| `Symbol` | TEXT |
| `Product` | TEXT |
| `effect` | TEXT |
| `aa_change` | TEXT |
| `is_amr_gene` | INTEGER |
| `in_known_resistance_gene` | INTEGER |
| `matches_known_mutation` | TEXT |
| `matched_drug` | TEXT |

Indexed: 2 index(es).

### `variant_genes` 
_Per-gene expressed-variant burden (RNA-seq SNPs/indels, Tier-A samples, bcftools)._  
Rows: **6,078**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `n_variants` | INTEGER |
| `max_alt_samples` | INTEGER |
| `Symbol` | TEXT |
| `Product` | TEXT |
| `Is_AMR` | INTEGER |

Indexed: 1 index(es).

### `v_gene_summary` (view)
_convenience view_  
Rows: **6,425**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Gene_Name` | TEXT |
| `Product` | TEXT |
| `UniProt` | TEXT |
| `EC_Number` | TEXT |
| `KEGG` | TEXT |
| `Pfam` | TEXT |
| `Function` | TEXT |
| `Is_AMR` | INTEGER |
| `Is_Virulence` | INTEGER |
| `Broad_Spectrum` | INTEGER |
| `Conservation_breadth` | INTEGER |
| `Module` | TEXT |
| `host_log2FC` | REAL |
| `host_padj` | REAL |
| `DE_Class` | TEXT |
| `core_centrality` | NUM |
| `Target_Priority` | REAL |
| `Target_Tier` | TEXT |
| `Final_Target_Score` | NUM |
| `Bottleneck_Score` | REAL |
| `Docking_Score` | REAL |
| `Druggable_Family` | TEXT |
| `Known_Drug_Class` | TEXT |

### `v_in_host_program` (view)
_convenience view_  
Rows: **2,515**

| column | type |
|--------|------|
| `Gene` | TEXT |
| `Gene_Name` | TEXT |
| `Product` | TEXT |
| `UniProt` | TEXT |
| `log2FoldChange` | REAL |
| `padj` | REAL |
| `Is_Virulence` | REAL |
| `Centrality` | REAL |
| `Final_Target_Score` | NUM |
| `Target_Priority` | REAL |
| `Target_Tier` | TEXT |
| `Conservation_breadth` | REAL |
| `Broad_Spectrum` | REAL |

### `v_sample_summary` (view)
_convenience view_  
Rows: **212**

| column | type |
|--------|------|
| `Sample_ID` | TEXT |
| `study_accession` | TEXT |
| `Study_Class` | TEXT |
| `QC_Tier` | TEXT |
| `Assignment_Rate` | REAL |
| `Layout` | TEXT |
| `instrument_model` | TEXT |
| `Transport` | REAL |
| `Secretion` | REAL |
| `Stress` | REAL |
| `Membrane` | REAL |
| `Motility` | REAL |
| `Regulation` | REAL |
