# Data Dictionary — `data/` flat files

Every analysis table is shipped as CSV (large matrices also as Parquet). Grouped by theme; the same content is queryable in the SQLite DB.

## Expression matrices (genes × samples)  — `data/expression/`
| file | rows | cols |
|------|------|------|
| `bmallei_expression.csv` | 6375 | 2 |
| `counts_deseq2_normalized.csv` | 6375 | 213 |
| `counts_deseq2_normalized.parquet` | — | Parquet binary mirror |
| `counts_filtered.csv` | 6375 | 202 |
| `counts_log2.csv` | 6375 | 202 |
| `counts_log2.parquet` | — | Parquet binary mirror |
| `counts_raw.csv` | 6375 | 213 |
| `counts_raw.parquet` | — | Parquet binary mirror |
| `counts_vst.csv` | 6375 | 213 |
| `counts_vst.parquet` | — | Parquet binary mirror |
| `counts_vst_batch_corrected.csv` | 6375 | 213 |
| `counts_vst_batch_corrected.parquet` | — | Parquet binary mirror |
| `cpm.csv` | 6375 | 213 |
| `cpm.parquet` | — | Parquet binary mirror |
| `tpm.csv` | 6375 | 213 |
| `tpm.parquet` | — | Parquet binary mirror |

## Sample metadata & QC  — `data/samples/`
| file | rows | cols |
|------|------|------|
| `design_metadata.csv` | 212 | 6 |
| `ena_attributes.csv` | 212 | 10 |
| `qc_metrics.csv` | 212 | 8 |
| `sample_metadata.csv` | 212 | 42 |
| `sample_metadata.parquet` | — | Parquet binary mirror |

## Gene catalogue  — `data/genes/`
| file | rows | cols |
|------|------|------|
| `essential_genes.csv` | 6425 | 6 |
| `gene_annotation.csv` | 6425 | 4 |
| `gene_annotation.parquet` | — | Parquet binary mirror |
| `gene_annotation_enriched.csv` | 6425 | 20 |
| `gene_biochemistry_xrefs.csv` | 6425 | 28 |
| `gene_go_terms.csv` | 12013 | 4 |
| `gene_lengths.csv` | 6375 | 2 |
| `legacy_locus_map.csv` | 5722 | 2 |
| `pmc3950516_essential_loci.csv` | 505 | 2 |
| `predicted_function.csv` | 1456 | 8 |
| `protein_features.csv` | 6425 | 13 |

## Differential expression (DESeq2)  — `data/differential_expression/`
| file | rows | cols |
|------|------|------|
| `annotated_deseq2_results.csv` | 6375 | 13 |
| `annotated_significant_degs.csv` | 2738 | 13 |
| `conserved_virulence_core.csv` | 183 | 5 |
| `core_adaptive_genes.csv` | 1156 | 1 |
| `deg_overlap_summary.csv` | 7 | 2 |
| `deseq2_biofilm_vs_pure.csv` | 6375 | 7 |
| `deseq2_host_vs_nonhost.csv` | 6375 | 7 |
| `deseq2_host_vs_pure.csv` | 6375 | 7 |
| `deseq2_mouse_vs_human.csv` | 6375 | 7 |
| `deseq2_mouse_vs_pure.csv` | 6375 | 7 |
| `deseq2_stress_vs_pure.csv` | 6375 | 7 |
| `functional_annotated_degs.csv` | 2944 | 14 |

## Co-expression & regulatory networks  — `data/networks/`
| file | rows | cols |
|------|------|------|
| `annotated_host_network_hubs.csv` | 1487 | 11 |
| `core_adaptive_network.csv` | 900 | 3 |
| `core_network_centrality.csv` | 394 | 2 |
| `gene_network_edges.csv` | 13813 | 3 |
| `host_network_hubs.csv` | 1487 | 2 |
| `host_specific_network.csv` | 35910 | 3 |
| `network_hub_genes.csv` | 1072 | 2 |
| `optimized_regulatory_network.csv` | 15963 | 3 |
| `regulatory_network_edges.parquet` | — | Parquet binary mirror |
| `string_ppi_edges.csv` | 2052 | 16 |
| `top_regulatory_hubs.csv` | 3351 | 2 |

## Functional modules  — `data/modules/`
| file | rows | cols |
|------|------|------|
| `adaptive_module_biology.csv` | 78 | 4 |
| `adaptive_network_modules.csv` | 394 | 3 |
| `annotated_network_modules.csv` | 278 | 5 |
| `differential_module_activation.csv` | 66 | 8 |
| `functional_overrepresentation.csv` | 7 | 6 |
| `gene_kegg_pathways.csv` | 4596 | 3 |
| `go_enrichment.csv` | 770 | 10 |
| `gsea_results.csv` | 2904 | 8 |
| `kegg_enrichment.csv` | 307 | 9 |
| `module_activity_by_class.csv` | 6 | 39 |
| `module_activity_matrix.csv` | 212 | 12 |
| `module_activity_zscores.csv` | 201 | 12 |
| `module_function_identity.csv` | 22 | 5 |
| `module_host_bias.csv` | 12 | 3 |
| `network_modules.csv` | 1072 | 3 |

## Adaptive-state scores  — `data/adaptive_states/`
| file | rows | cols |
|------|------|------|
| `adaptive_axis_statistics.csv` | 30 | 7 |
| `adaptive_axis_summary.csv` | 6 | 2 |
| `adaptive_state_class_means.csv` | 6 | 7 |
| `adaptive_state_scores.csv` | 212 | 8 |
| `adaptive_transition_deltas.csv` | 24 | 3 |
| `integrated_adaptive_model.csv` | 6425 | 8 |

## Drug-target prioritisation, ChEMBL & RDKit medchem  — `data/drug_targets/`
| file | rows | cols |
|------|------|------|
| `chembl_bioactivities.csv` | 847 | 19 |
| `chembl_drugs_and_warnings.csv` | 31 | 16 |
| `chembl_qsar_matrix.csv` | 183 | 7 |
| `drug_molecules.csv` | 16 | 14 |
| `drug_target_prioritization.csv` | 1487 | 14 |
| `final_target_ranking.csv` | 213 | 18 |
| `final_target_rankings.csv` | 106 | 20 |
| `high_confidence_drug_targets.csv` | 213 | 13 |
| `high_priority_drug_targets.csv` | 46 | 6 |
| `master_regulators.csv` | 56 | 7 |
| `medchem_descriptors.csv` | 29 | 27 |
| `mmpa_matched_pairs.csv` | 262 | 21 |
| `qsar_model_benchmarks.csv` | 40 | 15 |
| `qsar_model_benchmarks_coefficients.csv` | 11 | 6 |
| `qsar_predictions.csv` | 732 | 17 |
| `qsar_tukey_tiers.csv` | 40 | 6 |
| `sali_activity_cliffs.csv` | 673 | 15 |
| `schrodinger_admet.csv` | 22 | 20 |
| `target_scorecard.csv` | 6425 | 17 |
| `therapeutic_bottlenecks.csv` | 394 | 6 |
| `top_novel_targets.csv` | 108 | 14 |
| `top_regulatory_targets.csv` | 46 | 14 |
| `top_virulence_targets.csv` | 105 | 14 |

## Experimental PDB, AlphaFold PAE, InterPro, Foldseek & Schrödinger  — `data/structures/`
| file | rows | cols |
|------|------|------|
| `alphafold_pae_domains.csv` | 9 | 11 |
| `alphafold_target_inventory.csv` | 100 | 22 |
| `antivirulence_ligand_classes.csv` | 5 | 5 |
| `atpase_motif_analysis.csv` | 5 | 9 |
| `docking_strategy_table.csv` | 5 | 21 |
| `elite_docking_targets.csv` | 5 | 20 |
| `experimental_pdb_structures.csv` | 333 | 13 |
| `foldseek_structural_homologs.csv` | 853 | 11 |
| `interpro_target_domains.csv` | 317 | 10 |
| `manuscript_target_summary.csv` | 5 | 5 |
| `pdb_structure_queries.csv` | 5 | 21 |
| `schrodinger_docking.csv` | 92 | 11 |
| `schrodinger_mmgbsa_selectivity.csv` | 115 | 20 |
| `schrodinger_sitemap.csv` | 18 | 19 |
| `structure_preparation_plan.csv` | 5 | 5 |
| `structure_ready_targets.csv` | 106 | 17 |

## Figures (PNG)  — `data/figures/`
`adaptive_state_scores_heatmap.png`, `adaptive_transition_heatmap.png`, `atlas_overview.png`, `core_adaptive_network.png`, `functional_enrichment_heatmap.png`, `gene_coexpression_network.png`, `host_specific_network.png`, `mmpa_sali_landscape.png`, `module_activity_heatmap.png`, `optimized_regulatory_network.png`, `pca_by_class.png`, `pca_plot.png`, `qsar_feature_importance_pActivity_Mip.png`, `qsar_feature_importance_pKi_CanB.png`, `qsar_feature_importance_pKi_CanG.png`, `qsar_feature_importance_pMIC_WholeCell.png`, `qsar_parity_grid.png`, `regulatory_network.png`, `sample_clustering_heatmap.png`

## AMR, virulence & ortholog annotation  — `data/annotation/`
| file | rows | cols |
|------|------|------|
| `homology_flags.csv` | 6425 | 8 |

## UMAP sample & gene atlases  — `data/atlas/`
| file | rows | cols |
|------|------|------|
| `gene_embedding.csv` | 3000 | 7 |
| `sample_embedding.csv` | 212 | 11 |

## ClinicalTrials.gov & FDA/PubChem pharmacology  — `data/clinical/`
| file | rows | cols |
|------|------|------|
| `clinical_trials.csv` | 23 | 18 |
| `drug_fda_pharmacology.csv` | 27 | 11 |
| `openfda_drug_labels.csv` | 23 | 22 |

## Host dual-RNA-seq Reactome & OpenTargets/HPA host-directed therapy  — `data/host_response/`
| file | rows | cols |
|------|------|------|
| `host_directed_targets.csv` | 32 | 15 |
| `host_reactome_pathways.csv` | 604 | 10 |

## Europe PMC open-access translational literature  — `data/literature/`
| file | rows | cols |
|------|------|------|
| `curated_literature.csv` | 268 | 13 |

## host  — `data/host/`
| file | rows | cols |
|------|------|------|
| `mouse_host_expression.csv` | 35506 | 6 |
