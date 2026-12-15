#!/bin/bash
# Full rebuild after re-quantification (run from PROJECT ROOT).
# Swaps corrected counts -> re-runs DESeq + analysis pipeline -> batch-correct ->
# repackages (offline: reuses cached gene-level annotation). Logs to /tmp/rebuild.log
cd "/media/beerus/DATA Dump/BPS_Dynamics" || exit 1
B=BPS_Transcriptome_Atlas/build
S=Scripts_copy
step(){ echo -e "\n######## $* ########"; }
run(){ echo ">>> $1"; timeout 1200 python3 "$S/$1" >/dev/null 2>>/tmp/rebuild.err || echo "   (FAIL $1)"; }

step "1. Swap corrected counts + re-tier QC"
if [ -n "$SKIP_SWAP" ]; then echo "  SKIP_SWAP set — counts/metadata already prepared (e.g. new-study integration)"; \
else python3 $B/14_rebuild_after_requant.py || { echo "ABORT: step 14 failed"; exit 1; }; fi

step "2. DESeq2 (R) on corrected counts"
Rscript $S/deseq2_execution_template.R >/dev/null 2>>/tmp/rebuild.err && echo "  DESeq OK" || echo "  (DESeq FAIL)"

step "2b. Batch-effect correction (limma — must precede co-expression & UMAP)"
Rscript $B/15_batch_correct.R 2>>/tmp/rebuild.err && echo "  batch-correct OK" || echo "  (batch FAIL)"

step "3. Re-run counts-dependent analysis pipeline"
for s in build_normalized_matrix highly_variable_genes normalize_and_pca clustering_heatmap \
 gene_coexpression_network optimized_regulatory_network regulatory_network_inference host_specific_network \
 detect_network_modules annotate_modules module_activity_analysis differential_module_activation \
 functional_module_enrichment deg_overlap_analysis annotate_deseq_results functional_enrichment_analysis \
 functional_enrichment_analysis_2 functional_overrepresentation enrichment_heatmap conserved_virulence_core \
 virulence_signature_discovery annotate_regulatory_hubs adaptive_state_scoring adaptive_state_clustering \
 adaptive_trajectory_clustering adaptive_transition_model adaptive_axis_statistics adaptive_axis_analysis \
 core_adaptive_network adaptive_module_detection adaptive_module_annotation regulatory_driver_analysis \
 module_function_identity master_regulator_prioritization integrated_adaptive_model network_bootstrap_validation \
 annotate_host_network drug_target_prioritization drug_target_prioritization_2 therapeutic_bottleneck_analysis \
 high_confidence_targets final_target_ranking structure_target_pipeline target_conservation_analysis \
 docking_candidate_selection alphafold_structure_fetch build_fasta_pull_list pdb_structure_mapping \
 structure_preparation_plan atpase_motif_analysis antivirulence_ligand_classes ligand_library_planner \
 manuscript_target_summary manuscript_summary_tables build_adaptive_atlas_database systems_summary_report ; do
  run $s.py
done

step "5. Repackage (offline — reuse cached annotation)"
for p in 01_assemble_data 02_build_database 11_sample_design 03_build_atlas 07_build_enrichment \
         09_pathway_enrichment 10_integrate 12_characterize_clusters 16_genomic_context \
         17_protein_features 18_drug_data 19_operons 20_drug_molecules 21_gsea 22_more_gsea \
         25_host_mouse 27_function_prediction 30_essentiality 29_drug_likeness 28_target_scorecard \
         31_bthai_compare 32_genomic_islands 35_resistance_mutations 05_make_docs ; do
  echo ">>> build/$p"; python3 $B/$p.py >/dev/null 2>>/tmp/rebuild.err || echo "   (FAIL build/$p)"
done

step "DONE"

# ---- Manual heavy / data-dependent steps (NOT auto-run above; build/02 drops their tables) ----
#   Resistance & mutation layer — after a full rebuild, run in this order:
#     python3 build/33_variants.py             # RNA-seq variant calling over Tier-A BAMs (heavy)
#     python3 build/35_resistance_mutations.py # curated PubMed-verified known resistance mutations (also in loop)
#     python3 build/36_annotate_variants.py    # translate variants -> aa changes, flag AMR/known (needs 33 + 35)
#     python3 build/37_amrfinder.py            # AMRFinderPlus resistome (needs conda ncbi-amrfinderplus)
#     python3 build/38_amr_host.py             # AMR x in-host survival integration (needs 35/36/37 + host DE)
#   bash    build/34_bmallei.sh                # B. mallei comparative expression
