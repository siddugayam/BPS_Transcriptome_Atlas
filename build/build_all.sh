#!/bin/bash
# Rebuild the entire BPS Transcriptome Atlas package from the pipeline outputs.
# Run from the PROJECT ROOT (the dir containing counts/ metadata/ results/).
#   bash BPS_Transcriptome_Atlas/build/build_all.sh
set -e
B=BPS_Transcriptome_Atlas/build
echo "== 01 assemble data ==";        python3 $B/01_assemble_data.py
echo "== 02 build database ==";       python3 $B/02_build_database.py
echo "== 03 GPU atlas ==";            python3 $B/03_build_atlas.py
echo "== 06 UniProt (network*) ==";   python3 $B/06_fetch_uniprot.py   || echo "  (cached/skipped)"
echo "== 07 enrichment table ==";     python3 $B/07_build_enrichment.py
echo "== 08 AMR/VFDB/ortho (net*) =="; python3 $B/08_sequence_search.py || echo "  (cached/skipped)"
echo "== 09 GO/KEGG (network*) ==";   python3 $B/09_pathway_enrichment.py || echo "  (cached/skipped)"
echo "== 10 integrate ==";            python3 $B/10_integrate.py
echo "== 11 sample design (net*) =="; python3 $B/11_sample_design.py   || echo "  (cached/skipped)"
echo "== 12 characterize clusters =="; python3 $B/12_characterize_clusters.py
for p in 16_genomic_context 17_protein_features 18_drug_data 19_operons 20_drug_molecules \
         21_gsea 22_more_gsea 25_host_mouse 27_function_prediction 30_essentiality \
         29_drug_likeness 28_target_scorecard 31_bthai_compare 32_genomic_islands \
         33_variants 35_resistance_mutations 36_annotate_variants 37_amrfinder \
         38_amr_host 39_study_methodology 40_clinical_and_pharmacology \
         41_chembl_and_medchem 42_pdb_interpro_string 43_host_targets_and_literature \
         44_alphafold_pae_and_foldseek 45_integrate_translational_v13 46_mmgbsa_and_selectivity \
         47_qsar_and_mmpa 48_integrate_v14 50_upgrade_and_enrich_v15 49_build_static_portal ; do
  echo "== $p =="; python3 $B/$p.py || echo "  (cached/skipped $p)"
done
[ -f "$B/34_bmallei.sh" ] && { echo "== 34 bmallei =="; bash $B/34_bmallei.sh || echo "  (cached/skipped 34)"; }
echo "== 04 notebook ==";             python3 $B/04_make_notebook.py
echo "== 05 docs ==";                 python3 $B/05_make_docs.py
echo "DONE.  (* = steps that fetch external data on first run; cached afterwards)"
