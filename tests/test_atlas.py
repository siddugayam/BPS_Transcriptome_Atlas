#!/usr/bin/env python3
"""
Smoke / integrity tests for the BPS Transcriptome Atlas (v1.2.0).
Run:  python3 tests/test_atlas.py     (from the package root)
Exits non-zero on any failure.
"""
import os, sqlite3, sys
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DB = os.path.join(ROOT, "database", "bps_transcriptome.db")
fails = []

def check(name, cond, detail=""):
    print(("  PASS " if cond else "  FAIL ") + name + ("" if cond else f"  [{detail}]"))
    if not cond:
        fails.append(name)

print("== Database integrity ==")
con = sqlite3.connect(DB)
check("PRAGMA integrity_check == ok", con.execute("PRAGMA integrity_check").fetchone()[0] == "ok")
def n(t): return con.execute(f'SELECT COUNT(*) FROM "{t}"').fetchone()[0]
for tbl, lo in [("samples", 212), ("studies", 18), ("genes", 6425), ("expression", 1_351_500),
                ("differential_expression", 38_250), ("coexpression_edges", 10_000),
                ("target_scorecard", 6425), ("drug_target_crossref", 1000),
                ("atlas_gene_clusters", 12), ("study_design", 18), ("study_methodology", 18),
                ("resistance_mutations", 18), ("amr_host_profile", 104), ("gene_go_terms", 5000),
                ("schrodinger_sitemap", 15), ("schrodinger_docking", 80), ("schrodinger_admet", 20),
                ("clinical_trials", 10), ("drug_fda_pharmacology", 25),
                ("chembl_drugs_and_warnings", 25), ("chembl_bioactivities", 800),
                ("medchem_descriptors", 25), ("experimental_pdb_structures", 300),
                ("interpro_target_domains", 300), ("alphafold_pae_domains", 8),
                ("foldseek_structural_homologs", 500), ("string_ppi_edges", 1500),
                ("host_reactome_pathways", 500), ("host_directed_targets", 30),
                ("curated_literature", 80),
                ("schrodinger_mmgbsa_selectivity", 90), ("qsar_model_benchmarks", 30),
                ("qsar_tukey_tiers", 30), ("qsar_predictions", 150),
                ("mmpa_matched_pairs", 10), ("sali_activity_cliffs", 10),
                ("gene_biochemistry_xrefs", 6425), ("openfda_drug_labels", 20),
                ("_tables", 88)]:
    try:
        check(f"{tbl} populated (>={lo})", n(tbl) >= lo, f"got {n(tbl)}")
    except Exception as e:
        check(f"{tbl} exists", False, str(e))

check("studies has exactly 18 rows (no NULL study)", n("studies") == 18 and
      con.execute("SELECT COUNT(*) FROM studies WHERE study_accession IS NULL").fetchone()[0] == 0)
sctn = pd.read_sql("SELECT * FROM v_gene_summary WHERE Gene='BPS_RS26365'", con)
check("v_gene_summary works & has Target_Priority for sctN",
      len(sctn) == 1 and pd.notna(sctn.Target_Priority.iloc[0]) and sctn.Target_Priority.iloc[0] > 65)
check("FTS5 search works", len(pd.read_sql(
      "SELECT Gene FROM gene_search WHERE gene_search MATCH '\"gyrase\"*'", con)) > 0)
check("expression TPM ~1e6 per sample", abs(pd.read_sql(
      "SELECT SUM(tpm) s FROM expression WHERE Sample_ID=(SELECT Sample_ID FROM samples LIMIT 1)",
      con).s[0] - 1e6) < 5000)
check("all 18 curated resistance mutations mapped to locus_tag",
      con.execute("SELECT COUNT(*) FROM resistance_mutations WHERE locus_tag='' OR locus_tag IS NULL").fetchone()[0] == 0)
check("PenA Ambler T147A (p.T153A) clinical variant detected",
      con.execute("SELECT COUNT(*) FROM variant_annotations WHERE matches_known_mutation='T147A'").fetchone()[0] >= 1)
check("AlphaFold URLs use UniProt (no broken WP_ URLs)",
      con.execute("SELECT COUNT(*) FROM alphafold_inventory WHERE AlphaFold_URL LIKE '%WP_%'").fetchone()[0] == 0)
check("Experimental essential_genes (PMC3950516) >= 480",
      con.execute("SELECT COUNT(*) FROM essential_genes WHERE essential=1").fetchone()[0] >= 480)
check("qsar_predictions has 0 NULL Compound_IDs",
      con.execute("SELECT COUNT(*) FROM qsar_predictions WHERE Compound_ID IS NULL OR TRIM(Compound_ID)=''").fetchone()[0] == 0)
check("drug_target_crossref covers all 6,425 genes incl. gyrA/rpoB/fabI/murA",
      n("drug_target_crossref") == 6425 and
      con.execute("SELECT COUNT(*) FROM drug_target_crossref WHERE Gene_Name_Final IN ('gyrA','gyrB','rpoB','fabI','murA') AND Druggable_Family IS NOT NULL").fetchone()[0] >= 5)
check("module_activity_by_class covers all 38 co-expression modules",
      len(con.execute("PRAGMA table_info('module_activity_by_class')").fetchall()) >= 39)
con.close()

print("== FastAPI REST endpoints ==")
sys.path.insert(0, ROOT)
try:
    from webapp import api
    check("API / root stats", api.root()["stats"]["samples"] == 212)
    check("API /genes/search hyphen safety ('beta-lactamase')", api.search(q="beta-lactamase", limit=10)["n"] > 0)
    check("API /genes/BPS_RS26365 Target_Priority", api.gene("BPS_RS26365")["Target_Priority"] > 65)
    check("API /scorecard Top tier", api.scorecard(tier="Top")["n"] >= 5)
    check("API /resistance-mutations observed match", len(api.resistance_mutations()["observed_matches"]) >= 1)
    check("API /de/mouse_vs_pure contrast", api.de("mouse_vs_pure")["n"] >= 100)
    check("API /schrodinger/sitemap sctN Dscore > 1.0", api.schrodinger_sitemap("BPS_RS26365")["results"][0]["Dscore"] > 1.0)
    check("API /schrodinger/docking sctN poses", len(api.schrodinger_docking("sctN")["results"]) >= 10)
    check("API /schrodinger/admet compounds", len(api.schrodinger_admet()["results"]) >= 20)
    check("API /clinical-trials >= 10", api.clinical_trials()["n"] >= 10)
    check("API /drugs/pharmacology populated", len(api.drugs_pharmacology()["fda_pharmacology"]) >= 25)
    check("API /chembl/bioactivities >= 200", api.chembl_bioactivities(limit=300)["n"] >= 200)
    check("API /structures/pdb >= 300", api.structures_pdb(limit=350)["n"] >= 300)
    check("API /structures/domains/BPS_RS27105 InterPro-N + Foldseek", len(api.structures_domains("BPS_RS27105")["foldseek_homologs"]) >= 10)
    check("API /networks/string >= 100", api.networks_string(min_score=0.7, limit=200)["n"] >= 100)
    check("API /host-response/hdt >= 30 targets", api.host_response_hdt()["n_hdt_targets"] >= 30)
    check("API /literature >= 80 papers", api.literature(limit=100)["n"] >= 80)
    check("API /schrodinger/selectivity >= 90 rows", api.schrodinger_selectivity()["n"] >= 90)
    check("API /chembl/qsar >= 30 benchmarks", len(api.chembl_qsar()["benchmarks"]) >= 30)
    check("API /drugs/openfda-labels >= 20 SPL labels", api.drugs_openfda_labels()["n"] >= 20)
    check("API /genes/BPS_RS26365/biochemistry URLs & PMIDs", bool(api.gene_biochemistry("BPS_RS26365").get("PubMed_Search_URL")))
except Exception as e:
    check("FastAPI module import/call", False, str(e))

print("== Web app renders all 19 pages (AppTest) ==")
try:
    from streamlit.testing.v1 import AppTest
    PAGES = ["Home", "Gene Explorer", "Compare Genes", "Bulk Lookup", "Sample Atlas", "Gene Atlas",
             "Differential Expression", "Host & Infection", "Host Response", "Target Scorecard",
             "Drug Targets", "Drugs", "Clinical Trials & Literature", "Resistance (AMR)",
             "Network Explorer", "Pathway Enrichment", "Downloads", "About", "SQL Console"]
    at = AppTest.from_file(os.path.join(ROOT, "webapp", "app.py"), default_timeout=90)
    at.run()
    check("Home renders", not at.exception, str(at.exception[0].value)[:120] if at.exception else "")
    for p in PAGES[1:]:
        at.session_state["nav"] = p; at.run()
        check(f"{p} renders", not at.exception, str(at.exception[0].value)[:120] if at.exception else "")
except Exception as e:
    check("AppTest available", False, str(e))

print(f"\n{'ALL TESTS PASSED' if not fails else str(len(fails))+' FAILURE(S): '+', '.join(fails)}")
sys.exit(1 if fails else 0)
