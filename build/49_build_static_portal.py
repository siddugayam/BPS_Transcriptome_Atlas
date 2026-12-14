#!/usr/bin/env python3
"""49_build_static_portal.py — Build the zero-server static web portal & static
REST API under site/ (GitHub Pages & offline file:// ready), styled with a
clean, responsive light-mode scientific workbench layout.

Outputs:
  site/index.html
  site/manifest.webmanifest
  site/examples/bps_atlas_client.py
  site/examples/sample_gene_signature.txt
  site/api/v1/index.json
  site/api/v1/genes_compact.json
  site/api/v1/scorecard_details.json
  site/api/v1/selectivity_mmgbsa.json
  site/api/v1/qsar_sali.json
  site/api/v1/clinical_drugs.json
  site/api/v1/host_hdt_lit.json
  site/api/v1/BPS_Transcriptome_Atlas_gene_sets.gmt
  site/api/v1/bundle.js
"""
import json
import math
import os
import sqlite3
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DB = os.path.join(ROOT, "database", "bps_transcriptome.db")
SITE = os.path.join(ROOT, "site")
API = os.path.join(SITE, "api", "v1")
EX = os.path.join(SITE, "examples")


def clean_val(v):
    if v is None:
        return None
    if isinstance(v, float):
        if math.isnan(v) or math.isinf(v):
            return None
        return round(v, 4)
    if isinstance(v, (int, bool)):
        return v
    s = str(v).strip()
    if s.lower() in ("", "nan", "none", "null"):
        return None
    return s


def df_to_records(df: pd.DataFrame) -> list:
    cols = list(df.columns)
    out = []
    for row in df.itertuples(index=False, name=None):
        out.append({c: clean_val(v) for c, v in zip(cols, row)})
    return out


def df_to_columnar(df: pd.DataFrame) -> dict:
    cols = list(df.columns)
    rows = [[clean_val(v) for v in row] for row in df.itertuples(index=False, name=None)]
    return {"cols": cols, "rows": rows}


def write_json(path: str, obj) -> None:
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, separators=(",", ":"), ensure_ascii=False)


def main() -> None:
    os.makedirs(API, exist_ok=True)
    os.makedirs(EX, exist_ok=True)
    con = sqlite3.connect(DB)

    # 1. Index metadata
    meta = {
        "name": "BPS Transcriptome Atlas",
        "version": "1.4.0",
        "organism": "Burkholderia pseudomallei K96243",
        "samples": int(con.execute("SELECT COUNT(*) FROM samples").fetchone()[0]),
        "studies": int(con.execute("SELECT COUNT(*) FROM studies").fetchone()[0]),
        "genes": int(con.execute("SELECT COUNT(*) FROM genes").fetchone()[0]),
        "tables": int(con.execute("SELECT COUNT(*) FROM _tables").fetchone()[0]),
        "experimental_essential_genes": int(con.execute("SELECT COUNT(*) FROM essential_genes WHERE essential=1").fetchone()[0]),
        "pdb_structures": int(con.execute("SELECT COUNT(*) FROM experimental_pdb_structures").fetchone()[0]),
        "clinical_trials": int(con.execute("SELECT COUNT(*) FROM clinical_trials").fetchone()[0]),
        "hdt_targets": int(con.execute("SELECT COUNT(*) FROM host_directed_targets").fetchone()[0]),
        "curated_papers": int(con.execute("SELECT COUNT(*) FROM curated_literature").fetchone()[0]),
        "mmgbsa_evaluations": int(con.execute("SELECT COUNT(*) FROM schrodinger_mmgbsa_selectivity").fetchone()[0]),
        "qsar_compounds": int(pd.read_csv(os.path.join(ROOT, "data", "drug_targets", "chembl_qsar_matrix.csv")).shape[0]),
        "endpoints": [
            "api/v1/index.json",
            "api/v1/genes_compact.json",
            "api/v1/scorecard_details.json",
            "api/v1/selectivity_mmgbsa.json",
            "api/v1/qsar_sali.json",
            "api/v1/clinical_drugs.json",
            "api/v1/host_hdt_lit.json",
            "api/v1/BPS_Transcriptome_Atlas_gene_sets.gmt",
        ],
    }
    tables_df = pd.read_sql("SELECT table_name, n_rows, n_cols, description FROM _tables ORDER BY table_name", con)
    index_obj = {"meta": meta, "tables": df_to_records(tables_df)}
    write_json(os.path.join(API, "index.json"), index_obj)

    # 2. Compact 6,425-gene table
    genes_df = pd.read_sql("""
        SELECT g.Gene,
               COALESCE(NULLIF(g.Gene_Name_Final,''), v.Gene_Name) AS Symbol,
               COALESCE(NULLIF(g.Product_Final,''), v.Product) AS Product,
               g.UniProt, g.PDB, g.Chr, g.Start, g.End,
               ROUND(ts.Target_Priority, 1) AS Target_Priority,
               ts.Tier AS Target_Tier,
               ROUND(v.host_log2FC, 2) AS host_log2FC,
               v.host_padj,
               COALESCE(e.essential, 0) AS essential,
               COALESCE(g.Is_AMR, 0) AS Is_AMR,
               COALESCE(g.Is_Virulence, 0) AS Is_Virulence,
               COALESCE(g.Broad_Spectrum, 0) AS Broad_Spectrum,
               ts.Druggable_Family,
               ts.Known_Drug_Class,
               v.Module,
               ag.Gene_Cluster
        FROM genes g
        LEFT JOIN v_gene_summary v ON g.Gene = v.Gene
        LEFT JOIN target_scorecard ts ON g.Gene = ts.Gene
        LEFT JOIN essential_genes e ON g.Gene = e.Gene
        LEFT JOIN (SELECT Gene, MAX(Gene_Cluster) AS Gene_Cluster FROM atlas_genes GROUP BY Gene) ag ON g.Gene = ag.Gene
        ORDER BY (ts.Target_Priority IS NULL), ts.Target_Priority DESC, g.Gene ASC
    """, con)
    genes_compact = df_to_columnar(genes_df)
    write_json(os.path.join(API, "genes_compact.json"), genes_compact)

    # 3. Enriched detail records for priority, AMR, PDB, and flagship genes
    top_genes = set(genes_df.head(300)["Gene"].tolist())
    amr_genes = set(genes_df[genes_df["Is_AMR"] == 1]["Gene"].tolist())
    pdb_genes = set(genes_df[genes_df["PDB"].notna()]["Gene"].tolist())
    flagship = {"BPS_RS26365", "BPS_RS26400", "BPS_RS19125", "BPS_RS19195", "BPS_RS27110", "BPS_RS27105", "BPS_RS19155", "BPS_RS23870"}
    detail_genes = sorted(top_genes | amr_genes | pdb_genes | flagship)
    placeholders = ",".join("?" for _ in detail_genes)

    tpm_df = pd.read_sql(f"""
        SELECT e.Gene, s.Study_Class, ROUND(AVG(e.tpm), 2) AS mean_tpm
        FROM expression e
        JOIN samples s ON s.Sample_ID = e.Sample_ID
        WHERE e.Gene IN ({placeholders})
        GROUP BY e.Gene, s.Study_Class
    """, con, params=detail_genes)

    sm_df = pd.read_sql(f"""
        SELECT Gene, Site_Rank, Site_Title, ROUND(SiteScore, 3) AS SiteScore,
               ROUND(Dscore, 3) AS Dscore, Druggability_Class, ROUND(Volume_A3, 1) AS Volume_A3,
               Pocket_Residues
        FROM schrodinger_sitemap WHERE Gene IN ({placeholders}) ORDER BY Site_Rank
    """, con, params=detail_genes)

    ipr_df = pd.read_sql(f"""
        SELECT Gene, accession, source_db, entry_name, entry_type, start_pos, end_pos, is_interpro_n
        FROM interpro_target_domains WHERE Gene IN ({placeholders}) ORDER BY start_pos
    """, con, params=detail_genes)

    pae_df = pd.read_sql(f"""
        SELECT Gene, uniprot_acc, seq_length, mean_plddt, pct_very_high_plddt,
               confidence_assessment, n_rigid_domains, rigid_domain_boundaries
        FROM alphafold_pae_domains WHERE Gene IN ({placeholders})
    """, con, params=detail_genes)

    fs_df = pd.read_sql(f"""
        SELECT Gene, database, rank, target_id, description, prob, seq_identity, evalue
        FROM foldseek_structural_homologs WHERE Gene IN ({placeholders}) AND rank <= 6
        ORDER BY prob DESC, rank ASC
    """, con, params=detail_genes)

    ppi_df = pd.read_sql(f"""
        SELECT Gene_A, Gene_B, Symbol_A, Symbol_B, combined_score, in_atlas_coexpression, same_operon
        FROM string_ppi_edges
        WHERE (Gene_A IN ({placeholders}) OR Gene_B IN ({placeholders})) AND combined_score >= 0.7
        ORDER BY combined_score DESC
    """, con, params=detail_genes + detail_genes)

    rm_df = pd.read_sql("SELECT gene, locus_tag, drug, drug_class, mechanism_type, change, effect, pmid FROM resistance_mutations", con)
    epdb_df = pd.read_sql(f"""
        SELECT Gene, pdb_id, resolution_A, method, bound_ligands, rcsb_url
        FROM experimental_pdb_structures WHERE Gene IN ({placeholders})
        ORDER BY (bound_ligands IS NULL), resolution_A ASC
    """, con, params=detail_genes)
    xref_df = pd.read_sql(f"""
        SELECT Gene, Example_Drugs, ChEMBL, DrugBank, Ortholog_organisms
        FROM drug_target_crossref WHERE Gene IN ({placeholders})
    """, con, params=detail_genes)

    details = {}
    for g in detail_genes:
        details[g] = {}

    for g, grp in tpm_df.groupby("Gene"):
        details[g]["tpm_by_condition"] = {r["Study_Class"]: clean_val(r["mean_tpm"]) for _, r in grp.iterrows()}
    for g, grp in sm_df.groupby("Gene"):
        details[g]["sitemap"] = df_to_records(grp.drop(columns=["Gene"]))
    for g, grp in ipr_df.groupby("Gene"):
        details[g]["interpro"] = df_to_records(grp.drop(columns=["Gene"]).head(12))
    for g, grp in pae_df.groupby("Gene"):
        details[g]["alphafold_pae"] = df_to_records(grp.drop(columns=["Gene"]))[0]
    for g, grp in fs_df.groupby("Gene"):
        details[g]["foldseek"] = df_to_records(grp.drop(columns=["Gene"]).head(8))
    for g, grp in epdb_df.groupby("Gene"):
        details[g]["pdb_structures"] = df_to_records(grp.drop(columns=["Gene"]).head(8))
    for g, grp in xref_df.groupby("Gene"):
        details[g]["crossref"] = df_to_records(grp.drop(columns=["Gene"]))[0]
    for _, r in rm_df.iterrows():
        lt = clean_val(r["locus_tag"])
        if lt in details:
            details[lt].setdefault("resistance_mutations", []).append({
                "drug": clean_val(r["drug"]),
                "change": clean_val(r["change"]),
                "effect": clean_val(r["effect"]),
                "pmid": clean_val(r["pmid"]),
            })
    dset = set(detail_genes)
    for _, r in ppi_df.iterrows():
        ga, gb = r["Gene_A"], r["Gene_B"]
        if ga in dset and len(details[ga].get("ppi", [])) < 8:
            details[ga].setdefault("ppi", []).append({
                "partner_gene": gb,
                "partner_symbol": clean_val(r["Symbol_B"]) or gb,
                "score": clean_val(r["combined_score"]),
                "coexpr": clean_val(r["in_atlas_coexpression"]),
                "same_operon": clean_val(r["same_operon"]),
            })
        if gb in dset and len(details[gb].get("ppi", [])) < 8:
            details[gb].setdefault("ppi", []).append({
                "partner_gene": ga,
                "partner_symbol": clean_val(r["Symbol_A"]) or ga,
                "score": clean_val(r["combined_score"]),
                "coexpr": clean_val(r["in_atlas_coexpression"]),
                "same_operon": clean_val(r["same_operon"]),
            })

    write_json(os.path.join(API, "scorecard_details.json"), details)

    # 4. Selectivity & SiteMap
    mmgbsa_df = pd.read_sql("SELECT * FROM schrodinger_mmgbsa_selectivity ORDER BY (ddG_Selectivity_vs_ATP5F1B IS NULL), ddG_Selectivity_vs_ATP5F1B DESC", con)
    sitemap_r1 = pd.read_sql("SELECT Gene, Symbol, Structure_Source, Mean_pLDDT, SiteScore, Dscore, Druggability_Class, Volume_A3, Center_X, Center_Y, Center_Z, Pocket_Residues FROM schrodinger_sitemap WHERE Site_Rank=1 ORDER BY Dscore DESC", con)
    sel_obj = {"mmgbsa": df_to_records(mmgbsa_df), "sitemap_rank1": df_to_records(sitemap_r1)}
    write_json(os.path.join(API, "selectivity_mmgbsa.json"), sel_obj)

    # 5. QSAR & SALI / MMPA
    qb = pd.read_sql("SELECT * FROM qsar_model_benchmarks ORDER BY Target, Train_CV_R2 DESC", con)
    qt = pd.read_sql("SELECT * FROM qsar_tukey_tiers ORDER BY Target", con)
    sc = pd.read_sql("SELECT Endpoint, Compound_1, Compound_2, Activity_1, Activity_2, Delta_Activity, Similarity, SALI FROM sali_activity_cliffs ORDER BY SALI DESC LIMIT 120", con)
    mp = pd.read_sql("SELECT Endpoint, Compound_1, Compound_2, Transformation, Activity_1, Activity_2, Delta_Activity, Fold_Change, Delta_cLogP, Delta_TPSA FROM mmpa_matched_pairs ORDER BY Abs_Delta_Activity DESC LIMIT 120", con)
    qsar_obj = {"benchmarks": df_to_records(qb), "tukey_tiers": df_to_records(qt), "sali_cliffs": df_to_records(sc), "mmpa_pairs": df_to_records(mp)}
    write_json(os.path.join(API, "qsar_sali.json"), qsar_obj)

    # 6. ClinicalTrials, MedChem, FDA, ChEMBL warnings
    ct = pd.read_sql("SELECT nct_id, brief_title, overall_status, phase, enrollment, countries, interventions, matched_atlas_drugs, primary_outcome, trial_url FROM clinical_trials ORDER BY enrollment DESC", con)
    mc = pd.read_sql("SELECT * FROM medchem_descriptors ORDER BY CNS_MPO DESC", con)
    fda = pd.read_sql("SELECT compound, atlas_drug, pubchem_cid, formula, mol_weight, fda_indications, mechanism_of_action, ghs_safety_summary, trade_names, pubchem_url FROM drug_fda_pharmacology", con)
    cw = pd.read_sql("SELECT compound, chembl_id, max_phase, first_approval, oral, parenteral, black_box_warning, atc_codes, mechanism_of_action, approved_indications, regulatory_warnings, chembl_url FROM chembl_drugs_and_warnings", con)
    clin_obj = {"trials": df_to_records(ct), "medchem": df_to_records(mc), "fda": df_to_records(fda), "chembl_warnings": df_to_records(cw)}
    write_json(os.path.join(API, "clinical_drugs.json"), clin_obj)

    # 7. Host-Directed Therapy, Reactome, Literature
    hdt = pd.read_sql("SELECT * FROM host_directed_targets ORDER BY mouse_mean_tpm DESC", con)
    rx = pd.read_sql("SELECT * FROM host_reactome_pathways ORDER BY fdr ASC, entities_found DESC LIMIT 60", con)
    lit = pd.read_sql("SELECT * FROM curated_literature ORDER BY cited_by_count DESC", con)
    host_obj = {"hdt_targets": df_to_records(hdt), "reactome": df_to_records(rx), "literature": df_to_records(lit)}
    write_json(os.path.join(API, "host_hdt_lit.json"), host_obj)

    # 8. GMT gene sets
    gmt_lines = []
    def add_gmt(name, desc, gene_list):
        gs = sorted({str(x).strip() for x in gene_list if pd.notna(x) and str(x).strip()})
        if gs:
            gmt_lines.append("\t".join([name, desc] + gs))

    add_gmt("BPS_IN_HOST_UP", "Host-induced (log2FC > 1 & padj < 0.05)", genes_df[(genes_df["host_log2FC"] > 1) & (genes_df["host_padj"] < 0.05)]["Gene"])
    add_gmt("BPS_EXPERIMENTAL_ESSENTIAL", "Moule et al. 2014 PMC3950516 K96243 essential loci", genes_df[genes_df["essential"] == 1]["Gene"])
    add_gmt("BPS_SCORECARD_TOP_STRONG", "Top + Strong Target Scorecard tiers", genes_df[genes_df["Target_Tier"].isin(["Top", "Strong"])]["Gene"])
    add_gmt("BPS_CARD_AMR", "CARD antimicrobial resistance homologs", genes_df[genes_df["Is_AMR"] == 1]["Gene"])
    add_gmt("BPS_VFDB_VIRULENCE", "VFDB virulence homologs", genes_df[genes_df["Is_Virulence"] == 1]["Gene"])
    add_gmt("BPS_T3SS_T6SS", "Type III & Type VI secretion family targets", genes_df[genes_df["Druggable_Family"].fillna("").str.contains("secretion", case=False)]["Gene"])
    for mod, grp in genes_df[genes_df["Module"].notna()].groupby("Module"):
        if len(grp) >= 15:
            add_gmt(f"BPS_MODULE_{str(mod).replace(' ', '_')}", f"Co-expression module {mod}", grp["Gene"])
    with open(os.path.join(API, "BPS_Transcriptome_Atlas_gene_sets.gmt"), "w", encoding="utf-8") as f:
        f.write("\n".join(gmt_lines) + "\n")

    # 9. Bundle JS for offline file:// + instant single-script loading
    bundle = {
        "index": index_obj,
        "genes": genes_compact,
        "details": details,
        "selectivity": sel_obj,
        "qsar": qsar_obj,
        "clinical": clin_obj,
        "host": host_obj,
    }
    with open(os.path.join(API, "bundle.js"), "w", encoding="utf-8") as f:
        f.write("window.BPS_ATLAS_DATA=")
        json.dump(bundle, f, separators=(",", ":"), ensure_ascii=False)
        f.write(";\n")

    con.close()

    # 10. Manifest + Examples
    manifest = {
        "name": "BPS Transcriptome Atlas",
        "short_name": "BPS Atlas",
        "start_url": "./index.html",
        "display": "standalone",
        "background_color": "#ffffff",
        "theme_color": "#00709b",
        "description": "Zero-server Burkholderia pseudomallei transcriptome, target selectivity, QSAR, and clinical portal.",
    }
    write_json(os.path.join(SITE, "manifest.webmanifest"), manifest)

    with open(os.path.join(EX, "sample_gene_signature.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join([
            "BPS_RS26365", "sctV", "tssL", "tssH", "bsaS", "bsaT", "tssI",
            "penA", "oprM", "folA", "amrB", "pchE", "wcbB",
        ]) + "\n")

    client_py = '''#!/usr/bin/env python3
"""Minimal zero-dependency Python client for BPS Transcriptome Atlas static JSON endpoints."""
import json
import sys
import urllib.request

BASE = sys.argv[1] if len(sys.argv) > 1 else "https://siddugayam.github.io/BPS_Transcriptome_Atlas/api/v1"

def fetch(endpoint: str):
    url = f"{BASE.rstrip('/')}/{endpoint.lstrip('/')}"
    with urllib.request.urlopen(url, timeout=20) as resp:
        return json.loads(resp.read().decode("utf-8"))

if __name__ == "__main__":
    idx = fetch("index.json")
    print("Atlas version:", idx["meta"]["version"], "| Genes:", idx["meta"]["genes"])
    g = fetch("genes_compact.json")
    cols = g["cols"]
    top = [dict(zip(cols, r)) for r in g["rows"][:5]]
    for row in top:
        print(f"  {row['Gene']} ({row['Symbol']}): Priority={row['Target_Priority']} | Tier={row['Target_Tier']}")
'''
    with open(os.path.join(EX, "bps_atlas_client.py"), "w", encoding="utf-8") as f:
        f.write(client_py)

    # 11. Write site/index.html, site/manual.html, site/404.html, and site/.nojekyll
    html = build_index_html()
    with open(os.path.join(SITE, "index.html"), "w", encoding="utf-8") as f:
        f.write(html)
    with open(os.path.join(SITE, "manual.html"), "w", encoding="utf-8") as f:
        f.write(build_manual_html())
    with open(os.path.join(SITE, "404.html"), "w", encoding="utf-8") as f:
        f.write('<!DOCTYPE html><html><head><meta charset="UTF-8"><meta http-equiv="refresh" content="0;url=./index.html"><title>Redirecting…</title></head><body><script>location.replace("./index.html");</script></body></html>\n')
    with open(os.path.join(SITE, ".nojekyll"), "w", encoding="utf-8") as f:
        f.write("")

    print("Built static portal in", SITE)


def build_index_html() -> str:
    return r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>BPS Transcriptome Atlas — B. pseudomallei Drug-Target, 3D Selectivity &amp; Clinical Portal</title>
<meta name="description" content="Zero-server explorer for 212 Burkholderia pseudomallei RNA-seq runs, Target Scorecard, PMC3950516 experimental essentiality, Schrödinger Prime MM-GBSA selectivity vs. human ATP5F1B, ChEMBL QSAR/SALI, ClinicalTrials.gov, and Host-Directed Therapy.">
<meta property="og:title" content="BPS Transcriptome Atlas (v1.4.0) — B. pseudomallei Target &amp; Selectivity Portal">
<meta property="og:description" content="212 RNA-seq runs, experimental K96243 essentiality (PMC3950516), Schrödinger Prime MM-GBSA selectivity vs. human ATP5F1B, ChEMBL QSAR/SALI, ClinicalTrials.gov, and Host-Directed Therapy.">
<meta property="og:type" content="website">
<meta property="og:url" content="https://siddugayam.github.io/BPS_Transcriptome_Atlas/">
<link rel="canonical" href="https://siddugayam.github.io/BPS_Transcriptome_Atlas/">
<link rel="manifest" href="manifest.webmanifest">
<link rel="icon" type="image/svg+xml" href="data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 32 32'%3E%3Crect width='32' height='32' rx='8' fill='%23111315'/%3E%3Ccircle cx='11.5' cy='16' r='5' fill='%23009f4d'/%3E%3Ccircle cx='20.5' cy='16' r='5' fill='%2300709b'/%3E%3C/svg%3E">
<script type="application/ld+json">
{
  "@context": "https://schema.org",
  "@type": "Dataset",
  "name": "BPS Transcriptome Atlas (v1.4.0)",
  "version": "1.4.0",
  "url": "https://siddugayam.github.io/BPS_Transcriptome_Atlas/",
  "sameAs": "https://github.com/siddugayam/BPS_Transcriptome_Atlas",
  "description": "Unified Burkholderia pseudomallei K96243 transcriptome, experimental essentiality, Prime MM-GBSA selectivity, QSAR/MMPA, clinical pharmacology, and host-directed therapy atlas.",
  "license": "https://creativecommons.org/licenses/by/4.0/",
  "isAccessibleForFree": true,
  "keywords": ["Burkholderia pseudomallei", "melioidosis", "RNA-seq", "drug targets", "MM-GBSA", "QSAR", "host-directed therapy"]
}
</script>
<script src="https://3Dmol.org/build/3Dmol-min.js"></script>
<script src="api/v1/bundle.js"></script>
<style>
  :root {
    --bg: #ffffff;
    --canvas: #f8f9fa;
    --surface: #ffffff;
    --subtle: #f3f4f6;
    --ink: #202124;
    --ink-2: #5f6368;
    --ink-3: #80868b;
    --line: #dadce0;
    --line-soft: #ebeef2;
    --accent: #00709b;
    --accent-soft: rgba(0, 112, 155, 0.08);
    --crimson: #c5221f;
    --crimson-soft: rgba(197, 34, 31, 0.09);
    --amber: #b06000;
    --amber-soft: rgba(176, 96, 0, 0.10);
    --emerald: #137333;
    --emerald-soft: rgba(19, 115, 51, 0.10);
    --sans: -apple-system, BlinkMacSystemFont, "SF Pro Text", "Inter", "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
    --mono: "SF Mono", "JetBrains Mono", ui-monospace, Menlo, Consolas, monospace;
  }
  * { box-sizing: border-box; }
  html { -webkit-font-smoothing: antialiased; -moz-osx-font-smoothing: grayscale; }
  body { margin: 0; font-family: var(--sans); background: var(--bg); color: var(--ink); font-size: 14px; line-height: 1.52; }
  .wrap { max-width: 1460px; margin: 0 auto; padding: 0 24px; }
  .topbar {
    position: sticky; top: 0; z-index: 40;
    background: rgba(255,255,255,0.92);
    backdrop-filter: saturate(180%) blur(16px);
    -webkit-backdrop-filter: saturate(180%) blur(16px);
    border-bottom: 1px solid var(--line-soft);
  }
  .topbar-inner { min-height: 60px; display: flex; align-items: center; justify-content: space-between; gap: 16px; flex-wrap: wrap; padding: 6px 0; }
  .brand { display: flex; align-items: center; gap: 10px; font-weight: 700; font-size: 16px; color: var(--ink); text-decoration: none; }
  .brand-badge { background: var(--accent-soft); color: var(--accent); font-size: 11px; font-weight: 600; padding: 2px 8px; border-radius: 999px; font-family: var(--mono); }
  .nav-tabs { display: flex; gap: 4px; flex-wrap: wrap; }
  .nav-tab {
    border: 0; background: transparent; color: var(--ink-2); font-family: var(--sans);
    font-size: 13.5px; font-weight: 500; padding: 8px 13px; border-radius: 8px; cursor: pointer; transition: 0.15s;
  }
  .nav-tab:hover { background: var(--subtle); color: var(--ink); }
  .nav-tab.active { background: var(--accent-soft); color: var(--accent); font-weight: 600; }

  .hero { background: var(--canvas); border-bottom: 1px solid var(--line-soft); padding: 28px 0 24px; }
  .hero h1 { margin: 0 0 6px; font-size: 26px; font-weight: 700; letter-spacing: -0.02em; }
  .hero p { margin: 0 0 18px; color: var(--ink-2); max-width: 920px; font-size: 14.5px; }
  .kpi-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(150px, 1fr)); gap: 10px; }
  .kpi { background: var(--surface); border: 1px solid var(--line-soft); border-radius: 10px; padding: 12px 14px; }
  .kpi-val { font-size: 20px; font-weight: 700; color: var(--ink); font-family: var(--mono); }
  .kpi-lbl { font-size: 11.5px; color: var(--ink-2); margin-top: 2px; }

  main { padding: 24px 0 60px; background: var(--bg); }
  .panel { display: none; }
  .panel.active { display: block; }
  .grid-2 { display: grid; grid-template-columns: 1.15fr 1fr; gap: 18px; }
  @media (max-width: 980px) { .grid-2 { grid-template-columns: 1fr; } }

  .card { background: var(--surface); border: 1px solid var(--line); border-radius: 12px; padding: 18px 20px; margin-bottom: 18px; }
  .card-head { display: flex; align-items: center; justify-content: space-between; gap: 12px; margin-bottom: 12px; flex-wrap: wrap; }
  .card-title { margin: 0; font-size: 16px; font-weight: 650; letter-spacing: -0.01em; }
  .card-sub { font-size: 12.5px; color: var(--ink-2); margin-top: 2px; }

  .search-row { display: flex; gap: 10px; flex-wrap: wrap; align-items: center; margin-bottom: 12px; }
  input[type="text"], input[type="search"], select, textarea {
    font-family: var(--sans); font-size: 13.5px; color: var(--ink); background: var(--surface);
    border: 1px solid var(--line); border-radius: 8px; padding: 8px 11px; outline: none;
  }
  input[type="text"]:focus, input[type="search"]:focus, select:focus, textarea:focus { border-color: var(--accent); box-shadow: 0 0 0 3px var(--accent-soft); }
  .btn {
    border: 1px solid var(--line); background: var(--surface); color: var(--ink); font-family: var(--sans);
    font-size: 13px; font-weight: 500; padding: 7px 12px; border-radius: 8px; cursor: pointer;
  }
  .btn:hover { background: var(--subtle); }
  .btn-primary { background: var(--accent); border-color: var(--accent); color: #fff; }
  .btn-primary:hover { filter: brightness(0.94); }

  .chips { display: flex; gap: 6px; flex-wrap: wrap; margin-bottom: 12px; }
  .chip {
    font-family: var(--mono); font-size: 12px; padding: 4px 10px; border-radius: 999px;
    border: 1px solid var(--line); background: var(--canvas); color: var(--ink-2); cursor: pointer;
  }
  .chip:hover, .chip.active { border-color: var(--accent); background: var(--accent-soft); color: var(--accent); font-weight: 600; }

  .pill { display: inline-block; font-size: 11.5px; font-weight: 600; padding: 2px 8px; border-radius: 999px; margin-right: 4px; }
  .pill-ok { background: var(--emerald-soft); color: var(--emerald); }
  .pill-warn { background: var(--amber-soft); color: var(--amber); }
  .pill-bad { background: var(--crimson-soft); color: var(--crimson); }
  .pill-info { background: var(--accent-soft); color: var(--accent); }
  .mono { font-family: var(--mono); font-size: 12.5px; }

  .table-wrap { overflow-x: auto; max-height: 430px; border: 1px solid var(--line-soft); border-radius: 8px; }
  table { width: 100%; border-collapse: collapse; font-size: 12.8px; }
  th { position: sticky; top: 0; background: var(--canvas); text-align: left; font-weight: 600; color: var(--ink-2); padding: 8px 10px; border-bottom: 1px solid var(--line); white-space: nowrap; }
  td { padding: 7px 10px; border-bottom: 1px solid var(--line-soft); vertical-align: top; }
  tr:hover td { background: var(--canvas); }
  tr.clickable { cursor: pointer; }
  a { color: var(--accent); text-decoration: none; }
  a:hover { text-decoration: underline; }

  .mol-box { width: 100%; height: 360px; position: relative; border: 1px solid var(--line-soft); border-radius: 10px; background: #fcfcfd; overflow: hidden; }
  .stat-row { display: grid; grid-template-columns: repeat(auto-fit, minmax(125px, 1fr)); gap: 8px; margin: 10px 0 14px; }
  .stat-mini { background: var(--canvas); border-radius: 8px; padding: 8px 10px; border: 1px solid var(--line-soft); }
  .stat-mini .v { font-family: var(--mono); font-size: 15px; font-weight: 700; }
  .stat-mini .k { font-size: 11px; color: var(--ink-2); }
  .code-box { background: #1e293b; color: #e2e8f0; border-radius: 8px; padding: 12px 14px; font-family: var(--mono); font-size: 12px; overflow-x: auto; white-space: pre; }
  footer { border-top: 1px solid var(--line-soft); padding: 20px 0; color: var(--ink-2); font-size: 12.5px; background: var(--canvas); }
</style>
</head>
<body>
<header class="topbar">
  <div class="wrap topbar-inner">
    <a class="brand" href="#tab=explorer" onclick="switchTab('tab-explorer')">
      <span>BPS Transcriptome Atlas</span>
      <span class="brand-badge">v1.4.0</span>
    </a>
    <nav class="nav-tabs" aria-label="Sections">
      <button class="nav-tab active" id="btn-tab-explorer" onclick="switchTab('tab-explorer', this)">Explorer</button>
      <button class="nav-tab" id="btn-tab-selectivity" onclick="switchTab('tab-selectivity', this)">Targets &amp; Selectivity</button>
      <button class="nav-tab" id="btn-tab-clinical" onclick="switchTab('tab-clinical', this)">Clinical &amp; MedChem</button>
      <button class="nav-tab" id="btn-tab-host" onclick="switchTab('tab-host', this)">Host &amp; Batch Triage</button>
      <button class="nav-tab" id="btn-tab-api" onclick="switchTab('tab-api', this)">API &amp; Cite</button>
      <a class="nav-tab" href="manual.html" style="text-decoration:none;">Manual</a>
      <a class="nav-tab" href="https://github.com/siddugayam/BPS_Transcriptome_Atlas" target="_blank" style="text-decoration:none;">GitHub ↗</a>
    </nav>
  </div>
</header>

<section class="hero">
  <div class="wrap">
    <h1>Burkholderia pseudomallei Transcriptome, 3D Selectivity &amp; Clinical Atlas</h1>
    <p>Zero-server interactive portal integrating <strong>212 RNA-seq runs</strong> (18 BioProjects), <strong>experimental K96243 essentiality</strong> (PMC3950516), <strong>Schrödinger Prime MM-GBSA</strong> human mitochondrial ATP5F1B counter-screening, <strong>ChEMBL QSAR / SALI cliffs</strong>, <strong>333 RCSB PDBs</strong>, <strong>ClinicalTrials.gov</strong>, and <strong>Host-Directed Therapy</strong> targets.</p>
    <div class="kpi-grid" id="hero-kpis"></div>
  </div>
</section>

<main class="wrap">
  <!-- TAB 1: EXPLORER -->
  <section id="tab-explorer" class="panel active">
    <div class="card">
      <div class="card-head">
        <div>
          <h2 class="card-title">Gene &amp; Target Explorer (6,425 K96243 Genes)</h2>
          <div class="card-sub">Search by locus tag (<span class="mono">BPS_RS26365</span>), gene symbol (<span class="mono">sctN</span>), UniProt, PDB, or product keyword. Deep links supported (<span class="mono">#gene=BPS_RS26365</span>).</div>
        </div>
        <button class="btn" onclick="copyCurrentGeneLink()">Copy Shareable Link</button>
      </div>
      <div class="search-row">
        <input id="gene-search" type="search" placeholder="Search 6,425 genes (e.g. sctN, penA, tssH, gyrase, efflux)..." style="flex:1; min-width:260px;" oninput="renderGeneMatches()">
        <select id="gene-filter-tier" onchange="renderGeneMatches()">
          <option value="ALL">All tiers</option>
          <option value="Top">Top tier</option>
          <option value="Strong">Strong tier</option>
          <option value="ESSENTIAL">Experimental essential (501)</option>
          <option value="AMR">CARD AMR (104)</option>
          <option value="PDB">Has Experimental PDB (122)</option>
        </select>
      </div>
      <div class="chips" id="preset-chips"></div>
      <div class="table-wrap" style="max-height:210px;">
        <table>
          <thead><tr><th>Gene</th><th>Symbol</th><th>Product</th><th>Priority</th><th>Tier</th><th>Host log₂FC</th><th>Essential</th><th>PDB</th><th>Flags</th></tr></thead>
          <tbody id="gene-match-body"></tbody>
        </table>
      </div>
    </div>

    <div class="grid-2">
      <div class="card" id="gene-detail-card">
        <div class="card-head">
          <div>
            <h2 class="card-title" id="gd-title">Select a gene</h2>
            <div class="card-sub" id="gd-sub"></div>
          </div>
          <div id="gd-badges"></div>
        </div>
        <div class="stat-row" id="gd-metrics"></div>
        <h3 style="font-size:13.5px;margin:10px 0 6px;">Condition Expression (Mean TPM)</h3>
        <div id="gd-expr-svg"></div>
        <h3 style="font-size:13.5px;margin:14px 0 6px;">Structure, Domains, Homology &amp; Network Evidence</h3>
        <div id="gd-evidence" style="font-size:12.8px;color:var(--ink-2);"></div>
      </div>

      <div class="card">
        <div class="card-head">
          <div>
            <h2 class="card-title">Interactive 3D Protein Structure Viewer</h2>
            <div class="card-sub" id="viewer-sub">Loads RCSB PDB or AlphaFold DB structure directly in browser (3Dmol.js)</div>
          </div>
          <div style="display:flex;gap:6px;flex-wrap:wrap;">
            <button class="btn" onclick="setViewerStyle('cartoon')">Cartoon</button>
            <button class="btn" onclick="setViewerStyle('surface')">Surface</button>
            <button class="btn" onclick="highlightPocket()">Highlight SiteMap Pocket</button>
          </div>
        </div>
        <div id="mol3d" class="mol-box"></div>
        <div id="viewer-pocket-info" class="card-sub" style="margin-top:10px;"></div>
      </div>
    </div>
  </section>

  <!-- TAB 2: TARGETS & SELECTIVITY -->
  <section id="tab-selectivity" class="panel">
    <div class="grid-2">
      <div class="card">
        <div class="card-head">
          <div>
            <h2 class="card-title">Prime MM-GBSA Selectivity vs. Human Mitochondrial ATP5F1B</h2>
            <div class="card-sub">115 receptor-ligand complexes scored across sctN, bsaS, tssH, penA &amp; human ATP5F1B (P06576). ΔΔG &ge; +3 kcal/mol = bacterial selective.</div>
          </div>
          <select id="sel-target-filter" onchange="renderSelectivity()">
            <option value="ALL">All bacterial targets</option>
            <option value="sctN">sctN (T3SS-1 ATPase)</option>
            <option value="bsaS">bsaS (Bsa T3SS-3 ATPase)</option>
            <option value="tssH">tssH (T6SS ClpV ATPase)</option>
            <option value="penA">penA (Class-A β-lactamase)</option>
            <option value="ATP5F1B_human">Human ATP5F1B reference</option>
          </select>
        </div>
        <div id="sel-svg" style="margin-bottom:10px;"></div>
        <div class="table-wrap">
          <table>
            <thead><tr><th>Target</th><th>Compound</th><th>Docking</th><th>MM-GBSA ΔG</th><th>Human ATP5F1B ΔG</th><th>ΔΔG Selectivity</th><th>Window</th></tr></thead>
            <tbody id="sel-body"></tbody>
          </table>
        </div>
      </div>

      <div class="card">
        <div class="card-head">
          <div>
            <h2 class="card-title">Scaffold-Split ChEMBL QSAR &amp; SALI Activity Cliffs</h2>
            <div class="card-sub">183 curated ChEMBL compounds modeled across 4 endpoints (zero downsampling) + Hussain-Rea MMPA / SALI cliffs.</div>
          </div>
          <select id="qsar-ep-filter" onchange="renderQsarSali()">
            <option value="ALL">All endpoints</option>
            <option value="pKi_CanG">pKi_CanG (Gamma-CA)</option>
            <option value="pKi_CanB">pKi_CanB (Beta-CA)</option>
            <option value="pActivity_Mip">pActivity_Mip (Mip PPIase)</option>
            <option value="pMIC_WholeCell">pMIC_WholeCell (Organism MIC)</option>
          </select>
        </div>
        <h3 style="font-size:13.5px;margin:4px 0 6px;">QSAR Benchmarks</h3>
        <div class="table-wrap" style="max-height:190px;margin-bottom:14px;">
          <table>
            <thead><tr><th>Target</th><th>Feature Set</th><th>Model</th><th>CV R²</th><th>Test R²</th><th>Test RMSE</th></tr></thead>
            <tbody id="qsar-bench-body"></tbody>
          </table>
        </div>
        <h3 style="font-size:13.5px;margin:4px 0 6px;">Top SALI Activity Cliffs</h3>
        <div class="table-wrap" style="max-height:220px;">
          <table>
            <thead><tr><th>Endpoint</th><th>Compound 1</th><th>Compound 2</th><th>ΔActivity</th><th>Similarity</th><th>SALI</th></tr></thead>
            <tbody id="sali-body"></tbody>
          </table>
        </div>
      </div>
    </div>
  </section>

  <!-- TAB 3: CLINICAL & MEDCHEM -->
  <section id="tab-clinical" class="panel">
    <div class="grid-2">
      <div class="card">
        <div class="card-head">
          <div>
            <h2 class="card-title">RDKit CNS MPO &amp; Gram-Negative eNTRY Profiles (29 Compounds)</h2>
            <div class="card-sub">Neuro-melioidosis BBB permeability (CNS MPO &ge; 4.0) &amp; Gram-negative porin accumulation rules.</div>
          </div>
        </div>
        <div id="mpo-svg" style="margin-bottom:10px;"></div>
        <div class="table-wrap">
          <table>
            <thead><tr><th>Compound</th><th>Category</th><th>MW</th><th>cLogP</th><th>TPSA</th><th>CNS MPO</th><th>QED</th><th>eNTRY</th><th>PAINS</th></tr></thead>
            <tbody id="medchem-body"></tbody>
          </table>
        </div>
      </div>

      <div class="card">
        <div class="card-head">
          <div>
            <h2 class="card-title">ClinicalTrials.gov &amp; FDA/ChEMBL Safety Profiles</h2>
            <div class="card-sub">13 registered melioidosis clinical trials (29,899 participants) &amp; regulatory boxed-warning flags.</div>
          </div>
        </div>
        <div class="table-wrap" style="max-height:240px;margin-bottom:14px;">
          <table>
            <thead><tr><th>NCT ID</th><th>Phase</th><th>Status</th><th>N</th><th>Matched Drugs</th><th>Title</th></tr></thead>
            <tbody id="trials-body"></tbody>
          </table>
        </div>
        <div class="table-wrap" style="max-height:220px;">
          <table>
            <thead><tr><th>Drug</th><th>Max Phase</th><th>Route</th><th>Boxed Warning</th><th>ChEMBL Mechanism / Warning</th></tr></thead>
            <tbody id="warnings-body"></tbody>
          </table>
        </div>
      </div>
    </div>
  </section>

  <!-- TAB 4: HOST & BATCH TRIAGE -->
  <section id="tab-host" class="panel">
    <div class="card">
      <div class="card-head">
        <div>
          <h2 class="card-title">Client-Side Batch Gene Signature Triage</h2>
          <div class="card-sub">Paste locus tags or gene symbols (newline, comma, or space separated) to score experimental essentiality, host induction, AMR/virulence, and Target Scorecard rank locally in your browser.</div>
        </div>
        <div style="display:flex;gap:8px;">
          <button class="btn" onclick="loadSampleSignature()">Load Example Signature</button>
          <button class="btn btn-primary" onclick="runBatchTriage()">Analyze List</button>
          <button class="btn" onclick="downloadBatchCsv()">Export CSV</button>
        </div>
      </div>
      <div class="grid-2">
        <div>
          <textarea id="batch-input" rows="5" style="width:100%;font-family:var(--mono);font-size:12.5px;" placeholder="BPS_RS26365, sctV, tssL, tssH, bsaS, penA, oprM, folA..."></textarea>
          <div id="batch-summary" style="margin-top:8px;"></div>
        </div>
        <div class="table-wrap" style="max-height:220px;">
          <table>
            <thead><tr><th>Gene</th><th>Symbol</th><th>Priority</th><th>Tier</th><th>Host log₂FC</th><th>Essential</th><th>AMR / Vir</th></tr></thead>
            <tbody id="batch-body"></tbody>
          </table>
        </div>
      </div>
    </div>

    <div class="grid-2">
      <div class="card">
        <div class="card-head">
          <div>
            <h2 class="card-title">Host-Directed Therapy (HDT) Targets (32)</h2>
            <div class="card-sub">Open Targets + HPA immune targets expressed in infected mouse tissue, linked to clinical modulators.</div>
          </div>
        </div>
        <div class="table-wrap">
          <table>
            <thead><tr><th>Human Symbol</th><th>Mouse TPM</th><th>Phase</th><th>Role</th><th>Known HDT Drugs</th></tr></thead>
            <tbody id="hdt-body"></tbody>
          </table>
        </div>
      </div>
      <div class="card">
        <div class="card-head">
          <div>
            <h2 class="card-title">Curated Translational Literature (90 Europe PMC Papers)</h2>
            <div class="card-sub">Searchable open-access melioidosis clinical trials, transcriptomics, drug discovery &amp; host immunity papers.</div>
          </div>
          <input id="lit-search" type="search" placeholder="Filter papers..." oninput="renderHostAndLit()" style="width:180px;">
        </div>
        <div class="table-wrap">
          <table>
            <thead><tr><th>Year</th><th>Cites</th><th>Category</th><th>First Author</th><th>Title</th></tr></thead>
            <tbody id="lit-body"></tbody>
          </table>
        </div>
      </div>
    </div>
  </section>

  <!-- TAB 5: API & CITE -->
  <section id="tab-api" class="panel">
    <div class="grid-2">
      <div class="card">
        <div class="card-head">
          <div>
            <h2 class="card-title">Static JSON Web Services (<span class="mono">api/v1/</span>)</h2>
            <div class="card-sub">Host <span class="mono">site/</span> directly on GitHub Pages for zero-server public JSON endpoints, GMT gene sets, and Python client access.</div>
          </div>
        </div>
        <div class="table-wrap" style="max-height:300px;margin-bottom:14px;">
          <table>
            <thead><tr><th>Endpoint</th><th>Purpose</th></tr></thead>
            <tbody id="api-list-body"></tbody>
          </table>
        </div>
        <div style="display:flex;gap:8px;flex-wrap:wrap;">
          <a class="btn btn-primary" href="api/v1/BPS_Transcriptome_Atlas_gene_sets.gmt" download>Download Gene Sets (.gmt)</a>
          <a class="btn" href="examples/bps_atlas_client.py" download>Download Python Client (.py)</a>
          <a class="btn" href="examples/sample_gene_signature.txt" download>Sample Signature (.txt)</a>
        </div>
      </div>
      <div class="card">
        <div class="card-head">
          <div>
            <h2 class="card-title">Python Client &amp; Citation</h2>
            <div class="card-sub">Re-analyses 18 public BioProjects; cite both BPS Transcriptome Atlas v1.4.0 and the underlying SRA/ENA studies.</div>
          </div>
        </div>
        <div class="code-box">python3 examples/bps_atlas_client.py https://siddugayam.github.io/BPS_Transcriptome_Atlas/api/v1</div>
        <h3 style="font-size:13.5px;margin:14px 0 6px;">BibTeX</h3>
        <div class="code-box">@dataset{bps_transcriptome_atlas_2026,
  title   = {BPS Transcriptome Atlas: Burkholderia pseudomallei Transcriptome,
             3D Selectivity, QSAR &amp; Clinical Database},
  version = {1.4.0},
  year    = {2026},
  note    = {Integrates 212 RNA-seq runs, PMC3950516 essentiality,
             Schrodinger Prime MM-GBSA, and ChEMBL QSAR}
}</div>
      </div>
    </div>
  </section>
</main>

<footer>
  <div class="wrap" style="display:flex;justify-content:space-between;flex-wrap:wrap;gap:10px;">
    <span>BPS Transcriptome Atlas v1.4.0 · <em>Burkholderia pseudomallei</em> K96243 · CC-BY-4.0 (data) / MIT (code)</span>
    <span>Zero-server static architecture · Offline &amp; GitHub Pages compatible</span>
  </div>
</footer>

<script>
const D = window.BPS_ATLAS_DATA || {};
const COLS = D.genes ? D.genes.cols : [];
const GENES = (D.genes ? D.genes.rows : []).map(r => {
  const o = {};
  for (let i = 0; i < COLS.length; i++) o[COLS[i]] = r[i];
  return o;
});
const GENE_MAP = new Map();
GENES.forEach(g => {
  GENE_MAP.set(g.Gene.toUpperCase(), g);
  if (g.Symbol) GENE_MAP.set(g.Symbol.toUpperCase(), g);
});

let currentGene = GENES.find(g => g.Gene === 'BPS_RS26365') || GENES[0];
let viewer = null;
let lastBatchRows = [];

function esc(v) {
  if (v === null || v === undefined) return '—';
  return String(v).replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;').replace(/"/g,'&quot;');
}
function num(v, d=2) { return (v === null || v === undefined || isNaN(v)) ? '—' : Number(v).toFixed(d); }

function switchTab(tabId, btn) {
  document.querySelectorAll('.panel').forEach(p => p.classList.remove('active'));
  document.querySelectorAll('.nav-tab').forEach(b => b.classList.remove('active'));
  const el = document.getElementById(tabId);
  if (el) el.classList.add('active');
  const b = btn || document.getElementById('btn-' + tabId);
  if (b) b.classList.add('active');
  if (!window.location.hash.startsWith('#gene=')) {
    history.replaceState(null, '', '#tab=' + tabId.replace('tab-',''));
  }
}

function renderHero() {
  const m = (D.index && D.index.meta) ? D.index.meta : {};
  const kpis = [
    [m.samples || 212, 'RNA-seq Samples'],
    [m.genes || 6425, 'Annotated Genes'],
    [m.experimental_essential_genes || 501, 'Essential (PMC3950516)'],
    [m.mmgbsa_evaluations || 115, 'MM-GBSA Poses'],
    [m.qsar_compounds || 183, 'ChEMBL QSAR Cmpds'],
    [m.pdb_structures || 333, 'RCSB PDB Structures'],
    [m.clinical_trials || 13, 'Clinical Trials'],
    [m.hdt_targets || 32, 'Host HDT Targets'],
  ];
  document.getElementById('hero-kpis').innerHTML = kpis.map(([v, l]) =>
    `<div class="kpi"><div class="kpi-val">${v}</div><div class="kpi-lbl">${l}</div></div>`
  ).join('');
}

function renderPresets() {
  const presets = [
    ['BPS_RS26365','sctN (#1 T3SS)'],['BPS_RS26400','sctV'],['BPS_RS19125','tssL'],
    ['BPS_RS19195','tssH'],['BPS_RS27110','bsaS'],['BPS_RS23870','penA (3W4P)'],
    ['BPS_RS27105','bsaT (Foldseek)'],['BPS_RS19155','tssI (PAAR)']
  ];
  document.getElementById('preset-chips').innerHTML = presets.map(([g, lbl]) =>
    `<button class="chip" onclick="selectGene('${g}')">${lbl}</button>`
  ).join('');
}

function renderGeneMatches() {
  const q = (document.getElementById('gene-search').value || '').trim().toLowerCase();
  const tf = document.getElementById('gene-filter-tier').value;
  const matched = [];
  for (const g of GENES) {
    if (tf === 'Top' && g.Target_Tier !== 'Top') continue;
    if (tf === 'Strong' && g.Target_Tier !== 'Strong') continue;
    if (tf === 'ESSENTIAL' && g.essential !== 1) continue;
    if (tf === 'AMR' && g.Is_AMR !== 1) continue;
    if (tf === 'PDB' && !g.PDB) continue;
    if (q) {
      const hay = `${g.Gene} ${g.Symbol||''} ${g.Product||''} ${g.UniProt||''} ${g.PDB||''} ${g.Druggable_Family||''}`.toLowerCase();
      if (!hay.includes(q)) continue;
    }
    matched.push(g);
    if (matched.length >= 60) break;
  }
  document.getElementById('gene-match-body').innerHTML = matched.map(g => {
    const flags = [
      g.essential === 1 ? '<span class="pill pill-ok">Ess</span>' : '',
      g.Is_Virulence === 1 ? '<span class="pill pill-info">Vir</span>' : '',
      g.Is_AMR === 1 ? '<span class="pill pill-bad">AMR</span>' : '',
    ].join('');
    return `<tr class="clickable" onclick="selectGene('${g.Gene}')">
      <td class="mono">${esc(g.Gene)}</td>
      <td><strong>${esc(g.Symbol)}</strong></td>
      <td>${esc(g.Product)}</td>
      <td class="mono">${num(g.Target_Priority,1)}</td>
      <td>${esc(g.Target_Tier)}</td>
      <td class="mono">${num(g.host_log2FC,2)}</td>
      <td>${g.essential===1 ? 'Yes' : 'No'}</td>
      <td class="mono">${g.PDB ? esc(g.PDB.split(';')[0]) : '—'}</td>
      <td>${flags || '—'}</td>
    </tr>`;
  }).join('');
}

function selectGene(geneId) {
  const g = GENE_MAP.get(String(geneId).toUpperCase());
  if (!g) return;
  currentGene = g;
  history.replaceState(null, '', '#gene=' + g.Gene);
  const det = (D.details && D.details[g.Gene]) ? D.details[g.Gene] : {};
  document.getElementById('gd-title').textContent = `${g.Symbol || g.Gene} (${g.Gene})`;
  document.getElementById('gd-sub').textContent = `${g.Product || 'Uncharacterized'} · ${g.Chr || ''} ${g.Start || ''}–${g.End || ''} · UniProt: ${g.UniProt || '—'}`;
  const badges = [
    g.Target_Tier ? `<span class="pill pill-info">${esc(g.Target_Tier)} Tier</span>` : '',
    g.essential === 1 ? '<span class="pill pill-ok">Experimental Essential</span>' : '',
    g.Is_Virulence === 1 ? '<span class="pill pill-warn">Virulence</span>' : '',
    g.Is_AMR === 1 ? '<span class="pill pill-bad">CARD AMR</span>' : '',
  ].join('');
  document.getElementById('gd-badges').innerHTML = badges;
  document.getElementById('gd-metrics').innerHTML = [
    ['Priority', num(g.Target_Priority,1)],
    ['Host log₂FC', num(g.host_log2FC,2)],
    ['Module', g.Module || '—'],
    ['Cluster', g.Gene_Cluster || '—'],
    ['Family', g.Druggable_Family || '—'],
  ].map(([k, v]) => `<div class="stat-mini"><div class="v">${esc(v)}</div><div class="k">${k}</div></div>`).join('');

  // Condition expression bar SVG
  const tpm = det.tpm_by_condition || {};
  const entries = Object.entries(tpm).sort((a,b) => b[1] - a[1]);
  if (entries.length) {
    const maxV = Math.max(...entries.map(e => e[1]), 1);
    const bars = entries.map(([k, v], i) => {
      const y = 8 + i * 24;
      const w = Math.max(4, (v / maxV) * 230);
      const col = k.includes('Mouse') ? '#00709b' : '#7ea8b8';
      return `<text x="0" y="${y+13}" font-size="11" fill="#5f6368">${esc(k.replace('_',' '))}</text>
              <rect x="135" y="${y}" width="${w.toFixed(1)}" height="16" rx="4" fill="${col}"/>
              <text x="${(142+w).toFixed(1)}" y="${y+12}" font-size="11" font-family="monospace" fill="#202124">${v.toFixed(1)} TPM</text>`;
    }).join('');
    document.getElementById('gd-expr-svg').innerHTML = `<svg width="100%" height="${entries.length*24 + 14}" viewBox="0 0 460 ${entries.length*24 + 14}">${bars}</svg>`;
  } else {
    document.getElementById('gd-expr-svg').innerHTML = '<div class="card-sub">Condition-level TPM bars bundled for top 300 targets, AMR, and PDB genes.</div>';
  }

  // Evidence summary
  const evParts = [];
  if (det.pdb_structures && det.pdb_structures.length) {
    evParts.push(`<strong>RCSB PDB (${det.pdb_structures.length}):</strong> ` + det.pdb_structures.slice(0,5).map(p =>
      `<a href="${esc(p.rcsb_url)}" target="_blank">${esc(p.pdb_id)}</a> (${p.resolution_A||'—'} Å${p.bound_ligands ? ', lig: '+esc(p.bound_ligands) : ''})`
    ).join(', '));
  }
  if (det.alphafold_pae) {
    const p = det.alphafold_pae;
    evParts.push(`<strong>AlphaFold PAE (${esc(p.uniprot_acc)}):</strong> mean pLDDT ${p.mean_plddt}, ${p.n_rigid_domains} rigid domain(s) (${esc(p.rigid_domain_boundaries)})`);
  }
  if (det.interpro && det.interpro.length) {
    evParts.push(`<strong>InterPro / InterPro-N:</strong> ` + det.interpro.slice(0,5).map(d => `${esc(d.entry_name)} [${d.start_pos}–${d.end_pos}]${d.is_interpro_n?' (InterPro-N)':''}`).join('; '));
  }
  if (det.foldseek && det.foldseek.length) {
    evParts.push(`<strong>Foldseek 3D Homologs:</strong> ` + det.foldseek.slice(0,3).map(f => `${esc(f.target_id)} (Prob=${f.prob}, ${esc(f.description)})`).join('; '));
  }
  if (det.ppi && det.ppi.length) {
    evParts.push(`<strong>STRING PPI Partners:</strong> ` + det.ppi.slice(0,5).map(p => `<a href="#gene=${esc(p.partner_gene)}" onclick="selectGene('${esc(p.partner_gene)}')">${esc(p.partner_symbol)}</a> (${p.score})`).join(', '));
  }
  if (det.crossref && det.crossref.Example_Drugs) {
    evParts.push(`<strong>Linked Drugs:</strong> ${esc(det.crossref.Example_Drugs)}`);
  }
  if (det.resistance_mutations && det.resistance_mutations.length) {
    evParts.push(`<strong>Curated Resistance Mutations:</strong> ` + det.resistance_mutations.map(m => `${esc(m.drug)}: ${esc(m.change)}`).join('; '));
  }
  document.getElementById('gd-evidence').innerHTML = evParts.length ? evParts.map(x => `<div style="margin-bottom:6px;">${x}</div>`).join('') : 'No extra domain/structural metadata bundled for this locus.';

  load3DStructure(g, det);
}

function load3DStructure(g, det) {
  const el = document.getElementById('mol3d');
  const pInfo = document.getElementById('viewer-pocket-info');
  if (det.sitemap && det.sitemap.length) {
    const s1 = det.sitemap[0];
    pInfo.innerHTML = `<strong>SiteMap Rank 1 (${esc(s1.Site_Title)}):</strong> Dscore=<strong>${s1.Dscore}</strong>, SiteScore=${s1.SiteScore}, Vol=${s1.Volume_A3} Å³ · Pocket residues: <span class="mono">${esc(s1.Pocket_Residues)}</span>`;
  } else {
    pInfo.textContent = g.PDB ? `Experimental PDBs: ${g.PDB}` : (g.UniProt ? `AlphaFold DB: ${g.UniProt}` : 'No 3D accession linked.');
  }

  if (typeof $3Dmol === 'undefined') {
    el.innerHTML = '<div style="padding:24px;color:#5f6368;">3Dmol.js requires internet access on first load (offline tabular data remains fully functional).</div>';
    return;
  }
  el.innerHTML = '';
  viewer = $3Dmol.createViewer(el, { backgroundColor: '#fcfcfd' });
  const pdbId = g.PDB ? g.PDB.split(';').map(s=>s.trim()).filter(Boolean)[0] : null;
  const up = g.UniProt ? g.UniProt.split(';').map(s=>s.trim()).filter(Boolean)[0] : null;
  if (pdbId) {
    document.getElementById('viewer-sub').textContent = `RCSB PDB ${pdbId} (${g.Symbol || g.Gene})`;
    fetch(`https://files.rcsb.org/download/${pdbId}.pdb`).then(r => r.text()).then(data => {
      viewer.addModel(data, 'pdb');
      viewer.setStyle({}, { cartoon: { color: 'spectrum' } });
      viewer.setStyle({ hetflag: true }, { stick: { radius: 0.2 } });
      viewer.zoomTo(); viewer.render();
    }).catch(() => { el.innerHTML = `<div style="padding:24px;color:#5f6368;">Could not fetch RCSB PDB ${pdbId} offline.</div>`; });
  } else if (up) {
    document.getElementById('viewer-sub').textContent = `AlphaFold DB AF-${up}-F1 (${g.Symbol || g.Gene})`;
    fetch(`https://alphafold.ebi.ac.uk/files/AF-${up}-F1-model_v4.pdb`).then(r => r.text()).then(data => {
      viewer.addModel(data, 'pdb');
      viewer.setStyle({}, { cartoon: { colorfunc: a => a.b >= 90 ? '#0053d6' : a.b >= 70 ? '#65cbf3' : a.b >= 50 ? '#ffdb13' : '#ff7d45' } });
      viewer.zoomTo(); viewer.render();
    }).catch(() => { el.innerHTML = `<div style="padding:24px;color:#5f6368;">Could not fetch AlphaFold model ${up} offline.</div>`; });
  } else {
    el.innerHTML = '<div style="padding:24px;color:#5f6368;">No PDB or UniProt accession available for 3D rendering.</div>';
  }
}

function setViewerStyle(style) {
  if (!viewer) return;
  viewer.removeAllSurfaces();
  if (style === 'surface') {
    viewer.addSurface($3Dmol.SurfaceType.VDW, { opacity: 0.72, color: '#e2eef4' });
  }
  viewer.render();
}

function highlightPocket() {
  if (!viewer || !currentGene) return;
  const det = (D.details && D.details[currentGene.Gene]) ? D.details[currentGene.Gene] : {};
  if (!det.sitemap || !det.sitemap.length || !det.sitemap[0].Pocket_Residues) return;
  const nums = (det.sitemap[0].Pocket_Residues.match(/\d+/g) || []).map(Number);
  if (!nums.length) return;
  viewer.setStyle({ resi: nums }, { cartoon: { color: '#c5221f' }, stick: { color: '#c5221f', radius: 0.16 } });
  viewer.zoomTo({ resi: nums });
  viewer.render();
}

function copyCurrentGeneLink() {
  const url = window.location.href.split('#')[0] + '#gene=' + currentGene.Gene;
  navigator.clipboard && navigator.clipboard.writeText(url);
}

function renderSelectivity() {
  const tf = document.getElementById('sel-target-filter').value;
  const rows = (D.selectivity && D.selectivity.mmgbsa) ? D.selectivity.mmgbsa : [];
  const filt = rows.filter(r => tf === 'ALL' ? r.Target_Symbol !== 'ATP5F1B_human' : r.Target_Symbol === tf);
  document.getElementById('sel-body').innerHTML = filt.map(r => {
    const cls = (r.Selectivity_Window||'').startsWith('Selective') ? 'pill-ok' :
                (r.Selectivity_Window||'').startsWith('Moderate') ? 'pill-warn' :
                (r.Selectivity_Window||'').startsWith('Off-target') ? 'pill-bad' : 'pill-info';
    return `<tr>
      <td><strong>${esc(r.Target_Symbol)}</strong></td>
      <td>${esc(r.Compound)}</td>
      <td class="mono">${num(r.Docking_Score_kcal_mol,2)}</td>
      <td class="mono">${num(r.MMGBSA_dG_Bind_kcal_mol,2)}</td>
      <td class="mono">${num(r.Human_ATP5F1B_dG_Bind_kcal_mol,2)}</td>
      <td class="mono"><strong>${num(r.ddG_Selectivity_vs_ATP5F1B,2)}</strong></td>
      <td><span class="pill ${cls}">${esc(r.Selectivity_Window)}</span></td>
    </tr>`;
  }).join('');

  const top10 = rows.filter(r => r.Target_Symbol !== 'ATP5F1B_human' && r.ddG_Selectivity_vs_ATP5F1B !== null).slice(0, 8);
  const maxD = Math.max(...top10.map(r => r.ddG_Selectivity_vs_ATP5F1B), 10);
  const bars = top10.map((r, i) => {
    const y = 8 + i * 22;
    const w = Math.max(4, (r.ddG_Selectivity_vs_ATP5F1B / maxD) * 260);
    return `<text x="0" y="${y+13}" font-size="11" fill="#202124">${esc(r.Target_Symbol)} · ${esc(r.Compound)}</text>
            <rect x="180" y="${y}" width="${w.toFixed(1)}" height="15" rx="3" fill="#00709b"/>
            <text x="${(186+w).toFixed(1)}" y="${y+12}" font-size="11" font-family="monospace" fill="#137333">+${r.ddG_Selectivity_vs_ATP5F1B.toFixed(1)}</text>`;
  }).join('');
  document.getElementById('sel-svg').innerHTML = `<svg width="100%" height="${top10.length*22+10}" viewBox="0 0 520 ${top10.length*22+10}">${bars}</svg>`;
}

function renderQsarSali() {
  const ep = document.getElementById('qsar-ep-filter').value;
  const bench = (D.qsar && D.qsar.benchmarks ? D.qsar.benchmarks : []).filter(r => ep === 'ALL' || r.Target === ep);
  const cliffs = (D.qsar && D.qsar.sali_cliffs ? D.qsar.sali_cliffs : []).filter(r => ep === 'ALL' || r.Endpoint === ep);
  document.getElementById('qsar-bench-body').innerHTML = bench.slice(0, 20).map(r => `<tr>
    <td class="mono">${esc(r.Target)}</td><td>${esc(r.Feature_Set)}</td><td>${esc(r.Model)}</td>
    <td class="mono">${num(r.Train_CV_R2,3)}</td><td class="mono">${num(r.Test_R2,3)}</td><td class="mono">${num(r.Test_RMSE,3)}</td>
  </tr>`).join('');
  document.getElementById('sali-body').innerHTML = cliffs.slice(0, 35).map(r => `<tr>
    <td class="mono">${esc(r.Endpoint)}</td><td class="mono">${esc(r.Compound_1)}</td><td class="mono">${esc(r.Compound_2)}</td>
    <td class="mono">${num(r.Delta_Activity,2)}</td><td class="mono">${num(r.Similarity,3)}</td><td class="mono"><strong>${num(r.SALI,1)}</strong></td>
  </tr>`).join('');
}

function renderClinical() {
  const mc = (D.clinical && D.clinical.medchem) ? D.clinical.medchem : [];
  document.getElementById('medchem-body').innerHTML = mc.map(r => `<tr>
    <td><strong>${esc(r.compound)}</strong></td><td>${esc(r.category)}</td>
    <td class="mono">${num(r.MW,1)}</td><td class="mono">${num(r.cLogP,2)}</td><td class="mono">${num(r.TPSA,1)}</td>
    <td class="mono">${num(r.CNS_MPO,2)}</td><td class="mono">${num(r.QED,2)}</td>
    <td>${r.gram_neg_entry_favorable ? '<span class="pill pill-ok">Yes</span>' : '—'}</td>
    <td class="mono">${r.PAINS_alerts || 0}</td>
  </tr>`).join('');

  // Inline SVG scatter: TPSA vs CNS_MPO
  const pts = mc.filter(r => r.TPSA !== null && r.CNS_MPO !== null).map(r => {
    const x = 42 + Math.min(r.TPSA, 320) / 320 * 420;
    const y = 148 - (r.CNS_MPO / 6) * 128;
    const col = r.CNS_MPO >= 4 ? '#137333' : (r.CNS_MPO >= 3 ? '#b06000' : '#00709b');
    return `<circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="4.5" fill="${col}" opacity="0.85"><title>${esc(r.compound)}: CNS MPO=${r.CNS_MPO}, TPSA=${r.TPSA}</title></circle>`;
  }).join('');
  const y4 = (148 - (4/6)*128).toFixed(1);
  document.getElementById('mpo-svg').innerHTML = `<svg width="100%" height="170" viewBox="0 0 490 170">
    <line x1="42" y1="20" x2="42" y2="148" stroke="#dadce0"/><line x1="42" y1="148" x2="465" y2="148" stroke="#dadce0"/>
    <line x1="42" y1="${y4}" x2="465" y2="${y4}" stroke="#b06000" stroke-dasharray="4,3"/>
    <text x="468" y="${y4}" font-size="10" fill="#b06000">MPO 4</text>
    <text x="4" y="25" font-size="10" fill="#5f6368">MPO 6</text><text x="210" y="165" font-size="10.5" fill="#5f6368">TPSA (Å²)</text>
    ${pts}
  </svg>`;

  const trials = (D.clinical && D.clinical.trials) ? D.clinical.trials : [];
  document.getElementById('trials-body').innerHTML = trials.map(r => `<tr>
    <td class="mono"><a href="${esc(r.trial_url)}" target="_blank">${esc(r.nct_id)}</a></td>
    <td>${esc(r.phase)}</td><td>${esc(r.overall_status)}</td><td class="mono">${esc(r.enrollment)}</td>
    <td>${esc(r.matched_atlas_drugs)}</td><td>${esc(r.brief_title)}</td>
  </tr>`).join('');

  const cw = (D.clinical && D.clinical.chembl_warnings) ? D.clinical.chembl_warnings : [];
  document.getElementById('warnings-body').innerHTML = cw.map(r => `<tr>
    <td><strong>${esc(r.compound)}</strong></td><td class="mono">${esc(r.max_phase)}</td>
    <td>${r.oral ? 'Oral ' : ''}${r.parenteral ? 'IV/IM' : ''}</td>
    <td>${r.black_box_warning ? '<span class="pill pill-bad">Boxed Warning</span>' : '<span class="pill pill-ok">None</span>'}</td>
    <td>${esc(r.regulatory_warnings || r.mechanism_of_action)}</td>
  </tr>`).join('');
}

function loadSampleSignature() {
  document.getElementById('batch-input').value = "BPS_RS26365\nsctV\ntssL\ntssH\nbsaS\npenA\noprM\nfolA\namrB\npchE\nwcbB";
  runBatchTriage();
}

function runBatchTriage() {
  const raw = document.getElementById('batch-input').value || '';
  const tokens = Array.from(new Set(raw.split(/[\s,;]+/).map(s => s.trim()).filter(Boolean)));
  const found = [];
  const missing = [];
  tokens.forEach(tok => {
    const g = GENE_MAP.get(tok.toUpperCase());
    if (g) found.push(g); else missing.push(tok);
  });
  lastBatchRows = found;
  const nEss = found.filter(g => g.essential === 1).length;
  const nHost = found.filter(g => g.host_log2FC !== null && g.host_log2FC > 1).length;
  const nTop = found.filter(g => g.Target_Tier === 'Top' || g.Target_Tier === 'Strong').length;
  document.getElementById('batch-summary').innerHTML = `
    <span class="pill pill-info">${found.length} matched</span>
    <span class="pill pill-ok">${nEss} experimental essential</span>
    <span class="pill pill-warn">${nHost} host-induced (log₂FC &gt; 1)</span>
    <span class="pill pill-info">${nTop} Top/Strong Scorecard</span>` +
    (missing.length ? `<div class="card-sub" style="margin-top:4px;">Unmatched: ${esc(missing.join(', '))}</div>` : '');
  document.getElementById('batch-body').innerHTML = found.map(g => `<tr class="clickable" onclick="selectGene('${g.Gene}');switchTab('tab-explorer')">
    <td class="mono">${esc(g.Gene)}</td><td><strong>${esc(g.Symbol)}</strong></td><td class="mono">${num(g.Target_Priority,1)}</td>
    <td>${esc(g.Target_Tier)}</td><td class="mono">${num(g.host_log2FC,2)}</td><td>${g.essential===1?'Yes':'No'}</td>
    <td>${g.Is_AMR?'AMR ':''}${g.Is_Virulence?'Vir':''}</td>
  </tr>`).join('');
}

function downloadBatchCsv() {
  if (!lastBatchRows.length) return;
  const cols = ['Gene','Symbol','Product','Target_Priority','Target_Tier','host_log2FC','essential','Is_AMR','Is_Virulence','PDB'];
  const csv = [cols.join(',')].concat(lastBatchRows.map(g => cols.map(c => `"${String(g[c]??'').replace(/"/g,'""')}"`).join(','))).join('\n');
  const blob = new Blob([csv], {type:'text/csv'});
  const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = 'bps_batch_triage.csv'; a.click();
}

function renderHostAndLit() {
  const hdt = (D.host && D.host.hdt_targets) ? D.host.hdt_targets : [];
  document.getElementById('hdt-body').innerHTML = hdt.map(r => `<tr>
    <td><strong><a href="${esc(r.opentargets_url)}" target="_blank">${esc(r.human_symbol)}</a></strong></td>
    <td class="mono">${num(r.mouse_mean_tpm,1)}</td><td class="mono">${esc(r.max_clinical_phase)}</td>
    <td>${esc(r.functional_role)}</td><td>${esc(r.known_hdt_drugs)}</td>
  </tr>`).join('');

  const q = (document.getElementById('lit-search').value || '').trim().toLowerCase();
  const lit = ((D.host && D.host.literature) ? D.host.literature : []).filter(r =>
    !q || `${r.title} ${r.first_author} ${r.topic_category} ${r.matched_entities}`.toLowerCase().includes(q)
  );
  document.getElementById('lit-body').innerHTML = lit.map(r => `<tr>
    <td class="mono">${esc(r.pub_year)}</td><td class="mono">${esc(r.cited_by_count)}</td>
    <td>${esc(r.topic_category)}</td><td>${esc(r.first_author)}</td>
    <td><a href="${esc(r.europepmc_url)}" target="_blank">${esc(r.title)}</a></td>
  </tr>`).join('');
}

function renderApi() {
  const eps = (D.index && D.index.meta && D.index.meta.endpoints) ? D.index.meta.endpoints : [];
  const descMap = {
    'api/v1/index.json': 'Dataset summary, version, and all 86 SQLite table schemas',
    'api/v1/genes_compact.json': 'Columnar table of all 6,425 K96243 genes + essentiality & scorecard',
    'api/v1/scorecard_details.json': 'TPM profiles, SiteMap pockets, InterPro, PAE, Foldseek & STRING PPIs',
    'api/v1/selectivity_mmgbsa.json': '115 Prime MM-GBSA poses + human ATP5F1B counter-screen',
    'api/v1/qsar_sali.json': '40 QSAR benchmarks, Tukey tiers, SALI cliffs & MMPA pairs',
    'api/v1/clinical_drugs.json': '13 ClinicalTrials.gov studies, 29 CNS MPO profiles, FDA & ChEMBL warnings',
    'api/v1/host_hdt_lit.json': '32 Host-Directed Therapy targets, 60 Reactome pathways, 90 Europe PMC papers',
    'api/v1/BPS_Transcriptome_Atlas_gene_sets.gmt': 'Standard GMT gene sets for GSEA / ORA enrichment',
  };
  document.getElementById('api-list-body').innerHTML = eps.map(e => `<tr>
    <td class="mono"><a href="${esc(e)}" target="_blank">${esc(e)}</a></td>
    <td>${esc(descMap[e] || 'Static JSON dataset')}</td>
  </tr>`).join('');
}

function handleHash() {
  const h = window.location.hash || '';
  if (h.startsWith('#gene=')) {
    switchTab('tab-explorer');
    selectGene(decodeURIComponent(h.slice(6)));
  } else if (h.startsWith('#target=')) {
    switchTab('tab-explorer');
    selectGene(decodeURIComponent(h.slice(8)));
  } else if (h.startsWith('#tab=')) {
    const t = 'tab-' + h.slice(5);
    if (document.getElementById(t)) switchTab(t);
  }
}

renderHero();
renderPresets();
renderGeneMatches();
renderSelectivity();
renderQsarSali();
renderClinical();
renderHostAndLit();
renderApi();
loadSampleSignature();
selectGene(currentGene ? currentGene.Gene : 'BPS_RS26365');
handleHash();
window.addEventListener('hashchange', handleHash);
</script>
</body>
</html>
"""


def build_manual_html() -> str:
    return r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Manual &amp; Formulas — BPS Transcriptome Atlas (v1.4.0)</title>
<style>
  :root { --bg:#fff; --canvas:#f8f9fa; --ink:#202124; --ink-2:#5f6368; --line:#dadce0; --accent:#00709b; --sans:-apple-system,BlinkMacSystemFont,"SF Pro Text","Inter","Segoe UI",Roboto,sans-serif; --mono:"SF Mono",ui-monospace,Menlo,Consolas,monospace; }
  body { margin:0; font-family:var(--sans); color:var(--ink); background:var(--bg); line-height:1.6; }
  .wrap { max-width:960px; margin:0 auto; padding:28px 24px 60px; }
  .top { border-bottom:1px solid var(--line); padding-bottom:12px; margin-bottom:24px; display:flex; justify-content:space-between; align-items:center; }
  .card { border:1px solid var(--line); border-radius:12px; padding:18px 20px; margin-bottom:16px; background:#fff; }
  code, pre { font-family:var(--mono); font-size:12.5px; background:var(--canvas); padding:2px 6px; border-radius:5px; }
  pre { padding:12px; overflow-x:auto; }
  a { color:var(--accent); text-decoration:none; }
  a:hover { text-decoration:underline; }
</style>
</head>
<body>
<div class="wrap">
  <div class="top">
    <strong>BPS Transcriptome Atlas (v1.4.0) — Technical Manual</strong>
    <div><a href="index.html">← Back to Portal</a> · <a href="https://github.com/siddugayam/BPS_Transcriptome_Atlas" target="_blank">GitHub</a></div>
  </div>
  <div class="card">
    <h2>1. Integrated Target Scorecard (0–100)</h2>
    <p>Each of the 6,425 <em>Burkholderia pseudomallei</em> K96243 genes is ranked by combining host induction (<code>host_log2FC</code>), network centrality, virulence (VFDB), broad-spectrum conservation, druggable family, 3D structure (RCSB PDB / AlphaFold), surface/secreted accessibility, experimental essentiality (+10), and intrinsic AMR penalty (-10).</p>
  </div>
  <div class="card">
    <h2>2. Experimental Essentiality (PMC3950516)</h2>
    <p><code>essential_genes</code> integrates 505 experimentally essential K96243 loci from Moule et al. (2014, <em>mBio</em> <code>PMC3950516</code> Table S1), with 501/505 mapped to RefSeq <code>BPS_RS*</code> locus tags via GFF <code>old_locus_tag</code>, KEGG, STRING, and UniProt. Note: reflects rich-medium laboratory growth rather than <em>in-vivo</em> essentiality.</p>
  </div>
  <div class="card">
    <h2>3. Schrödinger Prime MM-GBSA Selectivity vs. Human ATP5F1B</h2>
    <p>Top ligands (<code>atlas_ligands_prep.maegz</code>) were docked with Glide SP and rescored with Prime MM-GBSA across <code>sctN</code> (<code>Q63KG6</code>), <code>bsaS</code> (<code>Q63K25</code>), <code>tssH</code> (<code>Q63P32</code>), <code>penA</code> (<code>3W4P</code>), and human mitochondrial F1-ATPase subunit beta (<code>ATP5F1B</code>, <code>P06576</code>, Walker A P-loop <code>GGAGVGKT</code>):</p>
    <pre>ΔΔG_selectivity = MMGBSA_dG_Bind(Human ATP5F1B) − MMGBSA_dG_Bind(Bacterial Target)</pre>
    <p>Positive <code>ΔΔG ≥ +3.0 kcal/mol</code> indicates bacterial-selective binding over human mitochondrial ATP synthase.</p>
  </div>
  <div class="card">
    <h2>4. ChEMBL QSAR &amp; SALI Activity Cliffs</h2>
    <p>All 183 unique ChEMBL <em>B. pseudomallei</em> compounds (<code>pKi_CanB</code>, <code>pKi_CanG</code>, <code>pActivity_Mip</code>, and molar whole-cell <code>pMIC_WholeCell</code>) were evaluated under Bemis-Murcko scaffold splitting with Tukey HSD model tiering, Hussain-Rea MMPA fragmentation, and Structure-Activity Landscape Index:</p>
    <pre>SALI(i, j) = |Activity_i − Activity_j| / (1 − Tanimoto_Similarity(i, j))</pre>
  </div>
  <div class="card">
    <h2>5. Static JSON Web Services (<code>api/v1/</code>)</h2>
    <p>All datasets are mirrored as CORS-friendly static JSON files under <a href="api/v1/index.json"><code>api/v1/index.json</code></a> alongside GMT gene sets (<a href="api/v1/BPS_Transcriptome_Atlas_gene_sets.gmt"><code>BPS_Transcriptome_Atlas_gene_sets.gmt</code></a>) and a zero-dependency client (<a href="examples/bps_atlas_client.py"><code>examples/bps_atlas_client.py</code></a>).</p>
  </div>
</div>
</body>
</html>
"""


if __name__ == "__main__":
    main()
