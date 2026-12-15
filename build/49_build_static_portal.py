#!/usr/bin/env python3
"""49_build_static_portal.py — Compile the full-genome, multi-panel zero-server
BPS Transcriptome Atlas (v1.4.0) web server, RDKit 2D chemical depictions,
offline KaTeX manual, and 6,425 per-gene static REST JSON API endpoints under
site/ (GitHub Pages & offline file:// compatible).

Run via:
    /home/beerus/anaconda3/bin/python build/49_build_static_portal.py
"""
import base64
import json
import math
import os
import re
import sqlite3
import sys
from collections import defaultdict
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from portal_content import FORMULA_CARDS, SECTION_GUIDES, TERM_GLOSSARY
from portal_manual import write_manual_files
from portal_ui_css import PORTAL_CSS
from portal_ui_html import PORTAL_BODY_HTML
from portal_ui_js_core import PORTAL_JS_CORE
from portal_ui_js_views_a import PORTAL_JS_VIEWS_A
from portal_ui_js_views_b import PORTAL_JS_VIEWS_B

ROOT = os.path.abspath(os.path.join(HERE, ".."))
DB = os.path.join(ROOT, "database", "bps_transcriptome.db")
SITE = os.path.join(ROOT, "site")
API = os.path.join(SITE, "api", "v1")
API_GENES = os.path.join(API, "genes")
EX = os.path.join(SITE, "examples")
STRUCT3D_MANIFEST = os.path.join(SITE, "struct3d", "manifest.json")

COND_ORDER = [
    "Mouse_Infection",
    "Human_Associated",
    "Biofilm",
    "Stress_Response",
    "Mutant_Study",
    "Pure_Bacterial",
]
CONTRAST_ORDER = [
    "host_vs_nonhost",
    "mouse_vs_pure",
    "host_vs_pure",
    "stress_vs_pure",
    "biofilm_vs_pure",
    "mouse_vs_human",
]


PROB_COLS_LOWER = {
    "host_padj", "padj", "p_adj", "pval", "p_val", "pvalue", "p_value",
    "fdr", "bh_fdr", "qval", "q_value", "evalue", "e_value", "p_vs_best",
    "entities_pvalue", "entities_fdr", "reactions_pvalue",
}


def is_prob_col(col_name: str) -> bool:
    cl = str(col_name).lower()
    return cl in PROB_COLS_LOWER or cl.endswith(("_pval", "_pvalue", "_padj", "_fdr", "_evalue"))


def clean_pval(v, sig=4):
    if v is None:
        return None
    if isinstance(v, (float, np.floating, int, np.integer)):
        fv = float(v)
        if math.isnan(fv) or math.isinf(fv):
            return None
        if fv == 0.0:
            return 0.0
        return float(f"{fv:.{sig}g}")
    s = str(v).strip()
    if s.lower() in ("", "nan", "none", "null"):
        return None
    try:
        fv = float(s)
        if math.isnan(fv) or math.isinf(fv):
            return None
        return 0.0 if fv == 0.0 else float(f"{fv:.{sig}g}")
    except Exception:
        return s


def clean_val(v, digits=4):
    if v is None:
        return None
    if isinstance(v, (float, np.floating)):
        fv = float(v)
        if math.isnan(fv) or math.isinf(fv):
            return None
        return round(fv, digits)
    if isinstance(v, (int, np.integer, bool, np.bool_)):
        return int(v) if not isinstance(v, (bool, np.bool_)) else bool(v)
    s = str(v).strip()
    if s.lower() in ("", "nan", "none", "null"):
        return None
    return s


def df_to_records(df: pd.DataFrame, digits=4) -> list:
    cols = list(df.columns)
    is_prob = [is_prob_col(c) for c in cols]
    return [
        {c: (clean_pval(v, 4) if ip else clean_val(v, digits)) for c, v, ip in zip(cols, row, is_prob)}
        for row in df.itertuples(index=False, name=None)
    ]


def df_to_columnar(df: pd.DataFrame, digits=4) -> dict:
    cols = list(df.columns)
    is_prob = [is_prob_col(c) for c in cols]
    rows = [[(clean_pval(v, 4) if ip else clean_val(v, digits)) for v, ip in zip(row, is_prob)] for row in df.itertuples(index=False, name=None)]
    return {"cols": cols, "rows": rows}


def write_json(path: str, obj) -> None:
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, separators=(",", ":"), ensure_ascii=False)


def build_rdkit_2d_svgs(smiles_map: dict) -> dict:
    """Render clean inline 2D vector depictions via RDKit MolDraw2DSVG."""
    out = {}
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
        from rdkit.Chem.Draw import rdMolDraw2D
    except Exception as exc:
        print("Warning: RDKit unavailable for 2D depictions:", exc)
        return out

    smi_cache = {}
    for key, smi in smiles_map.items():
        if not key or not smi or not isinstance(smi, str):
            continue
        smi = smi.strip()
        if not smi:
            continue
        if smi in smi_cache:
            out[key] = smi_cache[smi]
            continue
        try:
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                continue
            AllChem.Compute2DCoords(mol)
            drawer = rdMolDraw2D.MolDraw2DSVG(240, 160)
            opts = drawer.drawOptions()
            opts.clearBackground = False
            opts.bondLineWidth = 1.65
            opts.padding = 0.08
            drawer.DrawMolecule(mol)
            drawer.FinishDrawing()
            svg = drawer.GetDrawingText()
            svg = re.sub(r"<\?xml[^>]+\?>\s*", "", svg)
            svg = svg.replace("width='240px' height='160px'", "viewBox='0 0 240 160' width='100%' height='100%'")
            smi_cache[smi] = svg
            out[key] = svg
        except Exception:
            continue
    return out


def load_legacy_locus_map() -> dict:
    p = os.path.join(ROOT, "data", "genes", "legacy_locus_map.csv")
    mapping = {}
    if not os.path.exists(p):
        return mapping
    df = pd.read_csv(p)
    if df.shape[1] < 2:
        return mapping
    c0, c1 = df.columns[0], df.columns[1]
    for a, b in zip(df[c0], df[c1]):
        sa, sb = clean_val(a), clean_val(b)
        if not sa or not sb:
            continue
        if sa.startswith("BPS_RS"):
            mapping[sa] = sb
        elif sb.startswith("BPS_RS"):
            mapping[sb] = sa
    return mapping


def main() -> None:
    os.makedirs(API, exist_ok=True)
    os.makedirs(API_GENES, exist_ok=True)
    os.makedirs(EX, exist_ok=True)
    con = sqlite3.connect(DB)

    # 1. Index metadata & 88-table registry
    meta = {
        "name": "BPS Transcriptome Atlas",
        "version": "1.5.0",
        "organism": "Burkholderia pseudomallei K96243",
        "samples": int(con.execute("SELECT COUNT(*) FROM samples").fetchone()[0]),
        "studies": int(con.execute("SELECT COUNT(*) FROM studies").fetchone()[0]),
        "genes": int(con.execute("SELECT COUNT(*) FROM genes").fetchone()[0]),
        "quantified_genes": 6375,
        "tables": int(con.execute("SELECT COUNT(*) FROM _tables").fetchone()[0]),
        "experimental_essential_genes": int(con.execute("SELECT COUNT(*) FROM essential_genes WHERE essential=1").fetchone()[0]),
        "pdb_structures": int(con.execute("SELECT COUNT(*) FROM experimental_pdb_structures").fetchone()[0]),
        "clinical_trials": int(con.execute("SELECT COUNT(*) FROM clinical_trials").fetchone()[0]),
        "openfda_labels": int(con.execute("SELECT COUNT(*) FROM openfda_drug_labels").fetchone()[0]),
        "hdt_targets": int(con.execute("SELECT COUNT(*) FROM host_directed_targets").fetchone()[0]),
        "curated_papers": int(con.execute("SELECT COUNT(*) FROM curated_literature").fetchone()[0]),
        "mmgbsa_evaluations": int(con.execute("SELECT COUNT(*) FROM schrodinger_mmgbsa_selectivity").fetchone()[0]),
        "qsar_compounds": int(pd.read_csv(os.path.join(ROOT, "data", "drug_targets", "chembl_qsar_matrix.csv")).shape[0]),
        "endpoints": [
            "api/v1/index.json",
            "api/v1/genes_compact.json",
            "api/v1/genes/{BPS_RSxxxxx}.json",
            "api/v1/scorecard_details.json",
            "api/v1/atlas_umap.json",
            "api/v1/de_contrasts.json",
            "api/v1/enrichment_gsea.json",
            "api/v1/networks_operons.json",
            "api/v1/amr_variants.json",
            "api/v1/selectivity_mmgbsa.json",
            "api/v1/qsar_sali.json",
            "api/v1/clinical_drugs.json",
            "api/v1/openfda_labels.json",
            "api/v1/host_hdt_lit.json",
            "api/v1/chem_structures_2d.json",
            "api/v1/BPS_Transcriptome_Atlas_gene_sets.gmt",
        ],
    }
    tables_df = pd.read_sql("SELECT table_name, n_rows, n_cols, description FROM _tables ORDER BY table_name", con)
    index_obj = {"meta": meta, "tables": df_to_records(tables_df)}
    write_json(os.path.join(API, "index.json"), index_obj)

    # 2. Full 6,425-gene master table with 43 core multi-omic attributes
    legacy_map = load_legacy_locus_map()
    genes_df = pd.read_sql("""
        SELECT g.Gene,
               e.old_locus_tag AS Legacy,
               COALESCE(NULLIF(g.Gene_Name_Final,''), v.Gene_Name) AS Symbol,
               COALESCE(NULLIF(g.Product_Final,''), v.Product) AS Product,
               g.UniProt, g.PDB, g.Chr, g.Start, g.End, g.Strand, g.Gene_order,
               g.Operon_ID, g.Island_ID, ROUND(g.GC, 1) AS GC, ROUND(g.GC3, 1) AS GC3,
               g.EC_Number, g.KEGG, g.Pfam,
               ROUND(ts.Target_Priority, 1) AS Target_Priority,
               ts.Tier AS Target_Tier,
               ROUND(v.host_log2FC, 2) AS host_log2FC,
               v.host_padj,
               ROUND(ts.Centrality, 4) AS Centrality,
               COALESCE(e.essential, 0) AS essential,
               COALESCE(g.Is_AMR, 0) AS Is_AMR,
               COALESCE(g.Is_Virulence, 0) AS Is_Virulence,
               COALESCE(g.Broad_Spectrum, 0) AS Broad_Spectrum,
               COALESCE(g.Conservation_breadth, 0) AS Conservation_breadth,
               ts.Druggable_Family,
               ts.Known_Drug_Class,
               v.Module,
               ag.Gene_Cluster,
               gpf.Accessibility,
               gpf.n_transmembrane,
               gpf.signal_peptide,
               gpf.n_active_site,
               gpf.n_binding_site,
               sp.Bthai_ortholog,
               ROUND(sp.Bthai_pident, 1) AS Bthai_pident,
               sp.In_Bmallei,
               sp.Pathogenicity_candidate,
               COALESCE(vg.n_variants, 0) AS n_variants,
               COALESCE(ahp.dual_role, 0) AS dual_role
        FROM genes g
        LEFT JOIN v_gene_summary v ON g.Gene = v.Gene
        LEFT JOIN target_scorecard ts ON g.Gene = ts.Gene
        LEFT JOIN essential_genes e ON g.Gene = e.Gene
        LEFT JOIN (SELECT Gene, MAX(Gene_Cluster) AS Gene_Cluster FROM atlas_genes GROUP BY Gene) ag ON g.Gene = ag.Gene
        LEFT JOIN gene_protein_features gpf ON g.Gene = gpf.Gene
        LEFT JOIN species_comparison sp ON g.Gene = sp.Gene
        LEFT JOIN variant_genes vg ON g.Gene = vg.Gene
        LEFT JOIN amr_host_profile ahp ON g.Gene = ahp.Gene
        ORDER BY (ts.Target_Priority IS NULL), ts.Target_Priority DESC, g.Gene ASC
    """, con)
    genes_df["Legacy"] = [
        clean_val(leg) or legacy_map.get(g)
        for g, leg in zip(genes_df["Gene"], genes_df["Legacy"])
    ]
    genes_compact = df_to_columnar(genes_df)
    write_json(os.path.join(API, "genes_compact.json"), genes_compact)

    # 3. Full-genome 6-condition mean TPM + B.ps mean CPM + B. mallei mean CPM (all 6,425 genes!)
    print("Aggregating full-genome 6-condition TPM & B. mallei CPM across 1.35M expression rows...")
    tpm_all = pd.read_sql("""
        SELECT e.Gene, s.Study_Class, ROUND(AVG(e.tpm), 2) AS mean_tpm
        FROM expression e
        JOIN samples s ON s.Sample_ID = e.Sample_ID
        GROUP BY e.Gene, s.Study_Class
    """, con)
    bps_cpm_df = pd.read_sql("SELECT Gene, ROUND(AVG(cpm), 1) AS bps_cpm FROM expression GROUP BY Gene", con)
    bm_cpm_df = pd.read_sql("SELECT Gene, ROUND(Bmallei_mean_CPM, 1) AS bm_cpm FROM bmallei_expression", con)

    bps_cpm_map = dict(zip(bps_cpm_df["Gene"], bps_cpm_df["bps_cpm"]))
    bm_cpm_map = dict(zip(bm_cpm_df["Gene"], bm_cpm_df["bm_cpm"]))
    quant_gene_set = {r[0] for r in con.execute("SELECT DISTINCT Gene FROM differential_expression").fetchall()} | set(bps_cpm_map.keys())
    cond_idx = {c: i for i, c in enumerate(COND_ORDER)}

    expr_by_gene = {}
    for g in genes_df["Gene"]:
        is_quant = g in quant_gene_set
        init_conds = [0.0] * 6 if is_quant else [None] * 6
        bps_c = clean_val(bps_cpm_map.get(g, 0.0 if is_quant else None), 1)
        expr_by_gene[g] = init_conds + [bps_c, clean_val(bm_cpm_map.get(g), 1)]
    for row in tpm_all.itertuples(index=False):
        g, sc, val = row.Gene, row.Study_Class, row.mean_tpm
        if g in expr_by_gene and sc in cond_idx:
            expr_by_gene[g][cond_idx[sc]] = clean_val(val, 2) if val is not None else 0.0

    # 4. Full-genome 6-contrast DESeq2 statistics (38,250 rows across all 6,375 quantified genes, incl. lfcSE & per-contrast baseMean!)
    print("Compiling full-genome 6-contrast DESeq2 matrix (log2FC, lfcSE, padj, per-contrast baseMean)...")
    de_df = pd.read_sql("SELECT Gene, contrast, baseMean, log2FoldChange, lfcSE, padj FROM differential_expression", con)
    c_idx = {c: i for i, c in enumerate(CONTRAST_ORDER)}
    de_by_gene = {}
    de_se_by_gene = {}
    de_bm_by_gene = {}
    de_raw_by_gene = defaultdict(dict)
    de_contrast_summary = {c: {"tested": 0, "up": 0, "down": 0} for c in CONTRAST_ORDER}
    for row in de_df.itertuples(index=False):
        g, ct, bm, lfc, lfc_se, padj = row.Gene, row.contrast, row.baseMean, row.log2FoldChange, row.lfcSE, row.padj
        if g not in de_by_gene:
            de_by_gene[g] = [clean_val(bm, 1)] + [None] * (len(CONTRAST_ORDER) * 2)
            de_se_by_gene[g] = [None] * len(CONTRAST_ORDER)
            de_bm_by_gene[g] = [None] * len(CONTRAST_ORDER)
        elif de_by_gene[g][0] is None and bm is not None:
            de_by_gene[g][0] = clean_val(bm, 1)
        if ct in c_idx:
            ci = c_idx[ct]
            cbm = clean_val(bm, 1)
            clfc = clean_val(lfc, 5)
            if clfc is not None and lfc is not None:
                flfc = float(lfc)
                for lcut in (0.5, 1.0, 1.5, 2.0, 2.5, 3.0):
                    if abs(flfc) < lcut <= abs(clfc):
                        clfc = round(math.copysign(lcut - 1e-5, flfc), 5)
                    elif abs(flfc) >= lcut > abs(clfc):
                        clfc = round(math.copysign(lcut, flfc), 5)
            cse = clean_val(lfc_se, 4)
            cpadj = clean_pval(padj, 5)
            nlp = None
            if padj is not None and not (isinstance(padj, float) and math.isnan(padj)):
                fpadj = float(padj)
                nlp = round(-math.log10(max(fpadj, 1e-300)), 5)
                for alpha in (0.05, 0.01, 0.001, 0.0001):
                    ncut = -math.log10(alpha)
                    if fpadj >= alpha and nlp >= ncut:
                        nlp = round(math.floor(ncut * 1e5 - 1) / 1e5, 5)
                    elif fpadj < alpha and nlp < ncut:
                        nlp = round(math.ceil(ncut * 1e5 + 1) / 1e5, 5)
            de_by_gene[g][1 + ci * 2] = clfc
            de_by_gene[g][2 + ci * 2] = nlp
            de_se_by_gene[g][ci] = cse
            de_bm_by_gene[g][ci] = cbm
            if ct == "host_vs_nonhost" and cbm is not None:
                de_by_gene[g][0] = cbm
            de_raw_by_gene[g][ct] = {"log2FC": clfc, "lfcSE": cse, "padj": cpadj, "baseMean": cbm}
            if clfc is not None and nlp is not None:
                de_contrast_summary[ct]["tested"] += 1
                if float(lfc) >= 1.0 and float(padj) < 0.05:
                    de_contrast_summary[ct]["up"] += 1
                elif float(lfc) <= -1.0 and float(padj) < 0.05:
                    de_contrast_summary[ct]["down"] += 1

    write_json(os.path.join(API, "de_contrasts.json"), {
        "contrasts": CONTRAST_ORDER,
        "format": "[baseMean_host_vs_nonhost, lfc_0, neglog10padj_0, ..., lfc_5, neglog10padj_5]",
        "contrast_summary": de_contrast_summary,
        "baseMean_by_contrast": de_bm_by_gene,
        "genes": de_by_gene,
    })

    # 5. Full-genome details dictionary (covering ALL annotated, predicted, structural, GO/KEGG, PPI & AMR loci!)
    print("Compiling per-gene functional, structural, domain, GO/KEGG, and interactome annotations...")
    details = defaultdict(dict)

    fn_df = pd.read_sql("SELECT Gene, Function FROM genes WHERE Function IS NOT NULL AND TRIM(Function)<>''", con)
    for r in fn_df.itertuples(index=False):
        details[r.Gene]["function_text"] = str(r.Function).strip()[:750]

    pf_df = pd.read_sql("SELECT Gene, n_neighbours, max_corr, predicted_pathway, predicted_process, predicted_theme, confidence FROM predicted_function", con)
    for r in pf_df.itertuples(index=False):
        details[r.Gene]["predicted_fn"] = {
            "n_nbrs": clean_val(r.n_neighbours),
            "max_corr": clean_val(r.max_corr, 3),
            "pathway": clean_val(r.predicted_pathway),
            "process": clean_val(r.predicted_process),
            "theme": clean_val(r.predicted_theme),
            "conf": clean_val(r.confidence, 3),
        }

    sm_df = pd.read_sql("""
        SELECT Gene, Symbol, Structure_Source, Mean_pLDDT, Site_Rank, Site_Title,
               ROUND(SiteScore, 3) AS SiteScore, ROUND(Dscore, 3) AS Dscore,
               Druggability_Class, ROUND(Volume_A3, 1) AS Volume_A3,
               Center_X, Center_Y, Center_Z, Pocket_Residues
        FROM schrodinger_sitemap ORDER BY Site_Rank
    """, con)
    for g, grp in sm_df.groupby("Gene"):
        details[g]["sitemap"] = df_to_records(grp.drop(columns=["Gene"]))

    ipr_df = pd.read_sql("""
        SELECT Gene, accession, source_db, entry_name, entry_type, start_pos, end_pos, is_interpro_n
        FROM interpro_target_domains ORDER BY start_pos
    """, con)
    for g, grp in ipr_df.groupby("Gene"):
        details[g]["interpro"] = df_to_records(grp.drop(columns=["Gene"]).head(16))

    pae_df = pd.read_sql("""
        SELECT Gene, uniprot_acc, seq_length, mean_plddt, pct_very_high_plddt,
               confidence_assessment, n_rigid_domains, rigid_domain_boundaries, interdomain_pae_summary
        FROM alphafold_pae_domains
    """, con)
    for g, grp in pae_df.groupby("Gene"):
        details[g]["alphafold_pae"] = df_to_records(grp.drop(columns=["Gene"]))[0]

    fs_df = pd.read_sql("""
        SELECT Gene, database, rank, target_id, description, prob, seq_identity, query_cov, evalue
        FROM foldseek_structural_homologs WHERE rank <= 8 ORDER BY prob DESC, rank ASC
    """, con)
    for g, grp in fs_df.groupby("Gene"):
        details[g]["foldseek"] = df_to_records(grp.drop(columns=["Gene"]).head(10))

    epdb_df = pd.read_sql("""
        SELECT pdb_id, Gene, Symbol, uniprot_acc, Target_Priority, Target_Tier,
               resolution_A, method, bound_ligands, title, rcsb_url
        FROM experimental_pdb_structures
        ORDER BY (bound_ligands IS NULL OR bound_ligands=''), resolution_A ASC
    """, con)
    for g, grp in epdb_df.groupby("Gene"):
        details[g]["pdb_structures"] = df_to_records(grp[["pdb_id", "resolution_A", "method", "bound_ligands", "title", "rcsb_url"]].head(12))

    xref_df = pd.read_sql("SELECT Gene, Example_Drugs, ChEMBL, DrugBank, Ortholog_organisms FROM drug_target_crossref", con)
    for g, grp in xref_df.groupby("Gene"):
        rec = df_to_records(grp.drop(columns=["Gene"]))[0]
        if any(rec.values()):
            details[g]["crossref"] = rec

    gd_df = pd.read_sql("SELECT Gene, Symbol, Druggable_Family, drug, drug_class, clinical_status FROM gene_drugs", con)
    for g, grp in gd_df.groupby("Gene"):
        details[g]["gene_drugs"] = df_to_records(grp[["drug", "drug_class", "clinical_status"]])

    cba_gene_df = pd.read_sql("""
        SELECT Gene, molecule_chembl_id, compound_name, standard_type, standard_value, standard_units, pchembl_value, pubmed_id
        FROM chembl_bioactivities WHERE Gene IS NOT NULL AND Gene<>''
        ORDER BY (pchembl_value IS NULL), pchembl_value DESC
    """, con)
    for g, grp in cba_gene_df.groupby("Gene"):
        details[g]["chembl_hits"] = df_to_records(grp.drop(columns=["Gene"]).head(12))

    go_df = pd.read_sql("SELECT Gene, GO_ID, aspect, term FROM gene_go_terms", con)
    for g, grp in go_df.groupby("Gene"):
        details[g]["go_terms"] = [[clean_val(r.GO_ID), clean_val(r.aspect), clean_val(r.term)] for r in grp.head(14).itertuples(index=False)]

    kegg_df = pd.read_sql("SELECT Gene, pathway_id, pathway_name FROM gene_kegg_pathways", con)
    for g, grp in kegg_df.groupby("Gene"):
        details[g]["kegg_paths"] = [[clean_val(r.pathway_id), clean_val(r.pathway_name)] for r in grp.itertuples(index=False)]

    rm_df = pd.read_sql("SELECT gene, locus_tag, drug, drug_class, mechanism_type, change, effect, evidence, reference, pmid, doi FROM resistance_mutations", con)
    for r in rm_df.itertuples(index=False):
        lt = clean_val(r.locus_tag)
        if lt:
            details[lt].setdefault("resistance_mutations", []).append({
                "drug": clean_val(r.drug),
                "change": clean_val(r.change),
                "mechanism_type": clean_val(r.mechanism_type),
                "effect": clean_val(r.effect),
                "pmid": clean_val(r.pmid),
            })

    ppi_all = pd.read_sql("""
        SELECT Gene_A, Gene_B, Symbol_A, Symbol_B, ROUND(combined_score, 3) AS combined_score,
               in_atlas_coexpression, same_operon
        FROM string_ppi_edges ORDER BY combined_score DESC
    """, con)
    for r in ppi_all.itertuples(index=False):
        if r.combined_score >= 0.70:
            if len(details[r.Gene_A].get("ppi", [])) < 10:
                details[r.Gene_A].setdefault("ppi", []).append({
                    "partner_gene": r.Gene_B,
                    "partner_symbol": clean_val(r.Symbol_B) or r.Gene_B,
                    "score": clean_val(r.combined_score, 3),
                    "coexpr": clean_val(r.in_atlas_coexpression),
                    "same_operon": clean_val(r.same_operon),
                })
            if len(details[r.Gene_B].get("ppi", [])) < 10:
                details[r.Gene_B].setdefault("ppi", []).append({
                    "partner_gene": r.Gene_A,
                    "partner_symbol": clean_val(r.Symbol_A) or r.Gene_A,
                    "score": clean_val(r.combined_score, 3),
                    "coexpr": clean_val(r.in_atlas_coexpression),
                    "same_operon": clean_val(r.same_operon),
                })

    # Add protein features detail, TF regulators, co-expression top neighbours, and Glide SP docking per gene
    gpf_extra_df = pd.read_sql("""
        SELECT Gene, n_ptm, binding_ligands, subcellular_location, ptm_detail
        FROM gene_protein_features
    """, con)
    for r in gpf_extra_df.itertuples(index=False):
        rec = {
            "n_ptm": clean_val(r.n_ptm),
            "binding_ligands": clean_val(r.binding_ligands),
            "subcellular_location": clean_val(r.subcellular_location),
            "ptm_detail": clean_val(r.ptm_detail),
        }
        if any(v for v in rec.values()):
            details[r.Gene]["protein_extra"] = rec

    gene_sym_lookup = dict(zip(genes_df["Gene"], genes_df["Symbol"].fillna(genes_df["Gene"])))
    reg_all_df = pd.read_sql("SELECT Regulator, Target, ROUND(Correlation, 3) AS Correlation FROM regulatory_edges ORDER BY ABS(Correlation) DESC", con)
    tf_target_counts = reg_all_df.groupby("Regulator").size().to_dict()
    for g_tf, cnt_tf in tf_target_counts.items():
        details[g_tf]["tf_target_count"] = int(cnt_tf)
    for r in reg_all_df.itertuples(index=False):
        lst = details[r.Target].setdefault("regulators", [])
        if len(lst) < 10:
            lst.append([r.Regulator, clean_val(gene_sym_lookup.get(r.Regulator)) or r.Regulator, clean_val(r.Correlation, 3)])

    co_all_df = pd.read_sql("SELECT source, target, ROUND(weight, 3) AS weight FROM coexpression_edges ORDER BY ABS(weight) DESC", con)
    for r in co_all_df.itertuples(index=False):
        la = details[r.source].setdefault("coexpr_top", [])
        if len(la) < 10:
            la.append([r.target, clean_val(gene_sym_lookup.get(r.target)) or r.target, clean_val(r.weight, 3)])
        lb = details[r.target].setdefault("coexpr_top", [])
        if len(lb) < 10:
            lb.append([r.source, clean_val(gene_sym_lookup.get(r.source)) or r.source, clean_val(r.weight, 3)])

    dock_gene_df = pd.read_sql("""
        SELECT Gene, Compound, ROUND(Docking_Score_kcal_mol, 2) AS dock,
               ROUND(Glide_Emodel, 1) AS emodel, ROUND(Glide_Energy, 1) AS energy,
               ROUND(Glide_HBond, 2) AS hbond
        FROM schrodinger_docking ORDER BY Docking_Score_kcal_mol ASC
    """, con)
    for g, grp in dock_gene_df.groupby("Gene"):
        details[g]["glide_sp"] = df_to_records(grp.drop(columns=["Gene"]).head(15))

    # v1.5.0: Per-gene UniProt biochemistry, molecule processing, curated PMIDs & direct database URLs
    bio_xref_df = pd.read_sql("SELECT * FROM gene_biochemistry_xrefs", con)
    for r in bio_xref_df.itertuples(index=False):
        rec = {
            "rev": clean_val(r.Reviewed_Status),
            "mass": clean_val(r.Mass_Da),
            "rhea": clean_val(r.Rhea_IDs),
            "cat": clean_val(r.Catalytic_Activity),
            "cof": clean_val(r.Cofactors),
            "reg": clean_val(r.Activity_Regulation),
            "path": clean_val(r.Metabolic_Pathway),
            "sub": clean_val(r.Subunit_Structure),
            "ptm": clean_val(r.PTM_Notes),
            "proc": clean_val(r.Processing_Summary),
            "pmids": clean_val(r.Curated_PMIDs),
            "n_pm": clean_val(r.N_Locus_Specific_PMIDs),
            "pm_url": clean_val(r.PubMed_Search_URL),
            "up_url": clean_val(r.UniProt_URL),
            "af_url": clean_val(r.AlphaFold_URL),
            "ncbi_url": clean_val(r.NCBI_Protein_URL),
            "kegg_url": clean_val(r.KEGG_Gene_URL),
            "ipr_url": clean_val(r.InterPro_URL),
            "str_url": clean_val(r.STRING_URL),
        }
        details[r.Gene]["biochem"] = {k: v for k, v in rec.items() if v is not None and v != ""}

    # Add tpm_by_condition into scorecard_details.json for backward API compatibility
    for g, arr in expr_by_gene.items():
        if g in details:
            details[g]["tpm_by_condition"] = {c: arr[i] for i, c in enumerate(COND_ORDER)}

    write_json(os.path.join(API, "scorecard_details.json"), details)

    # 6. Sample & Gene UMAP Atlases, Adaptive Axes, Studies Methodology, Operons, Islands
    samples_umap_df = pd.read_sql("""
        SELECT a.Sample_ID, ROUND(a.PC1, 3) AS PC1, ROUND(a.PC2, 3) AS PC2, ROUND(a.PC3, 3) AS PC3,
               ROUND(a.UMAP1, 3) AS UMAP1, ROUND(a.UMAP2, 3) AS UMAP2, a.Atlas_Cluster,
               a.study_accession, a.Study_Class, a.QC_Tier, ROUND(a.Assignment_Rate, 1) AS Assignment_Rate,
               s.Host_Organism, s.Specimen_Context, s.Sample_Role, s.Perturbation, s.Antibiotic, s.Layout,
               ROUND(ad.Transport, 2) AS Transport, ROUND(ad.Secretion, 2) AS Secretion,
               ROUND(ad.Stress, 2) AS Stress, ROUND(ad.Membrane, 2) AS Membrane,
               ROUND(ad.Motility, 2) AS Motility, ROUND(ad.Regulation, 2) AS Regulation
        FROM atlas_samples a
        LEFT JOIN samples s ON a.Sample_ID = s.Sample_ID
        LEFT JOIN adaptive_state_scores ad ON a.Sample_ID = ad.Sample_ID
        ORDER BY a.Sample_ID
    """, con)
    gene_umap_df = pd.read_sql("SELECT Gene, ROUND(UMAP1, 3) AS UMAP1, ROUND(UMAP2, 3) AS UMAP2, Gene_Cluster FROM atlas_genes", con)
    gene_clusters_df = pd.read_sql("SELECT * FROM atlas_gene_clusters ORDER BY n_genes DESC", con)
    adapt_means_df = pd.read_sql("""
        SELECT Study_Class,
               ROUND(AVG(Transport), 2) AS Transport, ROUND(AVG(Secretion), 2) AS Secretion,
               ROUND(AVG(Stress), 2) AS Stress, ROUND(AVG(Membrane), 2) AS Membrane,
               ROUND(AVG(Motility), 2) AS Motility, ROUND(AVG(Regulation), 2) AS Regulation
        FROM adaptive_state_scores GROUP BY Study_Class ORDER BY Study_Class
    """, con)
    adapt_stats_df = pd.read_sql("SELECT * FROM adaptive_axis_statistics ORDER BY FDR ASC", con)
    studies_meth_df = pd.read_sql("SELECT * FROM study_methodology ORDER BY n_samples DESC", con)
    study_design_df = pd.read_sql("SELECT * FROM study_design ORDER BY n_samples DESC", con)
    in_host_df = pd.read_sql("""
        SELECT Gene, Gene_Name, Product, ROUND(log2FoldChange, 2) AS log2FoldChange, padj,
               Is_Virulence, Broad_Spectrum, ROUND(Centrality, 4) AS Centrality,
               ROUND(Target_Priority, 1) AS Target_Priority, Target_Tier
        FROM v_in_host_program ORDER BY Target_Priority DESC, log2FoldChange DESC LIMIT 420
    """, con)
    operons_df = pd.read_sql("SELECT Operon_ID, n_genes, members FROM operons WHERE n_genes > 1", con)
    operons_map = {r.Operon_ID: [int(r.n_genes), clean_val(r.members)] for r in operons_df.itertuples(index=False)}
    islands_df = pd.read_sql("SELECT * FROM genomic_islands ORDER BY Chr, Start", con)

    # Exact scorecard normalization maxima from 28_target_scorecard.py
    max_host_lfc = float(pd.to_numeric(genes_df["host_log2FC"], errors="coerce").clip(lower=0).max() or 1.0)
    max_centrality = float(pd.to_numeric(genes_df["Centrality"], errors="coerce").clip(lower=0).max() or 1.0)
    max_cons = float(pd.to_numeric(genes_df["Conservation_breadth"], errors="coerce").clip(lower=0).max() or 4.0)

    atlas_obj = {
        "samples": df_to_records(samples_umap_df),
        "gene_umap": df_to_columnar(gene_umap_df, 3),
        "gene_clusters": df_to_records(gene_clusters_df),
        "adaptive_class_means": df_to_records(adapt_means_df),
        "adaptive_stats": df_to_records(adapt_stats_df),
        "studies_meth": df_to_records(studies_meth_df),
        "study_design": df_to_records(study_design_df),
        "in_host_top": df_to_records(in_host_df),
        "operons": operons_map,
        "islands": df_to_records(islands_df),
        "scorecard_maxima": {
            "host_lfc": round(max_host_lfc, 4),
            "centrality": round(max_centrality, 4),
            "conservation": round(max_cons, 4),
        },
    }
    write_json(os.path.join(API, "atlas_umap.json"), atlas_obj)

    # 7. GSEA, ssGSEA & Precomputed Module ORA
    gsea_df = pd.read_sql("SELECT contrast, collection, term, ROUND(ES, 3) AS ES, ROUND(NES, 3) AS NES, pval, FDR, leading_edge FROM gsea_results", con)
    ssgsea_df = pd.read_sql("SELECT term, Study_Class, ROUND(nes, 3) AS nes FROM ssgsea_by_condition", con)
    ss_piv = ssgsea_df.pivot_table(index="term", columns="Study_Class", values="nes")
    ss_conds = [c for c in COND_ORDER if c in ss_piv.columns]
    ss_piv = ss_piv[ss_conds].fillna(0.0)
    ss_order = ss_piv.var(axis=1).sort_values(ascending=False).index
    ss_pathways = [[str(t), [round(float(v), 3) for v in ss_piv.loc[t].tolist()]] for t in ss_order]

    kegg_ora_df = pd.read_sql("SELECT gene_set, pathway_id, pathway_name, k_overlap, n_term, FDR FROM kegg_enrichment ORDER BY FDR ASC", con)
    go_ora_df = pd.read_sql("SELECT gene_set, GO_ID, aspect, GO_term, k_overlap, n_term, FDR FROM go_enrichment ORDER BY FDR ASC LIMIT 500", con)
    enrichment_obj = {
        "gsea": df_to_columnar(gsea_df),
        "ssgsea": {"conditions": ss_conds, "pathways": ss_pathways},
        "mod_ora": {"kegg": df_to_records(kegg_ora_df), "go": df_to_records(go_ora_df)},
    }
    write_json(os.path.join(API, "enrichment_gsea.json"), enrichment_obj)

    # 8. Multi-Layer Networks (STRING PPI 2,052 + Co-Expression Backbone + TF Regulatory Edges + 38 Modules)
    string_edges = [
        [r.Gene_A, r.Gene_B, clean_val(r.combined_score, 3), int(r.in_atlas_coexpression or 0), int(r.same_operon or 0)]
        for r in ppi_all.itertuples(index=False)
    ]
    coexpr_df = pd.read_sql("SELECT source, target, ROUND(weight, 3) AS weight FROM coexpression_edges ORDER BY ABS(weight) DESC LIMIT 4500", con)
    coexpr_edges = [[r.source, r.target, clean_val(r.weight, 3)] for r in coexpr_df.itertuples(index=False)]
    reg_df = pd.read_sql("SELECT Regulator, Target, ROUND(Correlation, 3) AS Correlation FROM regulatory_edges ORDER BY ABS(Correlation) DESC LIMIT 4500", con)
    reg_edges = [[r.Regulator, r.Target, clean_val(r.Correlation, 3)] for r in reg_df.itertuples(index=False)]
    mod_sum_df = pd.read_sql("SELECT Module, n_genes, label, top_kegg, top_go FROM module_summary ORDER BY n_genes DESC", con)

    networks_obj = {
        "string_edges": string_edges,
        "coexpr_edges": coexpr_edges,
        "reg_edges": reg_edges,
        "module_summary": df_to_records(mod_sum_df),
    }
    write_json(os.path.join(API, "networks_operons.json"), {**networks_obj, "islands": atlas_obj["islands"]})

    # 9. AMR Profile, Curated Resistance Mutations, AMRFinderPlus, Abx Samples & All 2,558 Coding Variants
    amr_prof_df = pd.read_sql("SELECT * FROM amr_host_profile ORDER BY dual_role DESC, host_lfc DESC", con)
    amrfinder_df = pd.read_sql("SELECT * FROM amrfinder_hits", con)
    abx_samples_df = pd.read_sql("SELECT Sample_ID, study_accession, Study_Class, Antibiotic, Perturbation FROM samples WHERE Antibiotic IS NOT NULL AND TRIM(Antibiotic)<>''", con)
    variants_df = pd.read_sql("""
        SELECT Chr, POS, REF, ALT, AC, AN, Gene, Symbol, Product, effect, aa_change,
               is_amr_gene, matches_known_mutation, matched_drug
        FROM variant_annotations
        ORDER BY (matches_known_mutation IS NOT NULL AND matches_known_mutation<>'') DESC, AC DESC
    """, con)
    amr_obj = {
        "profile": df_to_records(amr_prof_df),
        "resistance_mutations": df_to_records(rm_df),
        "amrfinder": df_to_records(amrfinder_df),
        "abx_samples": df_to_records(abx_samples_df),
        "variants": df_to_columnar(variants_df),
    }
    write_json(os.path.join(API, "amr_variants.json"), amr_obj)

    # 10. Selectivity, SiteMap, Glide SP & All 333 Experimental PDBs
    mmgbsa_df = pd.read_sql("SELECT * FROM schrodinger_mmgbsa_selectivity ORDER BY (ddG_Selectivity_vs_ATP5F1B IS NULL), ddG_Selectivity_vs_ATP5F1B DESC", con)
    sitemap_r1 = sm_df[sm_df["Site_Rank"] == 1].sort_values("Dscore", ascending=False)
    dock_sp_df = pd.read_sql("SELECT * FROM schrodinger_docking ORDER BY Docking_Score_kcal_mol ASC", con)
    sel_obj = {
        "mmgbsa": df_to_records(mmgbsa_df),
        "sitemap_rank1": df_to_records(sitemap_r1),
        "sitemap_all": df_to_records(sm_df),
        "docking_sp": df_to_records(dock_sp_df),
        "pdb_all": df_to_records(epdb_df),
    }
    write_json(os.path.join(API, "selectivity_mmgbsa.json"), sel_obj)

    # 11. QSAR Benchmarks, Tukey Tiers, 732 Predictions, SALI Cliffs, MMPA & ChEMBL Bioactivities
    qb = pd.read_sql("SELECT * FROM qsar_model_benchmarks ORDER BY Target, Train_CV_R2 DESC", con)
    qt = pd.read_sql("SELECT * FROM qsar_tukey_tiers ORDER BY Target", con)
    qp_df = pd.read_sql("""
        SELECT Compound_ID, Compound_Name, Target, Split, ROUND(Actual, 3) AS Actual,
               ROUND(COALESCE(Predicted, Prediction), 3) AS Predicted,
               ROUND(Residual, 3) AS Residual, Best_Model
        FROM qsar_predictions
    """, con)
    sc_full = pd.read_sql("SELECT Endpoint, Compound_1, Compound_2, smiles_i, smiles_j, Activity_1, Activity_2, Delta_Activity, Similarity, SALI FROM sali_activity_cliffs ORDER BY SALI DESC", con)
    mp_full = pd.read_sql("SELECT Endpoint, Compound_1, Compound_2, SMILES_1, SMILES_2, Transformation, Activity_1, Activity_2, Delta_Activity, Fold_Change, Delta_cLogP, Delta_TPSA FROM mmpa_matched_pairs ORDER BY Abs_Delta_Activity DESC", con)
    chembl_bio_df = pd.read_sql("""
        SELECT molecule_chembl_id, compound_name, smiles, standard_type, standard_relation,
               standard_value, standard_units, ROUND(pchembl_value, 2) AS pchembl_value,
               target_name, target_type, Gene, document_year, pubmed_id
        FROM chembl_bioactivities
        ORDER BY (target_type='SINGLE PROTEIN') DESC, (pchembl_value IS NULL), pchembl_value DESC
        LIMIT 320
    """, con)
    qsar_obj = {
        "benchmarks": df_to_records(qb),
        "tukey_tiers": df_to_records(qt),
        "predictions": df_to_records(qp_df),
        "sali_cliffs": df_to_records(sc_full.drop(columns=["smiles_i", "smiles_j"])),
        "mmpa_pairs": df_to_records(mp_full.drop(columns=["SMILES_1", "SMILES_2"])),
        "chembl_bio": df_to_records(chembl_bio_df.drop(columns=["smiles"])),
    }
    write_json(os.path.join(API, "qsar_sali.json"), qsar_obj)

    # 12. ClinicalTrials, MedChem, QikProp 3D ADMET, FDA Pharmacology, openFDA SPL Labels & ChEMBL Warnings
    ct = pd.read_sql("SELECT nct_id, brief_title, overall_status, phase, study_type, enrollment, start_date, completion_date, lead_sponsor, countries, interventions, matched_atlas_drugs, primary_outcome, has_results, clinical_scope, trial_url FROM clinical_trials ORDER BY (clinical_scope='Melioidosis') DESC, enrollment DESC", con)
    mc = pd.read_sql("SELECT * FROM medchem_descriptors ORDER BY CNS_MPO DESC", con)
    qik_df = pd.read_sql("SELECT * FROM schrodinger_admet ORDER BY qikprop_stars ASC, mol_MW ASC", con)
    fda = pd.read_sql("SELECT compound, atlas_drug, pubchem_cid, formula, mol_weight, fda_indications, mechanism_of_action, ghs_safety_summary, trade_names, pubchem_url FROM drug_fda_pharmacology", con)
    openfda_df = pd.read_sql("SELECT * FROM openfda_drug_labels ORDER BY compound ASC", con)
    write_json(os.path.join(API, "openfda_labels.json"), df_to_records(openfda_df))
    cw = pd.read_sql("SELECT compound, canonical_smiles, chembl_id, max_phase, first_approval, oral, parenteral, black_box_warning, atc_codes, mechanism_of_action, approved_indications, regulatory_warnings, chembl_url FROM chembl_drugs_and_warnings", con)
    dmol = pd.read_sql("SELECT * FROM drug_molecules", con)
    org_mic_df = pd.read_sql("""
        SELECT compound_name, molecule_chembl_id, standard_type, standard_relation,
               standard_value, standard_units, assay_description, document_year, pubmed_id
        FROM chembl_bioactivities
        WHERE target_type='ORGANISM'
        ORDER BY (document_year IS NULL), document_year DESC, standard_value ASC
        LIMIT 220
    """, con)
    clin_obj = {
        "trials": df_to_records(ct),
        "medchem": df_to_records(mc),
        "qikprop": df_to_records(qik_df),
        "fda": df_to_records(fda),
        "openfda_labels": df_to_records(openfda_df),
        "chembl_warnings": df_to_records(cw.drop(columns=["canonical_smiles"])),
        "drug_catalogue": df_to_records(dmol),
        "gene_drugs": df_to_records(gd_df),
        "whole_cell_mics": df_to_records(org_mic_df),
    }
    write_json(os.path.join(API, "clinical_drugs.json"), clin_obj)

    # 13. Dual-RNA-seq Host Top Transcripts (with 4-mouse replicate values), HDT (32), Reactome (60) & Literature (90)
    hdt = pd.read_sql("SELECT * FROM host_directed_targets ORDER BY mouse_mean_tpm DESC", con)
    rx = pd.read_sql("SELECT * FROM host_reactome_pathways ORDER BY fdr ASC, entities_found DESC LIMIT 60", con)
    lit = pd.read_sql("SELECT * FROM curated_literature ORDER BY cited_by_count DESC", con)
    he_df = pd.read_sql("""
        SELECT Gene_ENS, Symbol, ERR7428441, ERR7428442, ERR7428443, ERR7428444,
               (ERR7428441 + ERR7428442 + ERR7428443 + ERR7428444)/4.0 AS mean_TPM
        FROM host_mouse_expression ORDER BY mean_TPM DESC LIMIT 120
    """, con)
    imm_re = re.compile(r"^(Il\d|Ccl|Cxcl|Tnf|Ifn|Nos2|S100a|Nlrp|Tlr|Casp|Stat|Irf|Cd\d|Ly6|Lcn2|Saa|Ngp|Camp|Mpo|Elane|Defa)")
    mouse_top = [
        {
            "Gene_ENS": clean_val(r.Gene_ENS),
            "Symbol": clean_val(r.Symbol) or clean_val(r.Gene_ENS),
            "mean_TPM": clean_val(r.mean_TPM, 1),
            "reps": [clean_val(r.ERR7428441, 1), clean_val(r.ERR7428442, 1), clean_val(r.ERR7428443, 1), clean_val(r.ERR7428444, 1)],
            "immune": int(bool(imm_re.search(str(r.Symbol or "")))),
        }
        for r in he_df.head(32).itertuples(index=False)
    ]
    host_obj = {
        "hdt_targets": df_to_records(hdt),
        "reactome": df_to_records(rx),
        "literature": df_to_records(lit),
        "mouse_top": mouse_top,
    }
    write_json(os.path.join(API, "host_hdt_lit.json"), host_obj)

    # 14. Build RDKit 2D Chemical Structure SVGs for Drugs, MedChem, SALI Cliffs & MMPA Pairs
    print("Rendering RDKit 2D vector chemical depictions...")
    smiles_to_render = {}
    for r in mc.itertuples(index=False):
        if clean_val(r.canonical_smiles):
            smiles_to_render[str(r.compound)] = str(r.canonical_smiles)
            if clean_val(r.chembl_id):
                smiles_to_render[str(r.chembl_id)] = str(r.canonical_smiles)
    for r in cw.itertuples(index=False):
        if clean_val(r.canonical_smiles):
            smiles_to_render.setdefault(str(r.compound), str(r.canonical_smiles))
            if clean_val(r.chembl_id):
                smiles_to_render.setdefault(str(r.chembl_id), str(r.canonical_smiles))
    for r in dmol.itertuples(index=False):
        if clean_val(r.smiles):
            smiles_to_render.setdefault(str(r.drug), str(r.smiles))
    for r in sc_full.itertuples(index=False):
        if clean_val(r.smiles_i):
            smiles_to_render.setdefault(str(r.Compound_1), str(r.smiles_i))
        if clean_val(r.smiles_j):
            smiles_to_render.setdefault(str(r.Compound_2), str(r.smiles_j))
    for r in mp_full.itertuples(index=False):
        if clean_val(r.SMILES_1):
            smiles_to_render.setdefault(str(r.Compound_1), str(r.SMILES_1))
        if clean_val(r.SMILES_2):
            smiles_to_render.setdefault(str(r.Compound_2), str(r.SMILES_2))

    chem2d_svgs = build_rdkit_2d_svgs(smiles_to_render)
    print(f"   Rendered {len(chem2d_svgs)} RDKit 2D chemical SVG keys.")
    write_json(os.path.join(API, "chem_structures_2d.json"), chem2d_svgs)

    # 15. GMT Gene Sets & Client-Side Hypergeometric ORA Gene-Set Library
    gmt_lines = []
    ora_sets = []

    def add_set(name, desc, gene_iter):
        gs = sorted({str(x).strip() for x in gene_iter if pd.notna(x) and str(x).strip()})
        if len(gs) >= 4:
            gmt_lines.append("\t".join([name, desc] + gs))
            ora_sets.append({"id": name, "desc": desc, "genes": gs})

    add_set("BPS_IN_HOST_UP", "Host-induced pathogen programme (log2FC > 1 & padj < 0.05)", genes_df[(genes_df["host_log2FC"] > 1) & (genes_df["host_padj"] < 0.05)]["Gene"])
    add_set("BPS_EXPERIMENTAL_ESSENTIAL", "Moule et al. 2014 PMC3950516 K96243 TraDIS essential loci", genes_df[genes_df["essential"] == 1]["Gene"])
    add_set("BPS_SCORECARD_TOP_STRONG", "Top + Strong Integrated Target Scorecard tiers", genes_df[genes_df["Target_Tier"].isin(["Top", "Strong"])]["Gene"])
    add_set("BPS_CARD_AMR", "CARD antimicrobial resistance homologs", genes_df[genes_df["Is_AMR"] == 1]["Gene"])
    add_set("BPS_DUAL_ROLE_AMR_HOST", "Dual-role resistance determinants induced inside host", genes_df[genes_df["dual_role"] == 1]["Gene"])
    add_set("BPS_VFDB_VIRULENCE", "VFDB experimentally curated virulence homologs", genes_df[genes_df["Is_Virulence"] == 1]["Gene"])
    add_set("BPS_PATHOGENICITY_CANDIDATES", "Conserved in B. mallei and absent in avirulent B. thailandensis", genes_df[genes_df["Pathogenicity_candidate"] == 1]["Gene"])
    add_set("BPS_T3SS_T6SS_SECRETION", "Type III & Type VI secretion apparatus targets", genes_df[genes_df["Druggable_Family"].fillna("").str.contains("secretion", case=False)]["Gene"])

    mod_label_map = dict(zip(mod_sum_df["Module"], mod_sum_df["label"]))
    for mod, grp in genes_df[genes_df["Module"].notna()].groupby("Module"):
        if len(grp) >= 12:
            mname = str(mod).replace(" ", "_")
            add_set(f"BPS_MODULE_{mname}", f"Co-expression {mod}: {mod_label_map.get(mod, 'co-regulated community')}", grp["Gene"])

    gc_label_map = dict(zip(gene_clusters_df["Gene_Cluster"], gene_clusters_df["label"]))
    for gc, grp in genes_df[genes_df["Gene_Cluster"].notna()].groupby("Gene_Cluster"):
        add_set(f"BPS_CLUSTER_{gc}", f"Gene UMAP {gc}: {gc_label_map.get(gc, '')}", grp["Gene"])

    for pid, grp in kegg_df.groupby("pathway_id"):
        if 8 <= len(grp) <= 350:
            pname = str(grp["pathway_name"].iloc[0])
            add_set(f"KEGG_{pid}", pname, grp["Gene"])

    with open(os.path.join(API, "BPS_Transcriptome_Atlas_gene_sets.gmt"), "w", encoding="utf-8") as f:
        f.write("\n".join(gmt_lines) + "\n")

    # 16. Export all 6,425 Per-Gene Static REST JSON API files: site/api/v1/genes/{BPS_RSxxxxx}.json
    print("Exporting 6,425 per-gene static REST JSON records under site/api/v1/genes/...")
    variants_by_gene = defaultdict(list)
    for r in df_to_records(variants_df):
        variants_by_gene[r["Gene"]].append(r)

    gene_records = df_to_records(genes_df)
    for rec in gene_records:
        gid = rec["Gene"]
        earr = expr_by_gene.get(gid, [0, 0, 0, 0, 0, 0, None, None])
        det_g = details.get(gid, {})
        per_gene_payload = {
            **rec,
            "version": "1.5.0",
            "tpm_by_condition": {c: earr[i] for i, c in enumerate(COND_ORDER)},
            "bps_mean_cpm": earr[6],
            "bmallei_mean_cpm": earr[7],
            "deseq2_contrasts": de_raw_by_gene.get(gid, {}),
            "coding_variants": variants_by_gene.get(gid, []),
            "annotations": {k: v for k, v in det_g.items() if k != "tpm_by_condition"},
        }
        write_json(os.path.join(API_GENES, f"{gid}.json"), per_gene_payload)

    # 17. Read offline 3D manifest if present
    struct3d_manifest = {"docked_targets": [], "extra_structures": [], "gene_to_key": {}, "pdb_to_key": {}}
    if os.path.exists(STRUCT3D_MANIFEST):
        with open(STRUCT3D_MANIFEST, "r", encoding="utf-8") as f:
            struct3d_manifest = json.load(f)

    # 18. Write offline/instant JS data bundles (<script> loadable over both https:// and file://)
    bundle_core = {
        "index": index_obj,
        "genes": genes_compact,
        "details": details,
        "atlas": atlas_obj,
        "selectivity": sel_obj,
        "qsar": qsar_obj,
        "clinical": clin_obj,
        "host": host_obj,
        "amr": amr_obj,
        "ora_sets": ora_sets,
        "struct3d_manifest": struct3d_manifest,
        "formulas": FORMULA_CARDS,
        "glossary": TERM_GLOSSARY,
        "guides": SECTION_GUIDES,
    }
    with open(os.path.join(API, "bundle.js"), "w", encoding="utf-8") as f:
        f.write("window.BPS_ATLAS_DATA=")
        json.dump(bundle_core, f, separators=(",", ":"), ensure_ascii=False)
        f.write(";\n")

    bundle_omics = {
        "cond_names": COND_ORDER,
        "expr_by_gene": expr_by_gene,
        "contrasts": CONTRAST_ORDER,
        "de_by_gene": de_by_gene,
        "de_se_by_gene": de_se_by_gene,
        "de_bm_by_gene": de_bm_by_gene,
        "de_contrast_summary": de_contrast_summary,
        "gsea": enrichment_obj["gsea"],
        "ssgsea": enrichment_obj["ssgsea"],
        "mod_ora": enrichment_obj["mod_ora"],
        "networks": networks_obj,
    }
    with open(os.path.join(API, "bundle_omics.js"), "w", encoding="utf-8") as f:
        f.write("window.BPS_OMICS_DATA=")
        json.dump(bundle_omics, f, separators=(",", ":"), ensure_ascii=False)
        f.write(";\n")

    # 18b. Full 6,375-gene x 212-sample log2(TPM + 1) Uint16 matrix for true sample-level boxplots, study violins, UMAP overlays & co-expression scatters
    print("Packing full 6,375 x 212 per-sample log2(TPM+1) Uint16 expression matrix...")
    sample_order = samples_umap_df["Sample_ID"].tolist()
    expr_full_df = pd.read_sql("SELECT Gene, Sample_ID, tpm FROM expression", con)
    q_genes = sorted(quant_gene_set)
    piv_tpm = expr_full_df.pivot(index="Gene", columns="Sample_ID", values="tpm").reindex(index=q_genes, columns=sample_order).fillna(0.0)
    u16_mat = np.clip(np.round(np.log2(piv_tpm.values + 1.0) * 256.0), 0, 65535).astype("<u2")
    tpm212_payload = {
        "scale": 256.0,
        "encoding": "uint16_le_base64_log2_tpm_plus_1",
        "n_genes": len(q_genes),
        "n_samples": len(sample_order),
        "genes": q_genes,
        "samples": sample_order,
        "b64": base64.b64encode(u16_mat.tobytes()).decode("ascii"),
    }
    with open(os.path.join(API, "bundle_tpm212.js"), "w", encoding="utf-8") as f:
        f.write("window.BPS_TPM212_DATA=")
        json.dump(tpm212_payload, f, separators=(",", ":"), ensure_ascii=False)
        f.write(";\n")

    with open(os.path.join(API, "bundle_chem2d.js"), "w", encoding="utf-8") as f:
        f.write("window.BPS_CHEM2D_SVGS=")
        json.dump(chem2d_svgs, f, separators=(",", ":"), ensure_ascii=False)
        f.write(";\n")

    con.close()

    # 19. Web Manifest, Examples, Python REST Client, Manual & Index HTML
    manifest = {
        "name": "BPS Transcriptome Atlas (v1.5.0)",
        "short_name": "BPS Atlas",
        "start_url": "./index.html",
        "display": "standalone",
        "background_color": "#ffffff",
        "theme_color": "#00709b",
        "description": "Zero-server Burkholderia pseudomallei K96243 transcriptome, biochemistry, 3D ATP5F1B selectivity, scaffold-split QSAR, openFDA, and clinical portal.",
    }
    write_json(os.path.join(SITE, "manifest.webmanifest"), manifest)

    with open(os.path.join(EX, "sample_gene_signature.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join([
            "BPS_RS26365", "sctV", "tssL", "tssH", "bsaS", "bsaT", "tssI",
            "penA", "oprM", "folA", "amrB", "pchE", "wcbB",
        ]) + "\n")

    client_py = '''#!/usr/bin/env python3
"""Zero-dependency Python REST client for BPS Transcriptome Atlas (v1.5.0) static JSON API."""
import json
import sys
import urllib.request

DEFAULT_BASE = "https://siddugayam.github.io/BPS_Transcriptome_Atlas/api/v1"


def fetch(endpoint: str, base: str = DEFAULT_BASE):
    url = f"{base.rstrip('/')}/{endpoint.lstrip('/')}"
    with urllib.request.urlopen(url, timeout=25) as resp:
        return json.loads(resp.read().decode("utf-8"))


if __name__ == "__main__":
    base_url = sys.argv[1] if len(sys.argv) > 1 and sys.argv[1].startswith("http") else DEFAULT_BASE
    gene_arg = sys.argv[2] if len(sys.argv) > 2 else (sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith("http") else "BPS_RS26365")

    idx = fetch("index.json", base_url)
    m = idx["meta"]
    print(f"BPS Transcriptome Atlas v{m['version']} | {m['samples']} samples | {m['genes']} genes | {m['tables']} tables")

    g = fetch(f"genes/{gene_arg}.json", base_url)
    print(f"Locus {g['Gene']} ({g.get('Symbol') or 'unnamed'}): Priority={g.get('Target_Priority')} ({g.get('Target_Tier')}) | Essential={g.get('essential')} | Host log2FC={g.get('host_log2FC')}")
    print("  Mean TPM by condition:", g.get("tpm_by_condition"))
'''
    with open(os.path.join(EX, "bps_atlas_client.py"), "w", encoding="utf-8") as f:
        f.write(client_py)

    html = assemble_index_html()
    index_path = os.path.join(SITE, "index.html")
    with open(index_path, "w", encoding="utf-8") as f:
        f.write(html)
    write_manual_files(SITE)
    with open(os.path.join(SITE, "404.html"), "w", encoding="utf-8") as f:
        f.write('<!DOCTYPE html><html lang="en"><head><meta charset="UTF-8"><meta http-equiv="refresh" content="0;url=./index.html"><title>BPS Transcriptome Atlas — Redirecting</title></head><body><script>location.replace("./index.html" + (location.hash || ""));</script></body></html>\n')
    with open(os.path.join(SITE, ".nojekyll"), "w", encoding="utf-8") as f:
        f.write("")

    print(f"Successfully built BPS Transcriptome Atlas v1.5.0 portal: {index_path} ({len(html.splitlines()):,} lines, {len(html):,} bytes)")


def assemble_index_html() -> str:
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>BPS Transcriptome Atlas (v1.5.0) — B. pseudomallei Multi-Omics, Biochemistry, 3D Selectivity, QSAR &amp; openFDA Server</title>
<meta name="description" content="Zero-server research portal integrating 212 Burkholderia pseudomallei RNA-seq runs, UniProt biochemistry &amp; processing, Sample &amp; Gene UMAPs, 6 DESeq2 contrasts, GSEA/ORA, STRING/TF networks, PMC3950516 essentiality, Schrödinger Prime MM-GBSA human ATP5F1B selectivity, 2D RDKit ChEMBL QSAR/SALI, openFDA drug labels, ClinicalTrials.gov, PubMed, and Host-Directed Therapy.">
<meta property="og:title" content="BPS Transcriptome Atlas (v1.5.0) — B. pseudomallei Multi-Omics, 3D Selectivity &amp; Clinical Server">
<meta property="og:description" content="Interactive 3D docked pose &amp; binding-site viewer, UniProt biochemistry &amp; processing, 212-run &amp; 12-cluster UMAPs, 6-contrast Volcano/MA, multi-layer networks, Prime MM-GBSA vs human ATP5F1B, 2D RDKit QSAR/SALI, openFDA SPL labels, and client-side exact ORA.">
<meta property="og:type" content="website">
<meta property="og:url" content="https://siddugayam.github.io/BPS_Transcriptome_Atlas/">
<link rel="canonical" href="https://siddugayam.github.io/BPS_Transcriptome_Atlas/">
<link rel="manifest" href="manifest.webmanifest">
<link rel="icon" type="image/svg+xml" href="data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 32 32'%3E%3Crect width='32' height='32' rx='8' fill='%23111315'/%3E%3Ccircle cx='11.5' cy='16' r='5' fill='%23009f4d'/%3E%3Ccircle cx='20.5' cy='16' r='5' fill='%2300709b'/%3E%3C/svg%3E">
<script type="application/ld+json">
{{
  "@context": "https://schema.org",
  "@type": "Dataset",
  "name": "BPS Transcriptome Atlas (v1.5.0)",
  "version": "1.5.0",
  "url": "https://siddugayam.github.io/BPS_Transcriptome_Atlas/",
  "sameAs": "https://github.com/siddugayam/BPS_Transcriptome_Atlas",
  "description": "Unified Burkholderia pseudomallei K96243 transcriptome (212 runs, 18 BioProjects), experimental TraDIS essentiality (PMC3950516), Schrödinger Prime MM-GBSA selectivity vs. human mitochondrial ATP5F1B, scaffold-split ChEMBL QSAR/MMPA/SALI, clinical pharmacology, and dual-RNA-seq host-directed therapy atlas.",
  "license": "https://creativecommons.org/licenses/by/4.0/",
  "isAccessibleForFree": true,
  "keywords": ["Burkholderia pseudomallei", "melioidosis", "RNA-seq", "UMAP", "MM-GBSA", "ATP5F1B selectivity", "QSAR", "SALI", "host-directed therapy"]
}}
</script>
<link rel="stylesheet" href="vendor/katex/katex.min.css">
<script src="vendor/katex/katex.min.js"></script>
<script src="vendor/3Dmol-min.js"></script>
<script src="api/v1/bundle.js"></script>
<script src="api/v1/bundle_omics.js"></script>
<script src="api/v1/bundle_tpm212.js"></script>
<script src="api/v1/bundle_chem2d.js"></script>
<style>
{PORTAL_CSS}
</style>
</head>
<body>
{PORTAL_BODY_HTML}
<script>
{PORTAL_JS_CORE}
{PORTAL_JS_VIEWS_A}
{PORTAL_JS_VIEWS_B}
</script>
</body>
</html>
"""


if __name__ == "__main__":
    main()
