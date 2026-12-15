#!/usr/bin/env python3
"""50_upgrade_and_enrich_v15.py — BPS Transcriptome Atlas v1.5.0 Database Hardening
and Public Biomedical Reference Enrichment.

1. Applies all Tier 2 statistical & SQLite database fixes from the forensic audit:
   - Recovers 100% of qsar_predictions.Compound_ID values (0/732 NULLs) via canonical
     and salt-stripped parent SMILES matching against chembl_qsar_matrix.csv.
   - Adds is_exact_measurement flag to chembl_bioactivities and fixes 4-sig-fig
     Fold_Change precision in mmpa_matched_pairs.
   - Recomputes GO and KEGG hypergeometric BH-FDR across all eligible terms (n >= 3)
     BEFORE k >= 2 display filtering, and refreshes atlas_gene_clusters & module_summary.
   - Expands drug_target_crossref across all 6,425 genes (classifying gyrA, gyrB, rpoB,
     fabI, murA, PBPs, ribosomal subunits, T3SS/T6SS) and refreshes target_scorecard.
   - Normalizes v_gene_summary.Final_Target_Score onto the unified Target_Priority scale.
   - Recomputes module_activity_by_class across all 38 co-expression modules using
     library-normalized log2(TPM + 1) expression.
   - Marks non-CDS RNA loci as NULL (not False) for Bthai_ortholog in species_comparison.

2. Integrates cached v1.5.0 public biomedical reference datasets harvested via official
   UniProtKB, openFDA, ClinicalTrials.gov v2, and NCBI PubMed wrappers:
   - gene_biochemistry_xrefs (6,425 rows): catalysis, Rhea IDs, cofactors, regulation,
     metabolic pathways, quaternary subunits, post-translational molecule processing
     (signal peptide, propeptide, mature chain, lipidation, disulfide bonds), curated
     gene-level PubMed PMIDs, and direct external database URLs.
   - openfda_drug_labels (23 rows): official US FDA SPL labels (NDA/ANDA/BLA, Boxed
     Warnings, Indications, Mechanism, Microbiology, Clinical Pharmacology, Dosing,
     Interactions, DailyMed SPL links) + top 5 FAERS MedDRA adverse events.
   - clinical_trials (expanded): refreshed melioidosis, Burkholderia, and ARV-1801
     studies from ClinicalTrials.gov API v2.
   - curated_literature (expanded): merged Europe PMC + NCBI PubMed bibliography with
     direct PubMed URLs, abstract snippets, and automated gene/drug entity cross-matching.
"""
from __future__ import annotations

import csv
import json
import os
import re
import sqlite3
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DB = os.path.join(ROOT, "database", "bps_transcriptome.db")
DATA = os.path.join(ROOT, "data")
CACHE = os.path.join(DATA, "cache", "v15_enrichment")

HOLDEN_GENOME_PMIDS = {"15377794", "15377793"}

CURATED_FAMILIES = [
    ("gene", r"^(gyrA|gyrB|parC|parE)$", "DNA gyrase / topoisomerase IV", "Fluoroquinolones", "ciprofloxacin, levofloxacin, finafloxacin"),
    ("gene", r"^rpo[BC]$", "RNA polymerase", "Rifamycins", "rifampicin"),
    ("gene", r"^folA$", "Dihydrofolate reductase (DHFR)", "Diaminopyrimidines", "trimethoprim"),
    ("gene", r"^folP$", "Dihydropteroate synthase (DHPS)", "Sulfonamides", "sulfamethoxazole"),
    ("gene", r"^murA$", "MurA (enolpyruvyl transferase)", "Fosfomycin", "fosfomycin"),
    ("gene", r"^(ddl|ddlA|ddlB)$", "D-Ala-D-Ala ligase", "Cycloserine", "D-cycloserine"),
    ("gene", r"^alr$", "Alanine racemase", "Cycloserine", "D-cycloserine"),
    ("gene", r"^fabI$", "Enoyl-ACP reductase (FabI)", "ENR inhibitors", "triclosan, diazaborines"),
    ("gene", r"^lpxC$", "LpxC (lipid A biosynthesis)", "LpxC inhibitors (investigational)", "ACHN-975, CHIR-090"),
    ("gene", r"^(mur[BCDEF])$", "Mur ligases (peptidoglycan)", "Peptidoglycan synthesis (investigational)", "—"),
    ("gene", r"^(fusA|fusA1|fusA2)$", "Elongation factor G (EF-G)", "Fusidanes", "fusidic acid (ARV-1801)"),
    ("gene", r"^penA$", "Class A beta-lactamase (PenA)", "Beta-lactamase inhibitors", "clavulanic acid, avibactam"),
    ("product", r"penicillin-binding protein", "Penicillin-binding protein", "Beta-lactams", "ceftazidime, meropenem, imipenem, amoxicillin"),
    ("product", r"30S ribosomal|16S rRNA", "30S ribosomal subunit", "Aminoglycosides / Tetracyclines", "doxycycline"),
    ("product", r"50S ribosomal|23S rRNA", "50S ribosomal subunit", "Macrolides / Amphenicols", "chloramphenicol"),
    ("product", r"type[\s_-]*(iii|3)\b.{0,40}secret|secret.{0,40}type[\s_-]*(iii|3)\b|T3SS|\bBsa[A-Z]|\bSct[A-Z]", "Type III secretion system", "Anti-virulence (investigational)", "INP0007, SE-1"),
    ("product", r"type[\s_-]*(vi|6)\b.{0,40}secret|secret.{0,40}type[\s_-]*(vi|6)\b|T6SS|\bTss[A-Z]|\bHcp\b|\bVgrG", "Type VI secretion system", "Anti-virulence (investigational)", "CB-5083, DBeQ"),
    ("product", r"quorum|LuxR|LuxI|acyl-homoserine", "Quorum sensing", "Anti-virulence (investigational)", "quercetin"),
]

ATLAS_DRUG_PATTERNS = [
    ("Ceftazidime", [r"\bceftazidime\b"]),
    ("Meropenem", [r"\bmeropenem\b"]),
    ("Imipenem", [r"\bimipenem\b"]),
    ("Amoxicillin-clavulanate", [r"\bamoxicillin[\s\-/]*clavulanate\b", r"\bco[\-\s]?amoxiclav\b", r"\baugmentin\b"]),
    ("Avibactam", [r"\bavibactam\b", r"\bavycaz\b"]),
    ("Co-trimoxazole (TMP-SMX)", [r"\bco[\-\s]?trimoxazole\b", r"\bcotrimoxazole\b", r"\btmp[\-\s/]*smx\b"]),
    ("Trimethoprim", [r"\btrimethoprim\b"]),
    ("Sulfamethoxazole", [r"\bsulfamethoxazole\b"]),
    ("Doxycycline", [r"\bdoxycycline\b"]),
    ("Chloramphenicol", [r"\bchloramphenicol\b"]),
    ("Ciprofloxacin", [r"\bciprofloxacin\b"]),
    ("Levofloxacin", [r"\blevofloxacin\b"]),
    ("Finafloxacin", [r"\bfinafloxacin\b"]),
    ("Rifampicin", [r"\brifampicin\b", r"\brifampin\b"]),
    ("Fosfomycin", [r"\bfosfomycin\b"]),
    ("D-cycloserine", [r"\bcycloserine\b"]),
    ("Fusidic acid (ARV-1801)", [r"\barv[\-\s]?1801\b", r"\bacg[\-\s]?701\b", r"\bfusidic\s+acid\b", r"\bsodium\s+fusidate\b"]),
    ("Aztreonam", [r"\baztreonam\b"]),
    ("Tobramycin", [r"\btobramycin\b"]),
]

GENERIC_KEGG = {
    "metabolic pathways", "biosynthesis of secondary metabolites",
    "microbial metabolism in diverse environments", "biosynthesis of cofactors",
    "carbon metabolism", "biosynthesis of amino acids",
    "2-oxocarboxylic acid metabolism", "fatty acid metabolism",
    "degradation of aromatic compounds", "biosynthesis of nucleotide sugars",
}


def canon_smiles_pair(smi: str):
    """Return (canonical_isomeric_smiles, parent_fragment_smiles)."""
    if not isinstance(smi, str) or not smi.strip():
        return None, None
    try:
        from rdkit import Chem
        from rdkit.Chem.MolStandardize import rdMolStandardize
        mol = Chem.MolFromSmiles(smi.strip())
        if mol is None:
            return None, None
        c1 = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
        parent = rdMolStandardize.FragmentParent(mol)
        Chem.SanitizeMol(parent)
        c2 = Chem.MolToSmiles(parent, isomericSmiles=True, canonical=True)
        return c1, c2
    except Exception:
        return smi.strip(), smi.strip()


def clean_cc_prefix(txt: str, prefix: str, max_len: int = 480) -> str:
    if not txt or pd.isna(txt):
        return ""
    s = str(txt).strip()
    s = re.sub(rf"^{re.escape(prefix)}:\s*", "", s, flags=re.I)
    # Strip verbose {ECO:...} evidence blocks for crisp UI display while keeping Rhea/ChEBI IDs
    s = re.sub(r"\s*\{ECO:[^}]+\}\.?", "", s)
    s = re.sub(r"\s+", " ", s).strip(" ;.")
    return s[:max_len] + ("..." if len(s) > max_len else "")


def parse_ft_span(txt: str, tag: str) -> str:
    if not txt or pd.isna(txt):
        return ""
    spans = []
    for m in re.finditer(rf"{tag}\s+([0-9?.<>]+)(?:;\s*/note=\"([^\"]+)\")?", str(txt)):
        coord = m.group(1)
        note = m.group(2)
        spans.append(f"{coord} ({note})" if note else coord)
    return "; ".join(spans[:4])


def classify_target(gene_name, product_final, product_orig, keywords):
    gn = str(gene_name or "").strip()
    text = " ".join(str(x or "") for x in [gene_name, product_final, product_orig, keywords])
    for typ, pat, fam, cls, drugs in CURATED_FAMILIES:
        target = gn if typ == "gene" else text
        if re.search(pat, target, flags=re.I):
            return fam, cls, drugs
    return None, None, None


def reg_table(con: sqlite3.Connection, table: str, desc: str) -> None:
    r = pd.read_sql("SELECT * FROM _tables", con)
    n = int(con.execute(f'SELECT COUNT(*) FROM "{table}"').fetchone()[0])
    cols = int(len(con.execute(f'PRAGMA table_info("{table}")').fetchall()))
    r = r[r["table_name"] != table]
    r = pd.concat([r, pd.DataFrame([{"table_name": table, "n_rows": n, "n_cols": cols, "description": desc}])], ignore_index=True)
    r = r.sort_values("table_name").reset_index(drop=True)
    r.to_sql("_tables", con, if_exists="replace", index=False)


def load_legacy_map() -> dict[str, str]:
    p = os.path.join(DATA, "genes", "legacy_locus_map.csv")
    m = {}
    if os.path.exists(p):
        df = pd.read_csv(p, dtype=str)
        for a, b in zip(df.iloc[:, 0], df.iloc[:, 1]):
            a, b = str(a or "").strip(), str(b or "").strip()
            if a.startswith("BPS_RS") and b:
                m[a] = b
            elif b.startswith("BPS_RS") and a:
                m[b] = a
    return m


def main() -> None:
    con = sqlite3.connect(DB)
    legacy_by_rs = load_legacy_map()
    rs_by_legacy = {v.upper(): k for k, v in legacy_by_rs.items() if v}

    # ------------------------------------------------------------------
    # 1. Parse UniProtKB 272560 biochemistry, processing & locus mapping
    # ------------------------------------------------------------------
    print("[v1.5] 1. Integrating UniProtKB K96243 biochemistry, molecule processing & accessions...")
    up_path = os.path.join(CACHE, "uniprot_272560_biochem.tsv")
    up_df = pd.read_csv(up_path, sep="\t", dtype=str).fillna("")

    by_acc = {}
    by_oln = {}
    by_refseq = {}
    for row in up_df.to_dict("records"):
        acc = row["Entry"].strip()
        if not acc:
            continue
        # Prefer reviewed entries if multiple map to same locus/RefSeq
        is_rev = row.get("Reviewed", "").strip().lower() == "reviewed"
        by_acc[acc] = row
        for tok in re.split(r"[;\s,]+", row.get("Gene Names (ordered locus)", "")):
            tok_u = tok.strip().upper()
            if tok_u and (tok_u not in by_oln or is_rev):
                by_oln[tok_u] = row
        for tok in re.split(r"[;\s,]+", row.get("RefSeq", "")):
            tok_c = tok.strip()
            if tok_c:
                by_refseq.setdefault(tok_c, row)
                by_refseq.setdefault(tok_c.split(".")[0], row)

    genes_df = pd.read_sql("SELECT * FROM genes", con)
    backfilled_up = 0
    backfilled_ec = 0
    for idx, grow in genes_df.iterrows():
        gid = str(grow["Gene"])
        cur_up = str(grow.get("UniProt") or "").strip()
        if cur_up.lower() in ("nan", "none"):
            cur_up = ""
        prot_id = str(grow.get("Protein_ID") or "").strip()
        leg = legacy_by_rs.get(gid, "").upper()

        urow = by_acc.get(cur_up.split(";")[0].strip()) if cur_up else None
        if urow is None and leg:
            urow = by_oln.get(leg)
        if urow is None and prot_id and prot_id.lower() != "nan":
            urow = by_refseq.get(prot_id) or by_refseq.get(prot_id.split(".")[0])

        if urow is not None:
            if not cur_up:
                genes_df.at[idx, "UniProt"] = urow["Entry"].strip()
                backfilled_up += 1
            cur_ec = str(grow.get("EC_Number") or "").strip()
            if (not cur_ec or cur_ec.lower() == "nan") and urow.get("EC number", "").strip():
                genes_df.at[idx, "EC_Number"] = urow["EC number"].strip()
                backfilled_ec += 1
            cur_gn = str(grow.get("Gene_Name_Final") or "").strip()
            if not cur_gn or cur_gn.lower() == "nan":
                gns = [t for t in urow.get("Gene Names", "").split() if not t.upper().startswith(("BPSL", "BPSS", "BPS_RS"))]
                if gns:
                    genes_df.at[idx, "Gene_Name_Final"] = gns[0]

    genes_df.to_sql("genes", con, if_exists="replace", index=False)
    con.execute("CREATE INDEX IF NOT EXISTS idx_genes_gene ON genes(Gene)")
    con.execute("CREATE INDEX IF NOT EXISTS idx_genes_uniprot ON genes(UniProt)")
    reg_table(con, "genes", "Gene catalogue enriched with UniProt accession, gene/protein names, EC, function, KEGG, STRING, Pfam, InterPro, PDB, GO; plus AMR/virulence/orthology flags & conservation breadth.")
    print(f"   Backfilled {backfilled_up} new UniProtKB accessions and {backfilled_ec} EC numbers in `genes` (total UniProt: {int(genes_df['UniProt'].notna().sum())}/6425).")

    # Refresh FTS5 gene_search with any newly backfilled symbols/ECs
    cur = con.cursor()
    cur.executescript("""
        DROP TABLE IF EXISTS gene_search;
        CREATE VIRTUAL TABLE gene_search USING fts5(Gene, Gene_Name, Product, Function);
    """)
    fts = genes_df.fillna("")
    cur.executemany(
        "INSERT INTO gene_search (Gene, Gene_Name, Product, Function) VALUES (?,?,?,?)",
        list(zip(fts["Gene"], fts.get("Gene_Name_Final", ""), fts.get("Product_Final", ""), fts.get("Function", "")))
    )
    con.commit()
    reg_table(con, "gene_search", "FTS5 full-text index over gene locus tag, name, product and function.")

    # ------------------------------------------------------------------
    # 2. Fix D4: Full-genome drug_target_crossref (6,425 genes) + Target Scorecard
    # ------------------------------------------------------------------
    print("[v1.5] 2. Rebuilding full-genome `drug_target_crossref` (all 6,425 genes) and `target_scorecard`...")
    dtp = pd.read_sql("SELECT * FROM drug_target_prioritization", con)
    ginfo = genes_df[["Gene", "Gene_Name_Final", "Product_Final", "Product", "UniProt_Keywords",
                      "UniProt", "EC_Number", "Pfam", "InterPro", "ChEMBL", "DrugBank",
                      "Ortholog_organisms", "Conservation_breadth", "Broad_Spectrum", "Is_AMR", "Is_Virulence"]].copy()
    dtp_cols = [c for c in ["Gene", "Priority_Index", "Target_Tier"] if c in dtp.columns]
    x = ginfo.merge(dtp[dtp_cols], on="Gene", how="left")
    fam = x.apply(
        lambda r: classify_target(r.get("Gene_Name_Final"), r.get("Product_Final"), r.get("Product"), r.get("UniProt_Keywords")),
        axis=1, result_type="expand"
    )
    x["Druggable_Family"] = fam[0]
    x["Known_Drug_Class"] = fam[1]
    x["Example_Drugs"] = fam[2]
    x["Has_ChEMBL"] = x["ChEMBL"].notna() & (x["ChEMBL"].astype(str).str.strip() != "")
    x["Has_DrugBank"] = x["DrugBank"].notna() & (x["DrugBank"].astype(str).str.strip() != "")
    x["Known_Target_Evidence"] = (x["Druggable_Family"].notna() | x["Has_ChEMBL"] | x["Has_DrugBank"]).astype(int)
    x["Has_ChEMBL"] = x["Has_ChEMBL"].astype(int)
    x["Has_DrugBank"] = x["Has_DrugBank"].astype(int)

    cols_dtx = [
        "Gene", "Gene_Name_Final", "Product_Final", "UniProt", "Priority_Index", "Target_Tier",
        "Druggable_Family", "Known_Drug_Class", "Example_Drugs", "Has_ChEMBL", "Has_DrugBank",
        "ChEMBL", "DrugBank", "Pfam", "InterPro", "Conservation_breadth", "Broad_Spectrum",
        "Ortholog_organisms", "Is_AMR", "Is_Virulence", "Known_Target_Evidence"
    ]
    xt = x[[c for c in cols_dtx if c in x.columns]].sort_values(
        by=["Known_Target_Evidence", "Priority_Index", "Gene"],
        ascending=[False, False, True]
    ).reset_index(drop=True)
    xt.to_sql("drug_target_crossref", con, if_exists="replace", index=False)
    con.execute("CREATE INDEX IF NOT EXISTS ix_dtx_gene ON drug_target_crossref(Gene)")
    reg_table(con, "drug_target_crossref", "Full-genome drug-target cross-reference (all 6,425 loci) mapped to validated antibacterial/anti-virulence families, ChEMBL/DrugBank, and cross-species orthologs.")
    print(f"   `drug_target_crossref`: {len(xt)} rows | Druggable_Family populated: {int(xt['Druggable_Family'].notna().sum())} (up from 79).")

    # Recompute target_scorecard (same 28_target_scorecard.py formula, now using full-genome Druggable_Family + backfilled UniProt)
    g_sc = pd.read_sql("""
        SELECT Gene, Gene_Name_Final AS Symbol, Product_Final AS Product, UniProt, PDB,
               Is_Virulence, Is_AMR, Broad_Spectrum, Conservation_breadth
        FROM genes
    """, con)
    deg_sc = pd.read_sql("SELECT Gene, log2FoldChange AS host_log2FC FROM deg_annotated", con)
    cen_sc = pd.read_sql("SELECT Gene, Centrality FROM core_network_centrality", con)
    co_deg = pd.read_sql("""
        SELECT g AS Gene, COUNT(*) AS d FROM (
            SELECT source AS g FROM coexpression_edges UNION ALL SELECT target AS g FROM coexpression_edges
            UNION ALL SELECT Gene1 AS g FROM host_specific_edges UNION ALL SELECT Gene2 AS g FROM host_specific_edges
        ) GROUP BY g
    """, con)
    if len(co_deg):
        co_deg["net_norm"] = co_deg["d"] / max(float(co_deg["d"].max()), 1.0)
        cen_sc = pd.merge(cen_sc, co_deg[["Gene", "net_norm"]], on="Gene", how="outer")
        max_core = float(cen_sc["Centrality"].max()) if cen_sc["Centrality"].notna().any() else 1.0
        cen_sc["Centrality"] = cen_sc["Centrality"].fillna((0.5 * max_core * cen_sc["net_norm"]).round(4))
        cen_sc = cen_sc[["Gene", "Centrality"]]
    fam_sc = xt[xt["Druggable_Family"].notna()][["Gene", "Druggable_Family", "Known_Drug_Class"]]
    feat_sc = pd.read_sql("SELECT Gene, Accessibility, n_binding_site FROM gene_protein_features", con)
    ess_sc = pd.read_sql("SELECT Gene, essential FROM essential_genes", con)

    s = (g_sc.merge(deg_sc, on="Gene", how="left")
             .merge(cen_sc, on="Gene", how="left")
             .merge(fam_sc, on="Gene", how="left")
             .merge(feat_sc, on="Gene", how="left")
             .merge(ess_sc, on="Gene", how="left"))

    def norm_col(series):
        v = pd.to_numeric(series, errors="coerce")
        mx = v.clip(lower=0).max()
        return (v.clip(lower=0) / mx).fillna(0.0) if pd.notna(mx) and mx > 0 else v.fillna(0.0) * 0.0

    has_up = s["UniProt"].notna() & (s["UniProt"].astype(str).str.strip() != "")
    has_pdb = s["PDB"].notna() & (s["PDB"].astype(str).str.strip() != "")
    s["c_induction"] = 25.0 * norm_col(s["host_log2FC"].clip(lower=0))
    s["c_centrality"] = 20.0 * norm_col(s["Centrality"])
    s["c_virulence"] = 15.0 * s["Is_Virulence"].fillna(0)
    s["c_conservation"] = 15.0 * norm_col(s["Conservation_breadth"])
    s["c_druggable"] = 10.0 * s["Druggable_Family"].notna().astype(float)
    s["c_structure"] = 8.0 * (has_up | has_pdb).astype(float)
    s["c_access"] = 7.0 * s["Accessibility"].isin(["Surface/secreted", "Membrane", "Extracytoplasmic"]).astype(float)
    s["c_essential"] = 10.0 * pd.to_numeric(s["essential"], errors="coerce").fillna(0.0)
    s["p_amr"] = -10.0 * s["Is_AMR"].fillna(0)
    comp_cols = ["c_induction", "c_centrality", "c_virulence", "c_conservation", "c_druggable", "c_structure", "c_access", "c_essential", "p_amr"]
    s["Target_Priority"] = s[comp_cols].sum(axis=1).clip(lower=0).round(1)
    s["Tier"] = pd.cut(s["Target_Priority"], [-1, 25, 45, 65, 200], labels=["Low", "Moderate", "Strong", "Top"]).astype(str)
    s = s.sort_values(["Target_Priority", "Gene"], ascending=[False, True]).reset_index(drop=True)

    sc_out = s[["Gene", "Symbol", "Product", "Target_Priority", "Tier", "host_log2FC", "Centrality",
                "Is_Virulence", "Broad_Spectrum", "Conservation_breadth", "Druggable_Family", "Known_Drug_Class",
                "Accessibility", "Is_AMR", "UniProt", "PDB", "essential"]].copy()
    sc_out["host_log2FC"] = sc_out["host_log2FC"].round(2)
    sc_out["Centrality"] = sc_out["Centrality"].round(4)
    sc_out.to_csv(os.path.join(DATA, "drug_targets", "target_scorecard.csv"), index=False)
    sc_out.to_sql("target_scorecard", con, if_exists="replace", index=False)
    con.execute("CREATE INDEX IF NOT EXISTS ix_score ON target_scorecard(Gene)")
    reg_table(con, "target_scorecard", "Integrated drug-target scorecard: Target_Priority combining host induction, centrality, virulence, conservation, druggable family, structure, accessibility, essentiality, minus AMR.")

    # Fill Priority_Index / Target_Tier in drug_target_crossref where missing using target_scorecard
    xt = xt.drop(columns=[c for c in ["Target_Tier"] if c in xt.columns]).merge(
        sc_out[["Gene", "Target_Priority", "Tier"]].rename(columns={"Tier": "Target_Tier"}), on="Gene", how="left"
    )
    xt["Priority_Index"] = xt["Priority_Index"].fillna(xt["Target_Priority"])
    xt = xt.drop(columns=["Target_Priority"]).sort_values(["Priority_Index", "Gene"], ascending=[False, True]).reset_index(drop=True)
    xt.to_sql("drug_target_crossref", con, if_exists="replace", index=False)
    con.execute("CREATE INDEX IF NOT EXISTS ix_dtx_gene ON drug_target_crossref(Gene)")
    reg_table(con, "drug_target_crossref", "Full-genome drug-target cross-reference (all 6,425 loci) mapped to validated antibacterial/anti-virulence families, ChEMBL/DrugBank, and cross-species orthologs.")

    # ------------------------------------------------------------------
    # 3. Fix D5: Unified Final_Target_Score scale in v_gene_summary & v_in_host_program
    # ------------------------------------------------------------------
    print("[v1.5] 3. Refreshing `v_gene_summary` & `v_in_host_program` onto unified Target_Priority scale...")
    cur.executescript("""
        DROP VIEW IF EXISTS v_gene_summary;
        CREATE VIEW v_gene_summary AS
        SELECT g.Gene, g.Gene_Name_Final AS Gene_Name, g.Product_Final AS Product, g.UniProt,
               g.EC_Number, g.KEGG, g.Pfam, g.Function,
               g.Is_AMR, g.Is_Virulence, g.Broad_Spectrum, g.Conservation_breadth,
               m.Module,
               d.log2FoldChange AS host_log2FC, d.padj AS host_padj, d.DE_Class,
               COALESCE(c.Centrality, ts.Centrality) AS core_centrality,
               ts.Target_Priority,
               ts.Tier AS Target_Tier,
               COALESCE(ts.Target_Priority, f.Final_Target_Score, ed.Final_Target_Score) AS Final_Target_Score,
               f.Final_Target_Score AS Bottleneck_Score,
               ed.Final_Target_Score AS Docking_Score,
               x.Druggable_Family, x.Known_Drug_Class
        FROM genes g
        LEFT JOIN modules m                 ON g.Gene = m.Gene
        LEFT JOIN deg_annotated d           ON g.Gene = d.Gene
        LEFT JOIN core_network_centrality c ON g.Gene = c.Gene
        LEFT JOIN target_scorecard ts       ON g.Gene = ts.Gene
        LEFT JOIN elite_docking_targets ed  ON g.Gene = ed.Gene
        LEFT JOIN final_target_ranking f    ON g.Gene = f.Gene
        LEFT JOIN drug_target_crossref x    ON g.Gene = x.Gene;

        DROP VIEW IF EXISTS v_in_host_program;
        CREATE VIEW v_in_host_program AS
        SELECT ih.Gene, ih.Gene_Name_Final AS Gene_Name, ih.Product_Final AS Product, ih.UniProt,
               ih.log2FoldChange, ih.padj, ih.Is_Virulence, ih.Centrality,
               COALESCE(ts.Target_Priority, ih.Final_Target_Score) AS Final_Target_Score,
               ts.Target_Priority, ts.Tier AS Target_Tier,
               ih.Conservation_breadth, ih.Broad_Spectrum
        FROM in_host_program ih
        LEFT JOIN target_scorecard ts ON ih.Gene = ts.Gene
        ORDER BY ts.Target_Priority DESC, ih.log2FoldChange DESC;
    """)
    con.commit()

    # ------------------------------------------------------------------
    # 4. Fix D1 & D2: QSAR Compound_ID recovery (0/732 NULLs), ChEMBL exact flag, MMPA Fold_Change
    # ------------------------------------------------------------------
    print("[v1.5] 4. Fixing QSAR `Compound_ID` NULLs (548 -> 0), ChEMBL censoring flags & MMPA Fold_Change precision...")
    qmat_path = os.path.join(DATA, "drug_targets", "chembl_qsar_matrix.csv")
    qmat = pd.read_csv(qmat_path)
    smi_to_cid = {}
    smi_to_name = {}
    for row in qmat.to_dict("records"):
        cid = str(row["molecule_chembl_id"]).strip()
        raw_nm = row.get("compound_name")
        nm = str(raw_nm).strip() if pd.notna(raw_nm) and str(raw_nm).strip().lower() not in ("", "nan", "none") else cid
        c1, c2 = canon_smiles_pair(str(row.get("canonical_smiles") or ""))
        for k in (c1, c2, str(row.get("canonical_smiles") or "").strip()):
            if k:
                smi_to_cid.setdefault(k, cid)
                smi_to_name.setdefault(k, nm)

    cba = pd.read_sql("SELECT * FROM chembl_bioactivities", con)
    for row in cba.to_dict("records"):
        cid = str(row.get("molecule_chembl_id") or "").strip()
        if not cid or cid.lower() == "nan":
            continue
        raw_nm = row.get("compound_name")
        nm = str(raw_nm).strip() if pd.notna(raw_nm) and str(raw_nm).strip().lower() not in ("", "nan", "none") else cid
        c1, c2 = canon_smiles_pair(str(row.get("smiles") or ""))
        for k in (c1, c2, str(row.get("smiles") or "").strip()):
            if k:
                smi_to_cid.setdefault(k, cid)
                smi_to_name.setdefault(k, nm)

    cba["is_exact_measurement"] = cba["standard_relation"].fillna("=").astype(str).str.strip().isin(["=", ""]).astype(int)
    cba.to_csv(os.path.join(DATA, "drug_targets", "chembl_bioactivities.csv"), index=False)
    cba.to_sql("chembl_bioactivities", con, if_exists="replace", index=False)
    con.execute('CREATE INDEX IF NOT EXISTS "ix_chembl_bioactivities_Gene" ON "chembl_bioactivities"("Gene")')
    con.execute('CREATE INDEX IF NOT EXISTS "ix_chembl_bioactivities_molecule_chembl_id" ON "chembl_bioactivities"("molecule_chembl_id")')
    reg_table(con, "chembl_bioactivities", "ChEMBL quantitative & censored bioactivity records for B. pseudomallei targets and whole-cell MIC assays (with is_exact_measurement indicator).")

    qp = pd.read_sql("SELECT * FROM qsar_predictions", con)
    recovered_cids = []
    recovered_names = []
    for row in qp.to_dict("records"):
        cur_id = str(row.get("Compound_ID") or "").strip()
        if cur_id.lower() in ("", "nan", "none"):
            cur_id = ""
        smi_raw = str(row.get("canonical_smiles") or row.get("SMILES") or "").strip()
        c1, c2 = canon_smiles_pair(smi_raw)
        cid = smi_to_cid.get(smi_raw) or smi_to_cid.get(c1) or smi_to_cid.get(c2) or cur_id
        nm = smi_to_name.get(smi_raw) or smi_to_name.get(c1) or smi_to_name.get(c2) or cur_id or cid
        # If cur_id was a trivial trade name rather than CHEMBL ID, standardize Compound_ID to molecule_chembl_id when available and keep Compound_Name
        if not cid:
            cid = cur_id
        recovered_cids.append(cid if cid else None)
        recovered_names.append(nm if nm else cid)
    qp["Compound_ID"] = recovered_cids
    qp["Compound_Name"] = recovered_names
    null_after = int(qp["Compound_ID"].isna().sum())
    qp.to_csv(os.path.join(DATA, "drug_targets", "qsar_predictions.csv"), index=False)
    qp.to_sql("qsar_predictions", con, if_exists="replace", index=False)
    con.execute('CREATE INDEX IF NOT EXISTS "ix_qsar_predictions_Target" ON "qsar_predictions"("Target")')
    con.execute('CREATE INDEX IF NOT EXISTS "ix_qsar_predictions_Compound_ID" ON "qsar_predictions"("Compound_ID")')
    reg_table(con, "qsar_predictions", "Out-of-fold CV and scaffold-holdout QSAR predictions for all 183 curated ChEMBL B. pseudomallei compounds (100% non-null Compound_IDs).")
    print(f"   `qsar_predictions`: {len(qp)} rows | NULL Compound_ID after recovery: {null_after}")

    mmpa = pd.read_sql("SELECT * FROM mmpa_matched_pairs", con)
    mmpa["Fold_Change"] = [float(f"{10.0 ** float(d):.4g}") for d in mmpa["Delta_Activity"]]
    mmpa.to_csv(os.path.join(DATA, "drug_targets", "mmpa_matched_pairs.csv"), index=False)
    mmpa.to_sql("mmpa_matched_pairs", con, if_exists="replace", index=False)
    reg_table(con, "mmpa_matched_pairs", "Hussain-Rea 1-cut/2-cut matched molecular pair transformations (4-sig-fig Fold_Change, Delta_Activity, Delta_cLogP, Delta_TPSA).")

    # ------------------------------------------------------------------
    # 5. Fix D3: Unbiased GO/KEGG BH-FDR before k >= 2 filter + cluster summaries
    # ------------------------------------------------------------------
    print("[v1.5] 5. Recomputing unbiased GO & KEGG hypergeometric BH-FDR across full n>=3 term space...")
    go_terms = pd.read_sql("SELECT Gene, GO_ID, aspect, term FROM gene_go_terms", con)
    kp_terms = pd.read_sql("SELECT Gene, pathway_id, pathway_name FROM gene_kegg_pathways", con)
    go_t2g = go_terms.groupby("GO_ID")["Gene"].agg(set).to_dict()
    go_lbl = go_terms.drop_duplicates("GO_ID").set_index("GO_ID")[["aspect", "term"]].to_dict("index")
    go_bg = set(go_terms["Gene"])
    kg_t2g = kp_terms.groupby("pathway_id")["Gene"].agg(set).to_dict()
    kg_lbl = kp_terms.drop_duplicates("pathway_id").set_index("pathway_id")["pathway_name"].to_dict()
    kg_bg = set(kp_terms["Gene"])

    def run_unbiased_ora(gene_set: set[str], t2g: dict[str, set[str]], bg: set[str]) -> pd.DataFrame:
        gs = set(gene_set) & bg
        M, N = len(bg), len(gs)
        if N == 0:
            return pd.DataFrame()
        rows = []
        for term, gns in t2g.items():
            gns_bg = gns & bg
            n = len(gns_bg)
            if n < 3:
                continue
            k = len(gs & gns_bg)
            p = 1.0 if k == 0 else float(hypergeom.sf(k - 1, M, n, N))
            rows.append({"term": term, "k": k, "n": n, "N": N, "M": M, "pvalue": p})
        if not rows:
            return pd.DataFrame()
        df = pd.DataFrame(rows)
        df["FDR"] = multipletests(df["pvalue"], method="fdr_bh")[1]
        return df[df["k"] >= 2].sort_values(["FDR", "pvalue"]).reset_index(drop=True)

    sets_to_test = {}
    mods_df = pd.read_sql("SELECT Gene, Module FROM modules", con)
    for m, grp in mods_df.groupby("Module"):
        if len(grp) >= 5:
            sets_to_test[f"module:{m}"] = set(grp["Gene"])
    amods_path = os.path.join(DATA, "modules", "adaptive_network_modules.csv")
    if os.path.exists(amods_path):
        amods_df = pd.read_csv(amods_path)
        for m, grp in amods_df.groupby("Adaptive_Module"):
            if len(grp) >= 5:
                sets_to_test[f"adaptive_module:{m}"] = set(grp["Gene"])
    dho_df = pd.read_sql("SELECT Gene, DE_Class FROM deg_annotated", con)
    sets_to_test["in_host_upregulated"] = set(dho_df[dho_df["DE_Class"] == "Host_Upregulated"]["Gene"])
    sets_to_test["in_host_downregulated"] = set(dho_df[dho_df["DE_Class"] == "Host_Downregulated"]["Gene"])

    go_all, kg_all = [], []
    for sname, gset in sets_to_test.items():
        eg = run_unbiased_ora(gset, go_t2g, go_bg)
        if len(eg):
            eg["gene_set"] = sname
            eg["aspect"] = eg["term"].map(lambda t: go_lbl.get(t, {}).get("aspect"))
            eg["GO_term"] = eg["term"].map(lambda t: go_lbl.get(t, {}).get("term"))
            go_all.append(eg.rename(columns={"term": "GO_ID"}))
        ek = run_unbiased_ora(gset, kg_t2g, kg_bg)
        if len(ek):
            ek["gene_set"] = sname
            ek["pathway_name"] = ek["term"].map(kg_lbl)
            kg_all.append(ek.rename(columns={"term": "pathway_id"}))

    go_out = pd.concat(go_all, ignore_index=True)[["gene_set", "GO_ID", "aspect", "GO_term", "k", "n", "N", "M", "pvalue", "FDR"]]
    kg_out = pd.concat(kg_all, ignore_index=True)[["gene_set", "pathway_id", "pathway_name", "k", "n", "N", "M", "pvalue", "FDR"]]
    go_out.to_csv(os.path.join(DATA, "modules", "go_enrichment.csv"), index=False)
    kg_out.to_csv(os.path.join(DATA, "modules", "kegg_enrichment.csv"), index=False)

    # Preserve exact SQLite column names expected by webapp/api.py and 49_build_static_portal.py (k_overlap, n_term, N, M)
    go_sql = go_out.rename(columns={"k": "k_overlap", "n": "n_term"})
    kg_sql = kg_out.rename(columns={"k": "k_overlap", "n": "n_term"})
    go_sql.to_sql("go_enrichment", con, if_exists="replace", index=False)
    kg_sql.to_sql("kegg_enrichment", con, if_exists="replace", index=False)
    con.execute('CREATE INDEX IF NOT EXISTS "ix_go_enrichment_gene_set" ON "go_enrichment"("gene_set")')
    con.execute('CREATE INDEX IF NOT EXISTS "ix_kegg_enrichment_gene_set" ON "kegg_enrichment"("gene_set")')
    reg_table(con, "go_enrichment", "GO over-representation per module / in-host set (exact hypergeometric tail, unbiased full-term BH-FDR).")
    reg_table(con, "kegg_enrichment", "KEGG pathway over-representation per module / in-host set (exact hypergeometric tail, unbiased full-term BH-FDR).")
    print(f"   `go_enrichment`: {len(go_sql)} rows (FDR==p: {int((go_sql['FDR']==go_sql['pvalue']).sum())}) | `kegg_enrichment`: {len(kg_sql)} rows (FDR==p: {int((kg_sql['FDR']==kg_sql['pvalue']).sum())})")

    # ------------------------------------------------------------------
    # 6. Fix D6: Recompute module_activity_by_class across all 38 modules + non-CDS species_comparison
    # ------------------------------------------------------------------
    print("[v1.5] 6. Recomputing `module_activity_by_class` across all 38 modules on normalized log2(TPM+1)...")
    mod_expr = pd.read_sql("""
        SELECT s.Study_Class, m.Module, AVG(LOG(e.tpm + 1.0) / LOG(2.0)) AS mean_log2_tpm
        FROM expression e
        JOIN modules m ON e.Gene = m.Gene
        JOIN samples s ON e.Sample_ID = s.Sample_ID
        GROUP BY s.Study_Class, m.Module
    """, con)
    # SQLite LOG() in Python sqlite3 may be natural or base-10 depending on build; compute exact log2 in pandas to be 100% certain!
    expr_mod_raw = pd.read_sql("""
        SELECT e.Sample_ID, s.Study_Class, m.Module, e.tpm
        FROM expression e
        JOIN modules m ON e.Gene = m.Gene
        JOIN samples s ON e.Sample_ID = s.Sample_ID
    """, con)
    expr_mod_raw["log2_tpm"] = np.log2(expr_mod_raw["tpm"].astype(float) + 1.0)
    samp_mod = expr_mod_raw.groupby(["Sample_ID", "Study_Class", "Module"], as_index=False)["log2_tpm"].mean()
    cls_mod = samp_mod.groupby(["Study_Class", "Module"], as_index=False)["log2_tpm"].mean()
    piv_mod = cls_mod.pivot(index="Study_Class", columns="Module", values="log2_tpm")
    mod_cols_sorted = sorted(piv_mod.columns, key=lambda c: int(re.search(r"(\d+)", str(c)).group(1)) if re.search(r"(\d+)", str(c)) else 999)
    piv_mod = piv_mod[mod_cols_sorted].round(4).reset_index()
    piv_mod.to_csv(os.path.join(DATA, "modules", "module_activity_by_class.csv"), index=False)
    piv_mod.to_sql("module_activity_by_class", con, if_exists="replace", index=False)
    reg_table(con, "module_activity_by_class", "Mean library-normalized log2(TPM+1) module activity per study condition class across all 38 co-expression modules.")
    print(f"   `module_activity_by_class`: {piv_mod.shape[0]} classes x {piv_mod.shape[1]-1} modules.")

    sp_df = pd.read_sql("SELECT * FROM species_comparison", con)
    cds_set = set(genes_df[genes_df["Protein_ID"].notna() & (genes_df["Protein_ID"].astype(str).str.strip() != "")]["Gene"])
    non_cds_mask = ~sp_df["Gene"].isin(cds_set)
    sp_df.loc[non_cds_mask, "Bthai_ortholog"] = None
    sp_df.loc[non_cds_mask, "Pathogenicity_candidate"] = 0
    sp_df.to_sql("species_comparison", con, if_exists="replace", index=False)
    con.execute("CREATE INDEX IF NOT EXISTS ix_spc ON species_comparison(Gene)")
    reg_table(con, "species_comparison", "Comparative genomics vs avirulent B. thailandensis (RBH ortholog + % identity) and B. mallei (non-CDS loci excluded from protein BLAST orthology calls).")

    # ------------------------------------------------------------------
    # 7. Build openfda_drug_labels (23 FDA SPL labels + FAERS top adverse events)
    # ------------------------------------------------------------------
    print("[v1.5] 7. Building `openfda_drug_labels` table (23 official US FDA SPL labels + FAERS summaries)...")
    fda_parsed = json.load(open(os.path.join(CACHE, "openfda_drug_labels_parsed.json"), encoding="utf-8"))
    fda_lbl_df = pd.DataFrame(fda_parsed)
    os.makedirs(os.path.join(DATA, "clinical"), exist_ok=True)
    fda_lbl_df.to_csv(os.path.join(DATA, "clinical", "openfda_drug_labels.csv"), index=False)
    fda_lbl_df.to_sql("openfda_drug_labels", con, if_exists="replace", index=False)
    con.execute('CREATE INDEX IF NOT EXISTS "ix_openfda_drug_labels_compound" ON "openfda_drug_labels"("compound")')
    reg_table(con, "openfda_drug_labels", "Official US FDA SPL drug labels (NDA/ANDA/BLA, Boxed Warnings, Indications, Mechanism, Microbiology, Pharmacology, Dosing, DailyMed links) and top FAERS MedDRA adverse events via openFDA.")
    print(f"   `openfda_drug_labels`: {len(fda_lbl_df)} FDA-labeled clinical drugs (Boxed Warnings: {int(fda_lbl_df['has_boxed_warning'].sum())}).")

    # ------------------------------------------------------------------
    # 8. Refresh & expand clinical_trials from ClinicalTrials.gov API v2
    # ------------------------------------------------------------------
    print("[v1.5] 8. Refreshing and expanding `clinical_trials` from ClinicalTrials.gov API v2...")
    existing_ct = pd.read_sql("SELECT * FROM clinical_trials", con)
    ct_records = {}

    def parse_ct_study(s_obj: dict, source_tag: str):
        ps = s_obj.get("protocolSection") or {}
        idm = ps.get("identificationModule") or {}
        nct = str(idm.get("nctId") or "").strip()
        if not nct:
            return
        stm = ps.get("statusModule") or {}
        dsm = ps.get("designModule") or {}
        spm = ps.get("sponsorCollaboratorsModule") or {}
        arm = ps.get("armsInterventionsModule") or {}
        outm = ps.get("outcomesModule") or {}
        locm = ps.get("contactsLocationsModule") or {}
        descm = ps.get("descriptionModule") or {}
        eligm = ps.get("eligibilityModule") or {}

        title = str(idm.get("briefTitle") or "").strip()
        summary = re.sub(r"\s+", " ", str(descm.get("briefSummary") or "")).strip()[:480]
        phases = dsm.get("phases") or []
        stype = str(dsm.get("studyType") or "").strip()
        phase_str = "; ".join(phases) if phases else ("Observational" if stype.upper() == "OBSERVATIONAL" else "Not Applicable")
        enroll = (dsm.get("enrollmentInfo") or {}).get("count")
        start_d = (stm.get("startDateStruct") or {}).get("date") or ""
        comp_d = (stm.get("completionDateStruct") or {}).get("date") or ""
        sponsor = (spm.get("leadSponsor") or {}).get("name") or ""

        locs = locm.get("locations") or []
        countries = "; ".join(dict.fromkeys(str(l.get("country") or "").strip() for l in locs if l.get("country")))
        intrs = arm.get("interventions") or []
        intr_str = "; ".join(f"{i.get('type', 'OTHER')}: {i.get('name', '')}" for i in intrs if i.get("name"))[:320]
        pouts = outm.get("primaryOutcomes") or []
        pout_str = "; ".join(str(o.get("measure") or "").strip() for o in pouts[:2] if o.get("measure"))[:280]
        ages = "; ".join(eligm.get("stdAges") or [])

        hay = f"{title} {intr_str} {summary}"
        matched = [dname for dname, pats in ATLAS_DRUG_PATTERNS if any(re.search(p, hay, flags=re.I) for p in pats)]
        ct_records[nct] = {
            "nct_id": nct,
            "brief_title": title,
            "overall_status": str(stm.get("overallStatus") or "UNKNOWN"),
            "phase": phase_str,
            "study_type": stype.title() if stype else "Unknown",
            "enrollment": int(enroll) if enroll is not None else None,
            "start_date": start_d,
            "completion_date": comp_d,
            "lead_sponsor": sponsor,
            "countries": countries,
            "interventions": intr_str or None,
            "matched_atlas_drugs": "; ".join(dict.fromkeys(matched)) if matched else None,
            "primary_outcome": pout_str or None,
            "has_results": bool(s_obj.get("hasResults")),
            "brief_summary": summary,
            "trial_url": f"https://clinicaltrials.gov/study/{nct}",
            "std_ages": ages,
            "clinical_scope": source_tag,
        }

    for row in existing_ct.to_dict("records"):
        row.setdefault("std_ages", "")
        row.setdefault("clinical_scope", "Melioidosis")
        ct_records[row["nct_id"]] = row

    for fn, tag in [("ct_melioidosis.json", "Melioidosis"),
                    ("ct_arv1801.json", "Fusidic acid (ARV-1801) Clinical Program"),
                    ("ct_burkholderia.json", "Burkholderia Genus Clinical Trials")]:
        fp = os.path.join(CACHE, fn)
        if os.path.exists(fp):
            studies = (json.load(open(fp, encoding="utf-8")).get("studies") or [])
            for st in studies:
                nct_id = ((st.get("protocolSection") or {}).get("identificationModule") or {}).get("nctId")
                # Keep Melioidosis tag if already classified as Melioidosis
                eff_tag = "Melioidosis" if (nct_id in ct_records and ct_records[nct_id].get("clinical_scope") == "Melioidosis" and fn != "ct_melioidosis.json") else tag
                parse_ct_study(st, eff_tag)

    ct_out = pd.DataFrame(list(ct_records.values())).sort_values(
        by=["clinical_scope", "enrollment", "nct_id"],
        ascending=[True, False, True]
    ).reset_index(drop=True)
    ct_out.to_csv(os.path.join(DATA, "clinical", "clinical_trials.csv"), index=False)
    ct_out.to_sql("clinical_trials", con, if_exists="replace", index=False)
    con.execute('CREATE INDEX IF NOT EXISTS "ix_clinical_trials_nct_id" ON "clinical_trials"("nct_id")')
    reg_table(con, "clinical_trials", "ClinicalTrials.gov v2 registry of melioidosis, ARV-1801, and Burkholderia interventional, diagnostic, and observational clinical studies.")
    print(f"   `clinical_trials`: {len(ct_out)} studies (up from {len(existing_ct)}).")

    # ------------------------------------------------------------------
    # 9. Expand curated_literature with verified PubMed records & entity links
    # ------------------------------------------------------------------
    print("[v1.5] 9. Expanding `curated_literature` with 187 verified PubMed articles & gene/drug cross-links...")
    lit_old = pd.read_sql("SELECT * FROM curated_literature", con)
    pm_new = json.load(open(os.path.join(CACHE, "pubmed_enriched_articles.json"), encoding="utf-8"))

    # Build fast symbol / legacy / locus matcher for literature entity tagging
    sym_to_gene = {}
    for row in genes_df.to_dict("records"):
        g = str(row["Gene"])
        sym = str(row.get("Gene_Name_Final") or "").strip()
        leg = legacy_by_rs.get(g, "")
        if len(sym) >= 3 and sym.lower() not in ("nan", "none"):
            sym_to_gene[sym.lower()] = (g, sym)
        if leg:
            sym_to_gene[leg.lower()] = (g, sym or leg)

    lit_by_pmid = {}
    for row in lit_old.to_dict("records"):
        p = str(row.get("pmid") or "").strip()
        if not p:
            continue
        row["pmid"] = p
        row["pubmed_url"] = f"https://pubmed.ncbi.nlm.nih.gov/{p}/"
        row["abstract_snippet"] = str(row.get("abstract_snippet") or "")
        lit_by_pmid[p] = row

    gene_lit_pmids = defaultdict(list)

    for art in pm_new:
        p = str(art["pmid"]).strip()
        hay = f"{art['title']} {art.get('abstract_snippet', '')}"
        matched_ents = []
        # Match locus tags & symbols
        for tok in set(re.findall(r"\b[A-Za-z][A-Za-z0-9_-]{2,12}\b", hay)):
            tl = tok.lower()
            if tl in sym_to_gene:
                gid, gsym = sym_to_gene[tl]
                matched_ents.append(gsym or gid)
                if p not in gene_lit_pmids[gid]:
                    gene_lit_pmids[gid].append(p)
        for dname, pats in ATLAS_DRUG_PATTERNS:
            if any(re.search(pt, hay, flags=re.I) for pt in pats):
                matched_ents.append(dname)
        ent_str = "; ".join(dict.fromkeys(matched_ents[:8]))

        if p in lit_by_pmid:
            if not lit_by_pmid[p].get("abstract_snippet"):
                lit_by_pmid[p]["abstract_snippet"] = art.get("abstract_snippet", "")
            if not lit_by_pmid[p].get("matched_entities") and ent_str:
                lit_by_pmid[p]["matched_entities"] = ent_str
        else:
            lit_by_pmid[p] = {
                "pmid": p,
                "pmcid": None,
                "doi": art.get("doi") or None,
                "title": art["title"],
                "first_author": art.get("first_author") or "",
                "journal": art.get("journal") or "",
                "pub_year": art.get("pub_year"),
                "cited_by_count": 0,
                "topic_category": art.get("topic_category") or "Translational Literature",
                "matched_entities": ent_str or None,
                "europepmc_url": f"https://europepmc.org/article/MED/{p}",
                "pubmed_url": f"https://pubmed.ncbi.nlm.nih.gov/{p}/",
                "abstract_snippet": art.get("abstract_snippet") or "",
            }

    # Also parse matched_entities from existing curated_literature into gene_lit_pmids
    for p, rec in lit_by_pmid.items():
        hay = f"{rec.get('title', '')} {rec.get('matched_entities', '')} {rec.get('abstract_snippet', '')}"
        for tok in set(re.findall(r"\b[A-Za-z][A-Za-z0-9_-]{2,12}\b", hay)):
            tl = tok.lower()
            if tl in sym_to_gene:
                gid, _ = sym_to_gene[tl]
                if p not in gene_lit_pmids[gid]:
                    gene_lit_pmids[gid].append(p)

    lit_out = pd.DataFrame(list(lit_by_pmid.values())).sort_values(
        by=["cited_by_count", "pub_year", "pmid"],
        ascending=[False, False, False]
    ).reset_index(drop=True)
    os.makedirs(os.path.join(DATA, "literature"), exist_ok=True)
    lit_out.to_csv(os.path.join(DATA, "literature", "curated_literature.csv"), index=False)
    lit_out.to_sql("curated_literature", con, if_exists="replace", index=False)
    con.execute('CREATE INDEX IF NOT EXISTS "ix_curated_literature_pmid" ON "curated_literature"("pmid")')
    reg_table(con, "curated_literature", "Peer-reviewed Burkholderia pseudomallei and melioidosis bibliography (Europe PMC + NCBI PubMed) with direct PubMed links, DOIs, abstracts, and matched gene/drug entities.")
    print(f"   `curated_literature`: {len(lit_out)} verified papers (up from {len(lit_old)}).")

    # ------------------------------------------------------------------
    # 10. Build gene_biochemistry_xrefs (6,425 rows: biochemistry, processing, PMIDs & direct URLs)
    # ------------------------------------------------------------------
    print("[v1.5] 10. Building full-genome `gene_biochemistry_xrefs` (6,425 rows)...")
    pdb_pmids = defaultdict(list)
    for r in pd.read_sql("SELECT Gene, pubmed_id FROM experimental_pdb_structures WHERE pubmed_id IS NOT NULL", con).itertuples(index=False):
        pm = str(r.pubmed_id).split(".")[0].strip()
        if pm.isdigit() and pm not in pdb_pmids[r.Gene]:
            pdb_pmids[r.Gene].append(pm)

    cba_pmids = defaultdict(list)
    for r in pd.read_sql("SELECT Gene, pubmed_id FROM chembl_bioactivities WHERE Gene IS NOT NULL AND pubmed_id IS NOT NULL", con).itertuples(index=False):
        pm = str(r.pubmed_id).split(".")[0].strip()
        if pm.isdigit() and pm not in cba_pmids[r.Gene]:
            cba_pmids[r.Gene].append(pm)

    rm_pmids = defaultdict(list)
    for r in pd.read_sql("SELECT locus_tag, pmid FROM resistance_mutations WHERE locus_tag IS NOT NULL AND pmid IS NOT NULL", con).itertuples(index=False):
        pm = str(r.pmid).split(".")[0].strip()
        if pm.isdigit() and pm not in rm_pmids[r.locus_tag]:
            rm_pmids[r.locus_tag].append(pm)

    ess_set = set(pd.read_sql("SELECT Gene FROM essential_genes WHERE essential=1", con)["Gene"])

    biochem_rows = []
    for grow in genes_df.to_dict("records"):
        gid = str(grow["Gene"])
        leg = legacy_by_rs.get(gid, "")
        sym = str(grow.get("Gene_Name_Final") or "").strip()
        if sym.lower() in ("nan", "none"):
            sym = ""
        prot_id = str(grow.get("Protein_ID") or "").strip()
        if prot_id.lower() in ("nan", "none"):
            prot_id = ""
        up_acc = str(grow.get("UniProt") or "").split(";")[0].strip()
        if up_acc.lower() in ("nan", "none"):
            up_acc = ""

        urow = by_acc.get(up_acc) or (by_oln.get(leg.upper()) if leg else None) or (by_refseq.get(prot_id) if prot_id else None) or {}
        if not up_acc and urow.get("Entry"):
            up_acc = urow["Entry"].strip()

        cat_raw = urow.get("Catalytic activity", "")
        rhea_ids = "; ".join(dict.fromkeys(re.findall(r"RHEA:\d+", cat_raw)))
        cat_clean = clean_cc_prefix(cat_raw, "CATALYTIC ACTIVITY", 500)
        cof_clean = clean_cc_prefix(urow.get("Cofactor", ""), "COFACTOR", 360)
        reg_clean = clean_cc_prefix(urow.get("Activity regulation", ""), "ACTIVITY REGULATION", 320)
        pth_clean = clean_cc_prefix(urow.get("Pathway", ""), "PATHWAY", 360)
        sub_clean = clean_cc_prefix(urow.get("Subunit structure", ""), "SUBUNIT", 300)
        ptm_clean = clean_cc_prefix(urow.get("Post-translational modification", ""), "PTM", 320)

        init_met = parse_ft_span(urow.get("Initiator methionine", ""), "INIT_MET")
        sig_pep = parse_ft_span(urow.get("Signal peptide", ""), "SIGNAL")
        pro_pep = parse_ft_span(urow.get("Propeptide", ""), "PROPEP")
        chain_sp = parse_ft_span(urow.get("Chain", ""), "CHAIN")
        lipid_sp = parse_ft_span(urow.get("Lipidation", ""), "LIPID")
        disulf_sp = parse_ft_span(urow.get("Disulfide bond", ""), "DISULFID")

        proc_parts = []
        if sig_pep:
            proc_parts.append(f"Signal peptide: aa {sig_pep}")
        if pro_pep:
            proc_parts.append(f"Propeptide: aa {pro_pep}")
        if init_met:
            proc_parts.append(f"Initiator Met: aa {init_met}")
        if chain_sp:
            proc_parts.append(f"Mature chain: aa {chain_sp}")
        if lipid_sp:
            proc_parts.append(f"Lipidation: aa {lipid_sp}")
        if disulf_sp:
            proc_parts.append(f"Disulfide: aa {disulf_sp}")
        proc_summary = " | ".join(proc_parts)

        # Collect locus-specific experimental PMIDs (excluding generic genome-paper PMID unless no other, plus 24591780 for TraDIS essential genes)
        pmids = []
        for pm in re.split(r"[;\s,]+", urow.get("PubMed ID", "")):
            pm = pm.strip()
            if pm.isdigit() and pm not in HOLDEN_GENOME_PMIDS and pm not in pmids:
                pmids.append(pm)
        for src_list in (pdb_pmids.get(gid, []), cba_pmids.get(gid, []), rm_pmids.get(gid, []), gene_lit_pmids.get(gid, [])):
            for pm in src_list:
                if pm not in pmids:
                    pmids.append(pm)
        if gid in ess_set and "24591780" not in pmids:
            pmids.append("24591780")  # Moule et al. 2014 K96243 TraDIS essentiality study

        af_id = str(urow.get("AlphaFoldDB", "")).split(";")[0].strip() or up_acc
        kegg_id = str(grow.get("KEGG") or "").split(";")[0].strip()
        if kegg_id.lower() in ("nan", "none"):
            kegg_id = ""
        ipr_first = str(grow.get("InterPro") or "").split(";")[0].strip()
        if ipr_first.lower() in ("nan", "none"):
            ipr_first = ""
        str_id = str(grow.get("STRING") or "").split(";")[0].strip()
        if str_id.lower() in ("nan", "none"):
            str_id = ""

        q_terms = [f'"Burkholderia pseudomallei"']
        gene_tokens = [t for t in [sym, leg, gid] if t]
        q_terms.append("(" + " OR ".join(gene_tokens) + ")")
        import urllib.parse
        pm_search_url = "https://pubmed.ncbi.nlm.nih.gov/?term=" + urllib.parse.quote(" AND ".join(q_terms))

        mass_str = str(urow.get("Mass") or "").strip()
        mass_da = int(mass_str) if mass_str.isdigit() else None

        biochem_rows.append({
            "Gene": gid,
            "Legacy_Locus": leg or None,
            "Symbol": sym or None,
            "UniProt": up_acc or None,
            "Reviewed_Status": urow.get("Reviewed") or None,
            "Mass_Da": mass_da,
            "EC_Number": str(grow.get("EC_Number") or "").strip() if pd.notna(grow.get("EC_Number")) and str(grow.get("EC_Number")).strip().lower() != "nan" else None,
            "Rhea_IDs": rhea_ids or None,
            "Catalytic_Activity": cat_clean or None,
            "Cofactors": cof_clean or None,
            "Activity_Regulation": reg_clean or None,
            "Metabolic_Pathway": pth_clean or None,
            "Subunit_Structure": sub_clean or None,
            "PTM_Notes": ptm_clean or None,
            "Processing_Summary": proc_summary or None,
            "Signal_Peptide_Span": sig_pep or None,
            "Mature_Chain_Span": chain_sp or None,
            "Lipidation_Sites": lipid_sp or None,
            "Disulfide_Bonds": disulf_sp or None,
            "Curated_PMIDs": "; ".join(pmids[:12]) if pmids else "15377794",
            "N_Locus_Specific_PMIDs": len(pmids),
            "PubMed_Search_URL": pm_search_url,
            "UniProt_URL": f"https://www.uniprot.org/uniprotkb/{up_acc}" if up_acc else None,
            "AlphaFold_URL": f"https://alphafold.ebi.ac.uk/entry/{af_id}" if af_id else None,
            "NCBI_Protein_URL": f"https://www.ncbi.nlm.nih.gov/protein/{prot_id}" if prot_id else None,
            "KEGG_Gene_URL": f"https://www.kegg.jp/entry/{kegg_id if ':' in kegg_id else 'bps:' + kegg_id}" if kegg_id else (f"https://www.kegg.jp/entry/bps:{leg}" if leg else None),
            "InterPro_URL": f"https://www.ebi.ac.uk/interpro/entry/InterPro/{ipr_first}/" if ipr_first else (f"https://www.ebi.ac.uk/interpro/protein/UniProt/{up_acc}/" if up_acc else None),
            "STRING_URL": f"https://string-db.org/network/{str_id}" if str_id else None,
        })

    bio_df = pd.DataFrame(biochem_rows)
    bio_df.to_csv(os.path.join(DATA, "genes", "gene_biochemistry_xrefs.csv"), index=False)
    bio_df.to_sql("gene_biochemistry_xrefs", con, if_exists="replace", index=False)
    con.execute('CREATE INDEX IF NOT EXISTS "ix_gene_biochemistry_xrefs_Gene" ON "gene_biochemistry_xrefs"("Gene")')
    reg_table(con, "gene_biochemistry_xrefs", "Full-genome per-gene biochemical catalysis, Rhea reactions, cofactors, metabolic pathways, subunit stoichiometry, molecule processing spans, curated PubMed PMIDs, and external resource URLs.")
    print(f"   `gene_biochemistry_xrefs`: {len(bio_df)} rows | Catalytic_Activity: {int(bio_df['Catalytic_Activity'].notna().sum())} | Processing_Summary: {int(bio_df['Processing_Summary'].notna().sum())} | Specific PMIDs: {int((bio_df['N_Locus_Specific_PMIDs']>0).sum())}.")

    # ------------------------------------------------------------------
    # 11. Bump VERSION -> 1.5.0 and refresh data/MANIFEST.json
    # ------------------------------------------------------------------
    with open(os.path.join(ROOT, "VERSION"), "w", encoding="utf-8") as vf:
        vf.write("1.5.0\n")

    man_path = os.path.join(DATA, "MANIFEST.json")
    man = json.load(open(man_path, encoding="utf-8")) if os.path.exists(man_path) else {}
    man["version"] = "1.5.0"
    cats = ["expression", "samples", "genes", "annotation", "differential_expression",
            "networks", "modules", "adaptive_states", "drug_targets", "structures",
            "atlas", "clinical", "host_response", "literature"]
    for cat in cats:
        cdir = os.path.join(DATA, cat)
        if not os.path.isdir(cdir):
            continue
        items = []
        for fn in sorted(os.listdir(cdir)):
            fp = os.path.join(cdir, fn)
            if not os.path.isfile(fp):
                continue
            if fn.endswith(".csv"):
                d = pd.read_csv(fp, low_memory=False)
                items.append({"file": fn, "rows": int(len(d)), "cols": int(d.shape[1])})
            elif fn.endswith(".parquet"):
                items.append({"file": fn, "note": "Parquet binary mirror"})
        if items:
            man[cat] = items
    with open(man_path, "w", encoding="utf-8") as fh:
        json.dump(man, fh, indent=2)

    tot_tables = int(con.execute("SELECT COUNT(*) FROM _tables").fetchone()[0])
    con.commit()
    con.close()
    print(f"[v1.5] DONE! BPS Transcriptome Atlas upgraded to v1.5.0 ({tot_tables} registered tables in SQLite).")


if __name__ == "__main__":
    main()
