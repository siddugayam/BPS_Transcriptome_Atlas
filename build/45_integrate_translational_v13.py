#!/usr/bin/env python3
"""45_integrate_translational_v13.py — Integrate all 13 translational, structural,
chemical, PPI, host-directed therapy, clinical-trial, and literature layers into
database/bps_transcriptome.db, enrich genes.PDB & target_scorecard.PDB from the
333 experimental RCSB PDB structures, update data/MANIFEST.json, and register all
tables in _tables.
"""
import json
import os
import sqlite3
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DB = os.path.join(ROOT, "database", "bps_transcriptome.db")
DATA = os.path.join(ROOT, "data")

NEW_TABLES = [
    ("clinical_trials", "clinical/clinical_trials.csv",
     ["nct_id", "overall_status"],
     "ClinicalTrials.gov registered melioidosis & B. pseudomallei clinical studies (NCT ID, phase, status, enrollment, regimens, endpoints)."),
    ("drug_fda_pharmacology", "clinical/drug_fda_pharmacology.csv",
     ["compound", "atlas_drug"],
     "PubChem PUG-View FDA clinical pharmacology, indications, mechanism of action, pharmacodynamics, trade names & GHS safety for 27 compounds."),
    ("chembl_drugs_and_warnings", "drug_targets/chembl_drugs_and_warnings.csv",
     ["compound", "chembl_id"],
     "ChEMBL drug profiles (max clinical phase, approval year, oral/parenteral route, ATC codes, US black-box & regulatory safety warnings)."),
    ("chembl_bioactivities", "drug_targets/chembl_bioactivities.csv",
     ["Gene", "molecule_chembl_id", "standard_type"],
     "ChEMBL experimental B. pseudomallei bioactivities: 578 whole-cell MIC/MIC90 records + 269 single-protein IC50/Ki/Kd enzyme records."),
    ("medchem_descriptors", "drug_targets/medchem_descriptors.csv",
     ["compound", "chembl_id"],
     "RDKit 13 canonical descriptors, Pfizer CNS MPO (neuro-melioidosis BBB), SA_Score, PAINS/Brenk alerts, pH 7.4 charge & Gram-negative eNTRY porin flags."),
    ("experimental_pdb_structures", "structures/experimental_pdb_structures.csv",
     ["pdb_id", "Gene", "uniprot_acc"],
     "All 333 experimental RCSB PDB structures (X-ray, NMR, cryo-EM) of B. pseudomallei proteins mapped to 122 K96243 genes with bound ligands & resolution."),
    ("interpro_target_domains", "structures/interpro_target_domains.csv",
     ["Gene", "uniprot_acc", "accession"],
     "Residue-level InterPro & deep-learning InterPro-N domain, family, superfamily, and catalytic site intervals across 40 prioritized targets."),
    ("alphafold_pae_domains", "structures/alphafold_pae_domains.csv",
     ["Gene", "uniprot_acc"],
     "AlphaFold DB v6 pLDDT confidence, disorder assessment, and Predicted Aligned Error (PAE) rigid-domain boundaries for flagship targets."),
    ("foldseek_structural_homologs", "structures/foldseek_structural_homologs.csv",
     ["Gene", "database"],
     "Foldseek 3D structural homology alignments against PDB100, CATH50, and AFDB-SwissProt resolving dark-matter virulence folds and off-target homologs."),
    ("string_ppi_edges", "networks/string_ppi_edges.csv",
     ["Gene_A", "Gene_B"],
     "STRING (taxon 272560) physical & functional protein-protein interaction edges across 222 prioritized targets cross-checked against RNA-seq co-expression & operons."),
    ("host_reactome_pathways", "host_response/host_reactome_pathways.csv",
     ["stId"],
     "Human-projected Reactome immune & cellular pathways significantly enriched (FDR <= 0.05) among top expressed infected-host dual-RNA-seq genes."),
    ("host_directed_targets", "host_response/host_directed_targets.csv",
     ["mouse_symbol", "human_symbol", "human_ensembl_id"],
     "Open Targets + Human Protein Atlas Host-Directed Therapy (HDT) scorecard: druggability, clinical drugs (IL-1B, COX-2, MMP8, NLRP3, TLR2/4) & immune localization."),
    ("curated_literature", "literature/curated_literature.csv",
     ["pmid", "topic_category"],
     "90 deduplicated open-access Europe PMC / PubMed translational papers spanning melioidosis clinical trials, transcriptomics, drug discovery, and host immunity."),
]


def main() -> None:
    con = sqlite3.connect(DB)
    reg = pd.read_sql("SELECT * FROM _tables", con)
    new_names = {t[0] for t in NEW_TABLES}
    reg = reg[~reg["table_name"].isin(new_names)].copy()

    added_rows = []
    for tname, rel_csv, idx_cols, desc in NEW_TABLES:
        cpath = os.path.join(DATA, rel_csv)
        df = pd.read_csv(cpath)
        df.to_sql(tname, con, if_exists="replace", index=False)
        for col in idx_cols:
            if col in df.columns:
                con.execute(f'CREATE INDEX IF NOT EXISTS "ix_{tname}_{col}" ON "{tname}"("{col}")')
        added_rows.append({
            "table_name": tname,
            "n_rows": len(df),
            "n_cols": df.shape[1],
            "description": desc,
        })
        print(f"Loaded {tname:30s}: {len(df):>5} rows x {df.shape[1]:<2} cols")

    # Backfill genes.PDB and target_scorecard.PDB with all 122 K96243 genes from experimental_pdb_structures
    pdb_df = pd.read_csv(os.path.join(DATA, "structures/experimental_pdb_structures.csv"))
    pdb_map = (
        pdb_df[pdb_df["Gene"].notna()]
        .groupby("Gene")["pdb_id"]
        .apply(lambda s: ";".join(dict.fromkeys(str(x).strip() for x in s if pd.notna(x))))
        .to_dict()
    )

    genes_df = pd.read_sql("SELECT * FROM genes", con)
    def merge_pdbs(row):
        existing = [p.strip() for p in str(row["PDB"] or "").replace(",", ";").split(";") if p.strip() and p.strip() != "None"]
        extra = [p.strip() for p in pdb_map.get(row["Gene"], "").split(";") if p.strip()]
        merged = list(dict.fromkeys(existing + extra))
        return ";".join(merged) + ";" if merged else None

    genes_df["PDB"] = genes_df.apply(merge_pdbs, axis=1)
    genes_df.to_sql("genes", con, if_exists="replace", index=False)
    con.execute("CREATE INDEX IF NOT EXISTS ix_genes_gene ON genes(Gene)")
    con.execute("CREATE INDEX IF NOT EXISTS ix_genes_sym ON genes(Gene_Name_Final)")

    ts_df = pd.read_sql("SELECT * FROM target_scorecard", con)
    g_pdb = dict(zip(genes_df["Gene"], genes_df["PDB"]))
    ts_df["PDB"] = ts_df["Gene"].map(g_pdb)
    ts_df.to_sql("target_scorecard", con, if_exists="replace", index=False)
    con.execute("CREATE INDEX IF NOT EXISTS ix_ts_gene ON target_scorecard(Gene)")

    # Fix Q63P43 (tssM, 1302 AA > 1280 AA TrEMBL cutoff) in alphafold_inventory if present
    af_inv = pd.read_sql("SELECT * FROM alphafold_inventory", con)
    for col in af_inv.columns:
        if "url" in col.lower() or "alphafold" in col.lower():
            af_inv.loc[af_inv["Gene"] == "BPS_RS19130", col] = None
    af_inv.to_sql("alphafold_inventory", con, if_exists="replace", index=False)

    # Refresh _tables registry
    reg = pd.concat([reg, pd.DataFrame(added_rows)], ignore_index=True).sort_values("table_name")
    reg.to_sql("_tables", con, if_exists="replace", index=False)
    con.commit()

    n_pdb_genes = int(genes_df["PDB"].notna().sum())
    print(f"Updated genes.PDB coverage -> {n_pdb_genes} K96243 genes with experimental PDB structures.")
    print(f"Total registered tables in _tables: {len(reg)}")

    # Update data/MANIFEST.json across all themed subdirectories
    man_path = os.path.join(DATA, "MANIFEST.json")
    man = json.load(open(man_path)) if os.path.exists(man_path) else {}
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
    with open(man_path, "w") as fh:
        json.dump(man, fh, indent=2)
    print("Updated data/MANIFEST.json")
    con.close()


if __name__ == "__main__":
    main()
