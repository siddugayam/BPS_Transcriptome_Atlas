#!/usr/bin/env python3
"""
30_essentiality.py — Experimental B. pseudomallei K96243 gene essentiality layer
derived from Moule et al. (2014) mBio (PMC3950516, Table S1; 505 loci), mapped
to RefSeq BPS_RS* locus tags via legacy_locus_map.csv, KEGG, STRING, and UniProt,
with the prior conserved-housekeeping heuristic retained in `essential_in_silico`.

Output: essential_genes table + data/genes/essential_genes.csv
"""
import os
import re
import sqlite3
import pandas as pd

PKG = os.getcwd() if os.path.exists("database/bps_transcriptome.db") else os.path.join(os.getcwd(), "BPS_Transcriptome_Atlas")
DB = os.path.join(PKG, "database", "bps_transcriptome.db")
GENES_DIR = os.path.join(PKG, "data", "genes")
ESS_LOCI_CSV = os.path.join(GENES_DIR, "pmc3950516_essential_loci.csv")
LEGACY_MAP_CSV = os.path.join(GENES_DIR, "legacy_locus_map.csv")
UNIPROT_TSV = os.path.join(GENES_DIR, "uniprot_raw.tsv")


def build_legacy_to_gene_map(g: pd.DataFrame) -> dict:
    old_to_gene = {}
    if os.path.exists(LEGACY_MAP_CSV):
        lm = pd.read_csv(LEGACY_MAP_CSV)
        for _, r in lm.iterrows():
            olt = str(r["old_locus_tag"]).strip().upper()
            if olt and olt not in old_to_gene:
                old_to_gene[olt] = str(r["Gene"]).strip()

    for _, r in g.iterrows():
        gene = str(r["Gene"]).strip()
        for col in ("KEGG", "STRING"):
            val = str(r.get(col) or "")
            for m in re.findall(r"\b(BPS[LS]\d{4}[A-Za-z]?)\b", val, re.I):
                old_to_gene.setdefault(m.upper(), gene)

    if os.path.exists(UNIPROT_TSV):
        u = pd.read_csv(UNIPROT_TSV, sep="\t", usecols=["Entry", "Gene Names", "KEGG", "STRING"], low_memory=False)
        up_to_gene = {}
        for _, r in g[g["UniProt"].notna()].iterrows():
            for acc in str(r["UniProt"]).split(";"):
                acc = acc.strip()
                if acc:
                    up_to_gene.setdefault(acc, str(r["Gene"]).strip())
        for _, r in u.iterrows():
            gene = up_to_gene.get(str(r["Entry"]).strip())
            if not gene:
                continue
            blob = f"{r.get('Gene Names', '')} {r.get('KEGG', '')} {r.get('STRING', '')}"
            for m in re.findall(r"\b(BPS[LS]\d{4}[A-Za-z]?)\b", blob, re.I):
                old_to_gene.setdefault(m.upper(), gene)
    return old_to_gene


def main() -> None:
    con = sqlite3.connect(DB)
    g = pd.read_sql(
        "SELECT Gene, Gene_Name_Final, Product_Final, UniProt, KEGG, STRING, Broad_Spectrum, Conservation_breadth FROM genes",
        con,
    )
    kegg = pd.read_sql("SELECT Gene, pathway_name FROM gene_kegg_pathways", con).groupby("Gene").pathway_name.agg(set).to_dict()

    # In-silico conserved housekeeping reference flag
    HOUSEKEEPING_KEGG = {
        "Ribosome", "DNA replication", "RNA polymerase", "Aminoacyl-tRNA biosynthesis",
        "Pyrimidine metabolism", "Purine metabolism", "Mismatch repair",
        "Homologous recombination", "Peptidoglycan biosynthesis", "Fatty acid biosynthesis",
    }
    HOUSEKEEPING_PROD = (
        r"ribosomal (protein|RNA)|tRNA (ligase|synthetase)|aminoacyl-tRNA|DNA (polymerase|gyrase|"
        r"primase|ligase|topoisomerase)|RNA polymerase|cell division protein|Fts[A-Z]|"
        r"elongation factor|translation initiation|chaperonin|GroEL|DnaK|signal recognition|"
        r"ATP synthase|rRNA"
    )
    g["hk_kegg"] = g.Gene.map(lambda x: bool(kegg.get(x, set()) & HOUSEKEEPING_KEGG))
    g["hk_prod"] = g.Product_Final.fillna("").str.contains(HOUSEKEEPING_PROD, case=False, regex=True)
    g["essential_in_silico"] = ((g.Broad_Spectrum == 1) & (g.hk_kegg | g.hk_prod)).astype(int)

    # Experimental K96243 essentiality from Moule et al. (2014) PMC3950516
    old_to_gene = build_legacy_to_gene_map(g)
    gene_to_old = {}
    for olt, gene in old_to_gene.items():
        gene_to_old.setdefault(gene, olt)

    # Unique gene-symbol fallback for any unmapped locus
    sym_counts = g["Gene_Name_Final"].dropna().astype(str).str.strip().str.lower().value_counts()
    unique_syms = set(sym_counts[sym_counts == 1].index)
    sym_to_gene = {
        str(r["Gene_Name_Final"]).strip().lower(): str(r["Gene"]).strip()
        for _, r in g[g["Gene_Name_Final"].notna()].iterrows()
        if str(r["Gene_Name_Final"]).strip().lower() in unique_syms
    }

    ess_df = pd.read_csv(ESS_LOCI_CSV)
    exp_genes = {}
    unmapped = []
    for _, r in ess_df.iterrows():
        olt = str(r["old_locus_tag"]).strip().upper()
        sym = str(r.get("reported_symbol") or "").strip().lower()
        gene = old_to_gene.get(olt)
        if not gene and sym in sym_to_gene:
            gene = sym_to_gene[sym]
        if gene:
            exp_genes.setdefault(gene, olt)
        else:
            unmapped.append(olt)

    g["essential_experimental"] = g["Gene"].map(lambda x: 1 if x in exp_genes else 0)
    g["essential"] = g["essential_experimental"]
    g["old_locus_tag"] = g["Gene"].map(lambda x: exp_genes.get(x) or gene_to_old.get(x, ""))

    def make_evidence(r):
        if r["essential_experimental"] == 1 and r["essential_in_silico"] == 1:
            return "experimental (Moule et al. 2014, PMC3950516) + conserved housekeeping"
        if r["essential_experimental"] == 1:
            return "experimental (Moule et al. 2014, PMC3950516)"
        if r["essential_in_silico"] == 1:
            return "in-silico proxy only (not essential in PMC3950516)"
        return ""

    g["evidence"] = g.apply(make_evidence, axis=1)
    out = g[["Gene", "essential", "evidence", "essential_experimental", "essential_in_silico", "old_locus_tag"]].copy()
    out.to_csv(os.path.join(GENES_DIR, "essential_genes.csv"), index=False)
    out.to_sql("essential_genes", con, if_exists="replace", index=False)
    con.execute("CREATE INDEX IF NOT EXISTS ix_ess ON essential_genes(Gene)")

    reg = pd.read_sql("SELECT * FROM _tables", con)
    reg = reg[reg.table_name != "essential_genes"]
    reg = pd.concat([reg, pd.DataFrame([{
        "table_name": "essential_genes",
        "n_rows": len(out),
        "n_cols": out.shape[1],
        "description": "Experimental B. pseudomallei K96243 essentiality (Moule et al. 2014, mBio PMC3950516 Table S1) mapped to BPS_RS* locus tags, with in-silico conserved-housekeeping reference.",
    }])], ignore_index=True)
    reg.to_sql("_tables", con, if_exists="replace", index=False)
    con.commit()
    con.close()
    print(
        f"DONE. experimental essential={int(out.essential.sum())}/{len(ess_df)} "
        f"(unmapped={len(unmapped)}) | in_silico={int(out.essential_in_silico.sum())}"
    )


if __name__ == "__main__":
    main()
