#!/usr/bin/env python3
"""
10_integrate.py — fold every enrichment layer into the SQLite database:
  * replace `genes` with the UniProt/EC/GO/Pfam-enriched catalogue + AMR/virulence/
    orthology flags
  * gene_go_terms, gene_kegg_pathways, go_enrichment, kegg_enrichment tables
  * drug_target_crossref : known-drug-target family + cross-species evidence
  * pathogen-in-host layer: in_host_program table + v_in_host_program view
  * FTS5 full-text search over gene name/product/function
  * refreshed v_gene_summary view and _tables registry

Run after 02 (DB), 07 (enrichment), 08 (homology), 09 (pathways).
"""
import os, re, sqlite3
import pandas as pd

PKG = os.getcwd() if os.path.exists("database/bps_transcriptome.db") else os.path.join(os.getcwd(), "BPS_Transcriptome_Atlas")
DATA = os.path.join(PKG, "data")
DB = os.path.join(PKG, "database", "bps_transcriptome.db")
con = sqlite3.connect(DB)

def D(*p): return os.path.join(DATA, *p)
def reg(table, desc):
    r = pd.read_sql("SELECT * FROM _tables", con)
    n = pd.read_sql(f'SELECT COUNT(*) c FROM "{table}"', con).c[0]
    cols = pd.read_sql(f'PRAGMA table_info("{table}")', con).shape[0]
    r = r[r.table_name != table]
    r = pd.concat([r, pd.DataFrame([{"table_name": table, "n_rows": n, "n_cols": cols, "description": desc}])],
                  ignore_index=True)
    r.to_sql("_tables", con, if_exists="replace", index=False)

# ============================================================ enriched genes
enr = pd.read_csv(D("genes", "gene_annotation_enriched.csv"))
hom = pd.read_csv(D("annotation", "homology_flags.csv"))
keep_hom = ["Gene", "AMR_hit", "Virulence_hit", "Ortholog_organisms",
            "Conservation_breadth", "Is_AMR", "Is_Virulence", "Broad_Spectrum"]
hom = hom[[c for c in keep_hom if c in hom.columns]]
genes = enr.merge(hom, on="Gene", how="left")
for b in ["Is_AMR", "Is_Virulence", "Broad_Spectrum"]:
    if b in genes: genes[b] = genes[b].fillna(False).astype(int)
genes["Conservation_breadth"] = genes.get("Conservation_breadth", pd.Series(0, index=genes.index)).fillna(0).astype(int)
genes.to_sql("genes", con, if_exists="replace", index=False)
con.execute('CREATE INDEX IF NOT EXISTS idx_genes_gene ON genes(Gene)')
con.execute('CREATE INDEX IF NOT EXISTS idx_genes_uniprot ON genes(UniProt)')
reg("genes", "Gene catalogue enriched with UniProt accession, gene/protein names, EC, function, "
    "KEGG, STRING, Pfam, InterPro, PDB, GO; plus AMR/virulence/orthology flags & conservation breadth.")
print(f"genes enriched: {len(genes)} (UniProt {genes.UniProt.notna().sum()}, AMR {int(genes.get('Is_AMR',0).sum())}, "
      f"virulence {int(genes.get('Is_Virulence',0).sum())}, broad-spectrum {int(genes.get('Broad_Spectrum',0).sum())})")

# ============================================================ annotation tables
for path, table, desc, idx in [
    (D("genes", "gene_go_terms.csv"), "gene_go_terms", "Gene Ontology terms per gene (BP/MF/CC).", ["Gene", "GO_ID"]),
    (D("modules", "gene_kegg_pathways.csv"), "gene_kegg_pathways", "KEGG pathway membership per gene.", ["Gene", "pathway_id"]),
    (D("modules", "go_enrichment.csv"), "go_enrichment", "GO over-representation per module / in-host set (hypergeometric, BH-FDR).", ["gene_set"]),
    (D("modules", "kegg_enrichment.csv"), "kegg_enrichment", "KEGG pathway over-representation per module / in-host set.", ["gene_set"]),
    (D("annotation", "ortholog_hits.tsv"), "ortholog_hits", "Best blastp ortholog of each gene in 5 key pathogens.", ["Gene"]),
]:
    if os.path.exists(path):
        df = pd.read_csv(path, sep="\t" if path.endswith(".tsv") else ",")
        if table in ("go_enrichment", "kegg_enrichment"):
            # SQLite column names are case-insensitive: n vs N collide -> rename
            df = df.rename(columns={"k": "k_overlap", "n": "n_term",
                                    "N": "n_set", "M": "n_background"})
        df.to_sql(table, con, if_exists="replace", index=False)
        cur = con.cursor()
        for c in idx:
            if c in df.columns:
                cur.execute(f'CREATE INDEX IF NOT EXISTS "ix_{table}_{c}" ON "{table}"("{c}")')
        con.commit(); reg(table, desc)
        print(f"  {table}: {len(df)} rows")

# ============================================================ cross-species drug targets
# curated validated antibacterial / anti-virulence target families
CURATED = [
 ("gene", r"^(gyrA|gyrB|parC|parE)$", "DNA gyrase / topoisomerase IV", "Fluoroquinolones", "ciprofloxacin, levofloxacin"),
 ("gene", r"^rpo[BC]$", "RNA polymerase", "Rifamycins", "rifampicin"),
 ("gene", r"^folA$", "Dihydrofolate reductase (DHFR)", "Diaminopyrimidines", "trimethoprim"),
 ("gene", r"^folP$", "Dihydropteroate synthase (DHPS)", "Sulfonamides", "sulfamethoxazole"),
 ("gene", r"^murA$", "MurA (enolpyruvyl transferase)", "Fosfomycin", "fosfomycin"),
 ("gene", r"^(ddl|ddlA|ddlB)$", "D-Ala-D-Ala ligase", "Cycloserine", "D-cycloserine"),
 ("gene", r"^alr$", "Alanine racemase", "Cycloserine", "D-cycloserine"),
 ("gene", r"^fabI$", "Enoyl-ACP reductase (FabI)", "ENR inhibitors", "triclosan, isoniazid analogues"),
 ("gene", r"^lpxC$", "LpxC (lipid A biosynthesis)", "LpxC inhibitors (investigational)", "—"),
 ("gene", r"^(mur[BCDEF])$", "Mur ligases (peptidoglycan)", "Peptidoglycan synthesis (investigational)", "—"),
 ("product", r"penicillin-binding protein", "Penicillin-binding protein", "Beta-lactams", "ceftazidime, meropenem"),
 ("product", r"30S ribosomal|16S rRNA", "30S ribosomal subunit", "Aminoglycosides / Tetracyclines", "gentamicin, doxycycline"),
 ("product", r"50S ribosomal|23S rRNA", "50S ribosomal subunit", "Macrolides / Oxazolidinones", "azithromycin, linezolid"),
 ("product", r"type[\s_-]*(iii|3)\b.{0,40}secret|secret.{0,40}type[\s_-]*(iii|3)\b|T3SS|\bBsa[A-Z]|\bSct[A-Z]", "Type III secretion system", "Anti-virulence (investigational)", "T3SS inhibitors"),
 ("product", r"type[\s_-]*(vi|6)\b.{0,40}secret|secret.{0,40}type[\s_-]*(vi|6)\b|T6SS|\bTss[A-Z]|\bHcp\b|\bVgrG", "Type VI secretion system", "Anti-virulence (investigational)", "—"),
 ("product", r"quorum|LuxR|LuxI|acyl-homoserine", "Quorum sensing", "Anti-virulence (investigational)", "QS inhibitors"),
]
def classify_target(gene_name, product_final, product_orig, keywords):
    gn = str(gene_name or "")
    text = " ".join(str(x or "") for x in [gene_name, product_final, product_orig, keywords])
    for typ, pat, fam, cls, drugs in CURATED:
        target = gn if typ == "gene" else text   # gene patterns anchor to the name
        if re.search(pat, target, flags=re.I):
            return fam, cls, drugs
    return None, None, None

# base set = full 6,425-gene catalogue joined to prioritization metrics so every canonical
# druggable family (gyrA, gyrB, rpoB, fabI, murA, PBPs, ribosomal subunits, T3SS/T6SS) is classified
dtp = pd.read_sql("SELECT * FROM drug_target_prioritization", con)
ginfo = genes[["Gene", "Gene_Name_Final", "Product_Final", "Product", "UniProt_Keywords",
               "UniProt", "EC_Number", "Pfam", "InterPro", "ChEMBL", "DrugBank",
               "Ortholog_organisms", "Conservation_breadth", "Broad_Spectrum", "Is_AMR", "Is_Virulence"]]
dtp_cols = [c for c in ["Gene", "Priority_Index", "Target_Tier"] if c in dtp.columns]
x = ginfo.merge(dtp[dtp_cols], on="Gene", how="left")
fam = x.apply(lambda r: classify_target(r.get("Gene_Name_Final"), r.get("Product_Final"),
                                        r.get("Product"), r.get("UniProt_Keywords")),
              axis=1, result_type="expand")
x["Druggable_Family"] = fam[0]; x["Known_Drug_Class"] = fam[1]; x["Example_Drugs"] = fam[2]
x["Has_ChEMBL"] = x["ChEMBL"].notna(); x["Has_DrugBank"] = x["DrugBank"].notna()
x["Known_Target_Evidence"] = (
    x["Druggable_Family"].notna() | x["Has_ChEMBL"] | x["Has_DrugBank"])
cols = ["Gene", "Gene_Name_Final", "Product_Final", "UniProt", "Priority_Index", "Target_Tier",
        "Druggable_Family", "Known_Drug_Class", "Example_Drugs", "Has_ChEMBL", "Has_DrugBank",
        "ChEMBL", "DrugBank", "Pfam", "InterPro", "Conservation_breadth", "Broad_Spectrum",
        "Ortholog_organisms", "Is_AMR", "Is_Virulence", "Known_Target_Evidence"]
xt = x[[c for c in cols if c in x.columns]].sort_values("Priority_Index", ascending=False)
xt.to_sql("drug_target_crossref", con, if_exists="replace", index=False)
con.execute('CREATE INDEX IF NOT EXISTS ix_dtx_gene ON drug_target_crossref(Gene)')
reg("drug_target_crossref", "Drug targets cross-referenced to validated antibacterial/anti-virulence "
    "target families, ChEMBL/DrugBank, and cross-species orthologs (broad-spectrum evidence).")
print(f"drug_target_crossref: {len(xt)} | with known-target evidence: {int(xt.Known_Target_Evidence.sum())} "
      f"| druggable family: {xt.Druggable_Family.notna().sum()}")

# ============================================================ pathogen-in-host layer
deg = pd.read_sql("SELECT Gene, log2FoldChange, padj, DE_Class, Degree, Module FROM deg_annotated", con)
inhost = deg[deg.DE_Class == "Host_Upregulated"].merge(
    genes[["Gene", "Gene_Name_Final", "Product_Final", "UniProt", "Is_Virulence",
           "Conservation_breadth", "Broad_Spectrum"]], on="Gene", how="left")
cen = pd.read_sql("SELECT Gene, Centrality FROM core_network_centrality", con)
ftr = pd.read_sql("SELECT Gene, Final_Target_Score FROM final_target_ranking", con)
inhost = inhost.merge(cen, on="Gene", how="left").merge(ftr, on="Gene", how="left")
inhost = inhost.sort_values("log2FoldChange", ascending=False)
inhost.to_sql("in_host_program", con, if_exists="replace", index=False)
con.execute('CREATE INDEX IF NOT EXISTS ix_inhost_gene ON in_host_program(Gene)')
reg("in_host_program", "Pathogen-in-host transcriptional programme: genes BPS up-regulates inside "
    "the host (host vs non-host), with annotation, virulence flag, centrality and target score.")
print(f"in_host_program: {len(inhost)} host-induced genes")

# ============================================================ FTS5 search
cur = con.cursor()
cur.executescript("""
DROP TABLE IF EXISTS gene_search;
CREATE VIRTUAL TABLE gene_search USING fts5(Gene, Gene_Name, Product, Function);
""")
fts = genes.fillna("")
cur.executemany("INSERT INTO gene_search (Gene, Gene_Name, Product, Function) VALUES (?,?,?,?)",
                list(zip(fts.Gene, fts.get("Gene_Name_Final", ""), fts.get("Product_Final", ""),
                         fts.get("Function", ""))))
con.commit()
reg("gene_search", "FTS5 full-text index over gene locus tag, name, product and function.")
print("gene_search FTS5 built")

# ============================================================ refreshed views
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
SELECT Gene, Gene_Name_Final AS Gene_Name, Product_Final AS Product, UniProt,
       log2FoldChange, padj, Is_Virulence, Centrality, Final_Target_Score,
       Conservation_breadth, Broad_Spectrum
FROM in_host_program ORDER BY log2FoldChange DESC;
""")
con.commit()
con.execute("VACUUM")
con.close()
print("\nDONE. Enrichment integrated; views v_gene_summary & v_in_host_program refreshed.")
