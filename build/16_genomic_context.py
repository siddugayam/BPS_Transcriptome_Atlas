#!/usr/bin/env python3
"""
16_genomic_context.py — add genomic coordinates & neighbours (operon context)
from the reference CDS file (local; no external calls). Adds a `gene_coordinates`
table to the database and Chr/Start/End/Strand columns to `genes`.

Run from PROJECT ROOT after the package DB is built:
    python3 BPS_Transcriptome_Atlas/build/16_genomic_context.py
"""
import os, re, sqlite3
import pandas as pd

ROOT = os.getcwd()
PKG = os.path.join(ROOT, "BPS_Transcriptome_Atlas")
DB = os.path.join(PKG, "database", "bps_transcriptome.db")
cds = next((p for p in [os.path.join(ROOT, "reference_genome", "cds.fna"),
                        os.path.join(ROOT, "reference_genome", "cds_clean.fna")] if os.path.exists(p)), None)

rows = []
for line in open(cds):
    if not line.startswith(">"):
        continue
    chrom = re.search(r">(?:lcl\|)?(\S+?)_cds", line)
    loc = re.search(r"\[location=([^\]]+)\]", line)
    lt = re.search(r"\[locus_tag=([^\]]+)\]", line)
    if not (chrom and loc and lt):
        continue
    nums = [int(x) for x in re.findall(r"\d+", loc.group(1))]
    if not nums:
        continue
    rows.append({"Gene": lt.group(1), "Chr": chrom.group(1),
                 "Start": min(nums), "End": max(nums),
                 "Strand": "-" if "complement" in loc.group(1) else "+"})
coord = pd.DataFrame(rows).drop_duplicates("Gene")
coord = coord.sort_values(["Chr", "Start"]).reset_index(drop=True)
coord["Gene_order"] = coord.groupby("Chr").cumcount() + 1
print("parsed coordinates for", len(coord), "genes on", coord.Chr.nunique(), "replicons")

con = sqlite3.connect(DB)
coord.to_sql("gene_coordinates", con, if_exists="replace", index=False)
con.execute("CREATE INDEX IF NOT EXISTS ix_coord_gene ON gene_coordinates(Gene)")
con.execute("CREATE INDEX IF NOT EXISTS ix_coord_pos ON gene_coordinates(Chr, Gene_order)")

# add coords to genes table (non-destructive: rebuild genes with merge)
genes = pd.read_sql("SELECT * FROM genes", con)
genes = genes.drop(columns=[c for c in ["Chr", "Start", "End", "Strand", "Gene_order"] if c in genes.columns])
genes = genes.merge(coord, on="Gene", how="left")
genes.to_sql("genes", con, if_exists="replace", index=False)
con.execute("CREATE INDEX IF NOT EXISTS idx_genes_gene ON genes(Gene)")

reg = pd.read_sql("SELECT * FROM _tables", con)
reg = reg[reg.table_name != "gene_coordinates"]
reg = pd.concat([reg, pd.DataFrame([{"table_name": "gene_coordinates", "n_rows": len(coord),
    "n_cols": coord.shape[1], "description": "Genomic coordinates (replicon, start, end, strand, "
    "order) per gene — for operon / genomic-neighbour context."}])], ignore_index=True)
reg.to_sql("_tables", con, if_exists="replace", index=False)
con.commit(); con.close()
print("Added gene_coordinates table + Chr/Start/End/Strand to genes.")
