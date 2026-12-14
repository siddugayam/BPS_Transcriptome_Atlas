#!/usr/bin/env python3
"""
19_operons.py — predict operons from genomic coordinates (local; no external calls).
Adjacent genes on the SAME strand with a short intergenic gap are grouped into an
operon (a co-transcribed unit). Adds:
  operons        : Operon_ID, Chr, Strand, n_genes, Start, End, members (symbols)
  genes.Operon_ID
Run from PROJECT ROOT:  python3 BPS_Transcriptome_Atlas/build/19_operons.py
"""
import os, sqlite3
import pandas as pd

GAP = 50  # bp; max intergenic gap within an operon (typical bacterial operon threshold)
PKG = os.path.join(os.getcwd(), "BPS_Transcriptome_Atlas")
DB = os.path.join(PKG, "database", "bps_transcriptome.db")
con = sqlite3.connect(DB)

co = pd.read_sql("SELECT Gene, Chr, Start, End, Strand FROM gene_coordinates", con)
co = co.sort_values(["Chr", "Start"]).reset_index(drop=True)
ann = pd.read_sql("SELECT Gene, Gene_Name_Final AS Symbol FROM genes", con)

op_id, rows = 0, []
prev = None
for _, r in co.iterrows():
    if prev is None or r.Chr != prev.Chr or r.Strand != prev.Strand or (r.Start - prev.End) > GAP:
        op_id += 1
    rows.append(op_id)
    prev = r
co["Operon_ID"] = [f"OP{n:04d}" for n in rows]

# operon summary
co = co.merge(ann, on="Gene", how="left")
co["disp"] = co.Symbol.fillna(co.Gene)
op = (co.groupby("Operon_ID")
        .agg(Chr=("Chr", "first"), Strand=("Strand", "first"), n_genes=("Gene", "size"),
             Start=("Start", "min"), End=("End", "max"),
             members=("disp", lambda s: "-".join(s)),
             gene_ids=("Gene", lambda s: ";".join(s)))
        .reset_index())
op.to_sql("operons", con, if_exists="replace", index=False)
con.execute("CREATE INDEX IF NOT EXISTS ix_op ON operons(Operon_ID)")

# attach Operon_ID to genes + gene_coordinates
g = pd.read_sql("SELECT * FROM genes", con).drop(columns=["Operon_ID"], errors="ignore")
g = g.merge(co[["Gene", "Operon_ID"]], on="Gene", how="left")
g.to_sql("genes", con, if_exists="replace", index=False)
con.execute("CREATE INDEX IF NOT EXISTS idx_genes_gene ON genes(Gene)")

reg = pd.read_sql("SELECT * FROM _tables", con); reg = reg[reg.table_name != "operons"]
reg = pd.concat([reg, pd.DataFrame([{"table_name": "operons", "n_rows": len(op), "n_cols": op.shape[1],
    "description": f"Predicted operons (co-transcribed gene units; same strand, intergenic gap <={GAP}bp)."}])],
    ignore_index=True)
reg.to_sql("_tables", con, if_exists="replace", index=False)
con.commit(); con.close()
multi = (op.n_genes > 1).sum()
print(f"DONE. {len(op)} operons ({multi} multi-gene), largest {op.n_genes.max()} genes. "
      f"Genes in multi-gene operons: {op[op.n_genes>1].n_genes.sum()}")
