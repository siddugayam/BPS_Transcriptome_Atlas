#!/usr/bin/env python3
"""
32_genomic_islands.py — genomic-island / horizontal-transfer layer (local).
Per-gene GC content + GC3 (3rd-codon-position GC, an HGT indicator); then call
genomic islands as genomically-contiguous runs of genes ABSENT in the avirulent
relative B. thailandensis (acquired regions). Islands carrying virulence genes are
candidate PATHOGENICITY ISLANDS (should recover the capsule & secretion-system loci).
Output: gene_genomics columns + genomic_islands table.
"""
import os, re, sqlite3
import pandas as pd

ROOT = os.getcwd()
PKG = os.path.join(ROOT, "BPS_Transcriptome_Atlas")
DB = os.path.join(PKG, "database", "bps_transcriptome.db")
cds = next((p for p in [os.path.join(ROOT, "reference_genome", "cds.fna"),
                        os.path.join(ROOT, "reference_genome", "cds_clean.fna")] if os.path.exists(p)), None)

# GC and GC3 per gene
def gc(seq):
    seq = seq.upper(); return 100*(seq.count("G")+seq.count("C"))/len(seq) if seq else 0
def gc3(seq):
    seq = seq.upper(); third = seq[2::3]; return 100*(third.count("G")+third.count("C"))/len(third) if third else 0
rows, name, buf = [], None, []
for line in open(cds):
    if line.startswith(">"):
        if name and buf:
            s = "".join(buf); rows.append({"Gene": name, "GC": round(gc(s), 1), "GC3": round(gc3(s), 1)})
        m = re.search(r"\[locus_tag=([^\]]+)\]", line); name = m.group(1) if m else None; buf = []
    elif name:
        buf.append(line.strip())
if name and buf:
    s = "".join(buf); rows.append({"Gene": name, "GC": round(gc(s), 1), "GC3": round(gc3(s), 1)})
gcdf = pd.DataFrame(rows)
genome_gc = gcdf.GC.median()
gcdf["GC_deviation"] = (gcdf.GC - genome_gc).round(1)
print(f"genome median GC {genome_gc:.1f}% | genes {len(gcdf)}")

con = sqlite3.connect(DB)
coord = pd.read_sql("SELECT Gene, Chr, Start, End, Gene_order FROM gene_coordinates", con)
spc = pd.read_sql("SELECT Gene, Bthai_ortholog, Is_Virulence FROM species_comparison", con) \
    if pd.read_sql("SELECT 1 FROM sqlite_master WHERE name='species_comparison'", con).shape[0] else \
    pd.read_sql("SELECT Gene, 1 AS Bthai_ortholog, Is_Virulence FROM genes", con)
d = coord.merge(spc, on="Gene", how="left").merge(gcdf, on="Gene", how="left").sort_values(["Chr", "Gene_order"])
d["acquired"] = ~d.Bthai_ortholog.fillna(True).astype(bool)   # absent in avirulent B. thailandensis

# call islands: runs of acquired genes (tolerate a 1-gene gap), length >=3
islands, cur = [], []
gap = 0
prev_chr = None
for _, r in d.iterrows():
    if r.Chr != prev_chr:
        if len(cur) >= 3: islands.append(cur)
        cur = []; gap = 0; prev_chr = r.Chr
    if r.acquired:
        cur.append(r.Gene); gap = 0
    else:
        gap += 1
        if gap > 1:
            if len(cur) >= 3: islands.append(cur)
            cur = []
if len(cur) >= 3: islands.append(cur)

gene2island = {}
isl_rows = []
for i, mem in enumerate(islands, 1):
    iid = f"GI{i:03d}"
    sub = d[d.Gene.isin(mem)]
    for g in mem: gene2island[g] = iid
    isl_rows.append({"Island_ID": iid, "Chr": sub.Chr.iloc[0], "n_genes": len(mem),
                     "Start": int(sub.Start.min()), "End": int(sub.End.max()),
                     "mean_GC": round(sub.GC.mean(), 1), "n_virulence": int(sub.Is_Virulence.fillna(0).sum()),
                     "members": "; ".join(sub.sort_values("Gene_order").apply(
                         lambda x: x.Gene if pd.isna(x.get("Gene_Name_Final")) else x.Gene, axis=1))})
isl = pd.DataFrame(isl_rows)
isl["pathogenicity_island"] = isl.n_virulence >= 1
isl.to_sql("genomic_islands", con, if_exists="replace", index=False)

# attach GC + Island_ID to genes
g = pd.read_sql("SELECT * FROM genes", con).drop(columns=[c for c in ["GC", "GC3", "GC_deviation", "Island_ID"] if c in pd.read_sql("SELECT * FROM genes LIMIT 1", con).columns], errors="ignore")
g = g.merge(gcdf[["Gene", "GC", "GC3", "GC_deviation"]], on="Gene", how="left")
g["Island_ID"] = g.Gene.map(gene2island)
g.to_sql("genes", con, if_exists="replace", index=False)
con.execute("CREATE INDEX IF NOT EXISTS idx_genes_gene ON genes(Gene)")
reg = pd.read_sql("SELECT * FROM _tables", con); reg = reg[reg.table_name != "genomic_islands"]
reg = pd.concat([reg, pd.DataFrame([{"table_name": "genomic_islands", "n_rows": len(isl), "n_cols": isl.shape[1],
    "description": "Predicted genomic islands: contiguous runs of genes absent in avirulent B. thailandensis "
    "(horizontally-acquired); those with virulence genes are candidate pathogenicity islands. + per-gene GC/GC3."}])],
    ignore_index=True)
reg.to_sql("_tables", con, if_exists="replace", index=False)
con.commit(); con.close()
print(f"DONE. {len(isl)} genomic islands ({int(isl.pathogenicity_island.sum())} pathogenicity islands). "
      f"Largest: {isl.n_genes.max()} genes.")
print(isl.sort_values('n_virulence', ascending=False).head(6)[['Island_ID', 'Chr', 'n_genes', 'mean_GC', 'n_virulence']].to_string(index=False))
