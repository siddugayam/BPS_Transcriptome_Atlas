#!/usr/bin/env python3
"""38_amr_host.py — integrate antimicrobial resistance with in-host survival -> table `amr_host_profile`.

For every resistance-associated gene (CARD Is_AMR homolog OR a curated resistance-mutation gene) this
pulls together how it behaves during infection: host induction (host_vs_nonhost log2FC + padj), in-host
programme membership, virulence flag, predicted essentiality, expressed-variant burden (+missense),
its curated resistance mechanism/drugs, and any AMRFinderPlus call. It flags genes that are BOTH a
resistance determinant AND switched on in the host ("dual role" = resistance + persistence), the key
new cross-link the user asked for.

Run:  /home/beerus/anaconda3/envs/pubtools/bin/python build/38_amr_host.py
"""
import os, sqlite3
import pandas as pd

BASE = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DB = os.path.join(BASE, "database", "bps_transcriptome.db")
con = sqlite3.connect(DB)
rd = lambda s: pd.read_sql(s, con)
gcols = [c[1] for c in con.execute("PRAGMA table_info(genes)")]
prod = "Product_Final" if "Product_Final" in gcols else "Product"

genes = rd(f"SELECT Gene, Gene_Name_Final AS Symbol, {prod} AS Product, Is_AMR FROM genes")
resmut = rd("SELECT locus_tag, drug, mechanism_type, [change] FROM resistance_mutations WHERE locus_tag<>''")
universe = sorted(set(genes[genes.Is_AMR == 1].Gene) | set(resmut.locus_tag))

de = rd("SELECT Gene, log2FoldChange AS host_lfc, padj AS host_padj "
        "FROM differential_expression WHERE contrast='host_vs_nonhost'")
ihp = rd("SELECT Gene, DE_Class AS in_host_class FROM in_host_program")
ts = rd("SELECT Gene, Is_Virulence, essential, Target_Priority, Tier FROM target_scorecard")
vg = rd("SELECT Gene, n_variants FROM variant_genes")
va = rd("SELECT Gene, effect FROM variant_annotations")
n_mis = va[va.effect == "missense"].groupby("Gene").size().rename("n_missense").reset_index()
amf = rd("SELECT locus_tag AS Gene, symbol AS amrfinder_symbol, subcls AS amrfinder_class "
         "FROM amrfinder_hits WHERE locus_tag<>''")

# curated mechanism per gene (concatenate distinct drugs / mechanisms)
rm_by = resmut.groupby("locus_tag").agg(
    resistance_drugs=("drug", lambda s: "; ".join(sorted({d.strip() for x in s for d in str(x).split(";")}))),
    resistance_mechanism=("mechanism_type", lambda s: "; ".join(sorted(set(s)))),
).reset_index().rename(columns={"locus_tag": "Gene"})

df = pd.DataFrame({"Gene": universe}).merge(genes, on="Gene", how="left")
df = (df.merge(de, on="Gene", how="left").merge(ihp, on="Gene", how="left")
        .merge(ts, on="Gene", how="left").merge(vg, on="Gene", how="left")
        .merge(n_mis, on="Gene", how="left").merge(amf, on="Gene", how="left")
        .merge(rm_by, on="Gene", how="left"))

df["has_curated_mechanism"] = df.Gene.isin(set(resmut.locus_tag)).astype(int)
df["in_host_program"] = df.in_host_class.notna().astype(int)
for c in ["Is_AMR", "Is_Virulence", "essential", "n_variants", "n_missense"]:
    df[c] = pd.to_numeric(df[c], errors="coerce").fillna(0).astype(int)
df["host_induced"] = ((df.host_lfc > 1) & (df.host_padj < 0.05)).fillna(False).astype(int)
df["dual_role"] = (df.host_induced == 1).astype(int)   # resistance determinant + switched on in host
df["host_lfc"] = df.host_lfc.round(2)
df = df.sort_values(["dual_role", "host_lfc"], ascending=[False, False])

cols = ["Gene", "Symbol", "Product", "Is_AMR", "has_curated_mechanism", "resistance_drugs",
        "resistance_mechanism", "amrfinder_symbol", "amrfinder_class", "host_lfc", "host_padj",
        "host_induced", "in_host_program", "in_host_class", "Is_Virulence", "essential",
        "Target_Priority", "Tier", "n_variants", "n_missense", "dual_role"]
df = df[[c for c in cols if c in df.columns]]
df.to_sql("amr_host_profile", con, if_exists="replace", index=False)
con.execute("CREATE INDEX IF NOT EXISTS ix_amrhost_gene ON amr_host_profile(Gene)")

try:
    reg = rd("SELECT * FROM _tables"); reg = reg[reg.table_name != "amr_host_profile"]
    ncol = pd.read_sql("PRAGMA table_info(amr_host_profile)", con).shape[0]
    reg = pd.concat([reg, pd.DataFrame([{"table_name": "amr_host_profile", "n_rows": len(df), "n_cols": ncol,
        "description": "AMR / resistance genes integrated with in-host survival: host induction (host_vs_nonhost "
                       "log2FC+padj), in-host programme, virulence, essentiality, variant burden, curated "
                       "resistance mechanism/drugs; dual_role flags resistance determinants switched on in the host."}])],
        ignore_index=True)
    reg.to_sql("_tables", con, if_exists="replace", index=False)
except Exception as e:
    print("  (_tables update skipped:", e, ")")
con.commit()

print(f"amr_host_profile: {len(df)} resistance-associated genes")
print(f"  host-induced (dual role): {df.dual_role.sum()}   in in-host programme: {df.in_host_program.sum()}")
print("  DUAL-ROLE resistance+persistence genes (top by host induction):")
for r in df[df.dual_role == 1].head(12).itertuples():
    tag = f"{r.Symbol or r.Gene}"
    extra = "  [virulence]" if r.Is_Virulence else ""
    mech = f"  mech={r.resistance_mechanism}" if isinstance(r.resistance_mechanism, str) else ""
    print(f"    {tag:16s} host_lfc={r.host_lfc:+.2f} padj={r.host_padj:.1e} nvar={r.n_variants}{extra}{mech}")
con.close()
