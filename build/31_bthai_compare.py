#!/usr/bin/env python3
"""
31_bthai_compare.py — comparative genomics vs Burkholderia thailandensis (the
AVIRULENT model relative). Reciprocal-best-hit orthology BPS <-> B. thailandensis
E264 (blastp). BPS genes present in the pathogenic sibling B. mallei but ABSENT in
avirulent B. thailandensis are flagged as candidate PATHOGENICITY determinants.

Local compute (blastp); only the Bt proteome (~5 MB) is downloaded. Runs blast in
/tmp (BLAST+ mishandles the space in the project path).
Output: species_comparison table + Bthai_ortholog / Pathogenicity_candidate on genes.
"""
import os, ssl, shutil, subprocess, urllib.request, sqlite3
import pandas as pd

ROOT = os.getcwd()
PKG = os.path.join(ROOT, "BPS_Transcriptome_Atlas")
DB = os.path.join(PKG, "database", "bps_transcriptome.db")
ANN = os.path.join(PKG, "data", "annotation"); REF = os.path.join(ANN, "ref")
WORK = "/tmp/bps_blast"; os.makedirs(WORK, exist_ok=True); os.makedirs(REF, exist_ok=True)
ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE
QUERY = os.path.join(PKG, "data", "genes", "proteins.faa")  # BPS proteins (from build/07)

# --- fetch B. thailandensis E264 reference proteome ---
bt = os.path.join(REF, "B_thailandensis.faa")
if not os.path.exists(bt) or os.path.getsize(bt) == 0:
    print("downloading B. thailandensis E264 proteome (organism_id:271848) ...", flush=True)
    urllib.request.urlretrieve(
        "https://rest.uniprot.org/uniprotkb/stream?query=organism_id:271848&format=fasta", bt)
print("Bt proteome size:", os.path.getsize(bt) // 1024, "KB")

def blastp(q, db_fa, dbname, out):
    shutil.copy(db_fa, os.path.join(WORK, dbname + ".faa"))
    shutil.copy(q, os.path.join(WORK, "q_" + dbname + ".faa"))
    subprocess.run(["makeblastdb", "-in", dbname + ".faa", "-dbtype", "prot", "-out", dbname],
                   cwd=WORK, check=True, capture_output=True)
    subprocess.run(["blastp", "-query", "q_" + dbname + ".faa", "-db", dbname, "-out", out,
                    "-evalue", "1e-5", "-max_target_seqs", "25", "-outfmt", "6 qseqid sseqid pident bitscore",
                    "-num_threads", "14"], cwd=WORK, check=True)
    return pd.read_csv(out, sep="\t", header=None, names=["q", "s", "pident", "bits"]).sort_values(
        "bits", ascending=False).drop_duplicates("q")

print("blastp BPS -> Bt ...", flush=True)
fwd = blastp(QUERY, bt, "bthai", os.path.join(WORK, "bps2bt.tsv"))
print("blastp Bt -> BPS ...", flush=True)
rev = blastp(bt, QUERY, "bpsdb", os.path.join(WORK, "bt2bps.tsv"))
rev_map = dict(zip(rev.q, rev.s))   # Bt protein -> best BPS gene
# reciprocal best hit
fwd["rbh"] = fwd.apply(lambda r: rev_map.get(r.s) == r.q, axis=1)

# B. mallei orthologs (pathogenic sibling) from build/08
mal = set()
oh = os.path.join(ANN, "ortholog_hits.tsv")
if os.path.exists(oh):
    o = pd.read_csv(oh, sep="\t")
    mal = set(o[o.organism == "B_mallei"].Gene)

genes = pd.read_sql("SELECT Gene, Protein_ID, Gene_Name_Final AS Symbol, Product_Final AS Product, Is_Virulence FROM genes", con := sqlite3.connect(DB))
is_cds = genes["Protein_ID"].notna() & (genes["Protein_ID"].astype(str).str.strip() != "")
bt_hit = dict(zip(fwd.q, fwd.pident))
bt_ortho = set(fwd[fwd.rbh].q)
genes["Bthai_pident"] = genes.Gene.map(bt_hit)
genes["Bthai_ortholog"] = genes.Gene.isin(bt_ortho).where(is_cds, None)
genes["In_Bmallei"] = genes.Gene.isin(mal)
# pathogenicity candidate: protein-coding, in sibling B. mallei, absent in avirulent Bt
genes["Pathogenicity_candidate"] = is_cds & genes.In_Bmallei & ~genes.Gene.isin(set(fwd[fwd.pident >= 40].q))
genes = genes.drop(columns=["Protein_ID"])
genes.to_sql("species_comparison", con, if_exists="replace", index=False)
con.execute("CREATE INDEX IF NOT EXISTS ix_spc ON species_comparison(Gene)")
reg = pd.read_sql("SELECT * FROM _tables", con); reg = reg[reg.table_name != "species_comparison"]
reg = pd.concat([reg, pd.DataFrame([{"table_name": "species_comparison", "n_rows": len(genes), "n_cols": genes.shape[1],
    "description": "Comparative genomics vs avirulent B. thailandensis (RBH ortholog + % identity) and "
    "pathogenic B. mallei. Pathogenicity_candidate = present in B. mallei but absent in B. thailandensis."}])],
    ignore_index=True)
reg.to_sql("_tables", con, if_exists="replace", index=False)
con.commit(); con.close()
nc = int(genes.Pathogenicity_candidate.sum())
print(f"\nDONE. Bt orthologs: {int(genes.Bthai_ortholog.sum())}/{len(genes)} | "
      f"Pathogenicity candidates (in B.mallei, absent in B.thailandensis): {nc}")
print("Virulence-associated pathogenicity candidates:")
print(genes[(genes.Pathogenicity_candidate) & (genes.Is_Virulence == 1)].head(10)[["Symbol", "Product"]].to_string(index=False))
