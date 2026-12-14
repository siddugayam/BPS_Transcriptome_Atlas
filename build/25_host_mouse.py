#!/usr/bin/env python3
"""
25_host_mouse.py — dual-RNA-seq HOST side: quantify the MOUSE transcriptome in
the host-dominated infection samples (PRJEB49023) with salmon, against the
GRCm39 mouse cDNA. Gives the infected-tissue host expression profile.

NOTE: this study has no uninfected-mouse control, so the result is a descriptive
host-expression profile (which mouse genes/immune pathways are active), not a
differential infected-vs-control analysis.

Run from PROJECT ROOT:  python3 BPS_Transcriptome_Atlas/build/25_host_mouse.py
"""
import os, re, gzip, glob, subprocess, urllib.request, sqlite3
import pandas as pd

ROOT = os.getcwd()
PKG = os.path.join(ROOT, "BPS_Transcriptome_Atlas")
HOST = os.path.join(PKG, "data", "host"); os.makedirs(HOST, exist_ok=True)
REF = os.path.join(ROOT, "reference_genome", "mouse"); os.makedirs(REF, exist_ok=True)
CDNA = os.path.join(REF, "GRCm39.cdna.fa.gz")
IDX = os.path.join(REF, "salmon_idx")
QDIR = os.path.join(ROOT, "host_quant"); os.makedirs(QDIR, exist_ok=True)
SAMPLES = ["ERR7428441", "ERR7428442", "ERR7428443", "ERR7428444"]
FQ = os.path.join(ROOT, "raw_data", "PRJEB49023")
URL = "https://ftp.ensembl.org/pub/release-112/fasta/mus_musculus/cdna/Mus_musculus.GRCm39.cdna.all.fa.gz"

if not os.path.exists(CDNA):
    print("Downloading mouse cDNA (GRCm39) ...", flush=True)
    urllib.request.urlretrieve(URL, CDNA)
if not os.path.exists(os.path.join(IDX, "info.json")):
    print("Building salmon index ...", flush=True)
    subprocess.run(["salmon", "index", "-t", CDNA, "-i", IDX, "-k", "31", "-p", "14"], check=True)

# tx -> gene + symbol from Ensembl cdna headers
print("Parsing tx2gene ...", flush=True)
tx2g, g2sym = {}, {}
with gzip.open(CDNA, "rt") as f:
    for line in f:
        if line.startswith(">"):
            tid = line[1:].split()[0]
            gm = re.search(r"gene:(\S+)", line); sm = re.search(r"gene_symbol:(\S+)", line)
            g = gm.group(1).split(".")[0] if gm else None
            if g:
                tx2g[tid.split(".")[0]] = g
                if sm:
                    g2sym[g] = sm.group(1)

# salmon quant each sample
for s in SAMPLES:
    out = os.path.join(QDIR, s)
    if os.path.exists(os.path.join(out, "quant.sf")):
        print(f"  {s} already quantified"); continue
    r1, r2 = os.path.join(FQ, f"{s}_1.fastq.gz"), os.path.join(FQ, f"{s}_2.fastq.gz")
    print(f"  salmon quant {s} ...", flush=True)
    subprocess.run(["salmon", "quant", "-i", IDX, "-l", "A", "-1", r1, "-2", r2,
                    "-p", "14", "--validateMappings", "-o", out], check=True)

# aggregate transcript TPM -> gene TPM
mats = []
for s in SAMPLES:
    q = pd.read_csv(os.path.join(QDIR, s, "quant.sf"), sep="\t")
    q["gene"] = q["Name"].str.split(".").str[0].map(tx2g)
    gtpm = q.dropna(subset=["gene"]).groupby("gene").TPM.sum().rename(s)
    mats.append(gtpm)
expr = pd.concat(mats, axis=1).fillna(0).reset_index().rename(columns={"gene": "Gene_ENS"})
expr.insert(1, "Symbol", expr.Gene_ENS.map(g2sym))
expr.to_csv(os.path.join(HOST, "mouse_host_expression.csv"), index=False)

con = sqlite3.connect(os.path.join(PKG, "database", "bps_transcriptome.db"))
expr.to_sql("host_mouse_expression", con, if_exists="replace", index=False)
con.execute("CREATE INDEX IF NOT EXISTS ix_hostm ON host_mouse_expression(Symbol)")
reg = pd.read_sql("SELECT * FROM _tables", con); reg = reg[reg.table_name != "host_mouse_expression"]
reg = pd.concat([reg, pd.DataFrame([{"table_name": "host_mouse_expression", "n_rows": len(expr), "n_cols": expr.shape[1],
    "description": "Dual-RNA-seq HOST side: mouse gene expression (TPM, salmon/GRCm39) in BPS-infected mouse "
    "tissue (PRJEB49023, 4 samples). Descriptive infected-tissue profile (no uninfected control)."}])],
    ignore_index=True)
reg.to_sql("_tables", con, if_exists="replace", index=False)
con.commit(); con.close()
# quick read of mean expression -> top host genes
expr["mean_TPM"] = expr[SAMPLES].mean(axis=1)
top = expr.sort_values("mean_TPM", ascending=False).head(15)
print(f"\nDONE. host_mouse_expression: {len(expr)} mouse genes x {len(SAMPLES)} samples.")
print("Top-expressed mouse genes in infected tissue:")
print(top[["Symbol", "mean_TPM"]].to_string(index=False))
