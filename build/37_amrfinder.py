#!/usr/bin/env python3
"""37_amrfinder.py — broaden AMR detection with NCBI AMRFinderPlus -> table `amrfinder_hits`.

Translates the reference CDS to proteins and runs AMRFinderPlus (protein mode, --organism
Burkholderia_pseudomallei --plus) to detect resistance/stress/virulence determinants with curated
confidence (element symbol, class/subclass, method, %identity/%coverage), then ingests the hits and
maps each back to a locus tag, flagging whether it was already among the 104 CARD-homolog AMR genes.

Run:  /home/beerus/anaconda3/envs/pubtools/bin/python build/37_amrfinder.py
"""
import os, re, subprocess, sqlite3
import pandas as pd

BASE = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DB = os.path.join(BASE, "database", "bps_transcriptome.db")
REF = os.path.join(BASE, "..", "reference_genome")
CDS = os.path.join(REF, "cds.fna")
FAA = os.path.join(REF, "proteins.faa")
OUT = os.path.join(REF, "amrfinder_hits.tsv")
AMR = os.environ.get("AMRFINDER_BIN", "/home/beerus/anaconda3/envs/pubtools/bin/amrfinder")

CODON = {
 "TTT":"F","TTC":"F","TTA":"L","TTG":"L","CTT":"L","CTC":"L","CTA":"L","CTG":"L","ATT":"I","ATC":"I",
 "ATA":"I","ATG":"M","GTT":"V","GTC":"V","GTA":"V","GTG":"V","TCT":"S","TCC":"S","TCA":"S","TCG":"S",
 "CCT":"P","CCC":"P","CCA":"P","CCG":"P","ACT":"T","ACC":"T","ACA":"T","ACG":"T","GCT":"A","GCC":"A",
 "GCA":"A","GCG":"A","TAT":"Y","TAC":"Y","TAA":"*","TAG":"*","CAT":"H","CAC":"H","CAA":"Q","CAG":"Q",
 "AAT":"N","AAC":"N","AAA":"K","AAG":"K","GAT":"D","GAC":"D","GAA":"E","GAG":"E","TGT":"C","TGC":"C",
 "TGA":"*","TGG":"W","CGT":"R","CGC":"R","CGA":"R","CGG":"R","AGT":"S","AGC":"S","AGA":"R","AGG":"R",
 "GGT":"G","GGC":"G","GGA":"G","GGG":"G"}


def translate(nt):
    nt = re.sub(r"[^ACGTacgt]", "N", nt.upper())
    aa = "".join(CODON.get(nt[i:i+3], "X") for i in range(0, len(nt) - 2, 3))
    return aa.rstrip("*")


def build_proteins():
    if os.path.exists(FAA) and os.path.getsize(FAA) > 100000:
        return True
    name, buf, out, n = None, [], [], 0
    def flush():
        nonlocal n
        if name and buf:
            lt = re.search(r"\[locus_tag=([^\]]+)\]", name)
            pid = lt.group(1) if lt else name.split()[0].lstrip(">")
            prot = translate("".join(buf))
            if len(prot) >= 10:
                out.append(f">{pid}\n{prot}\n"); n += 1
    for ln in open(CDS):
        if ln.startswith(">"):
            flush(); name = ln.strip(); buf = []
        else:
            buf.append(ln.strip())
    flush()
    open(FAA, "w").write("".join(out))
    print(f"translated {n} proteins -> {FAA}")
    return n > 0


def run_amrfinder():
    if os.path.exists(OUT) and os.path.getsize(OUT) > 200:
        print("using cached", OUT); return True
    cmd = [AMR, "-p", FAA, "--organism", "Burkholderia_pseudomallei", "--plus",
           "--threads", "4", "--name", "BPS", "-o", OUT]
    print("running:", " ".join(cmd))
    rc = subprocess.run(cmd).returncode
    return rc == 0 and os.path.exists(OUT)


if not build_proteins():
    print("protein FASTA build failed"); raise SystemExit(1)
if not run_amrfinder():
    print("AMRFinder run failed"); raise SystemExit(1)

df = pd.read_csv(OUT, sep="\t", dtype=str).fillna("")
# tolerant column pick (AMRFinderPlus v4 headers)
def col(*cands):
    for c in cands:
        for x in df.columns:
            if x.strip().lower() == c.lower(): return x
    return None
cmap = {"protein": col("Protein id", "Protein identifier"), "symbol": col("Element symbol", "Gene symbol"),
        "name": col("Element name", "Sequence name"), "scope": col("Scope"),
        "etype": col("Type", "Element type"), "esub": col("Subtype", "Element subtype"),
        "cls": col("Class"), "subcls": col("Subclass"), "method": col("Method"),
        "ident": col("% Identity to reference", "% Identity"), "cov": col("% Coverage of reference", "% Coverage")}
keep = pd.DataFrame({k: df[v] if v else "" for k, v in cmap.items()})

con = sqlite3.connect(DB)
amr_set = set(pd.read_sql("SELECT Gene FROM genes WHERE Is_AMR=1", con).Gene)
names = pd.read_sql("SELECT Gene, Gene_Name_Final AS Symbol, Product_Final AS Product FROM genes", con)
name_by_gene = {r.Gene: (r.Symbol, r.Product) for r in names.itertuples()}
keep["locus_tag"] = keep["protein"].apply(lambda p: p if p in name_by_gene else "")
keep["already_in_card"] = keep["locus_tag"].apply(lambda g: int(g in amr_set))
keep.to_sql("amrfinder_hits", con, if_exists="replace", index=False)
con.execute("CREATE INDEX IF NOT EXISTS ix_amrf_symbol ON amrfinder_hits(symbol)")

try:
    reg = pd.read_sql("SELECT * FROM _tables", con); reg = reg[reg.table_name != "amrfinder_hits"]
    ncol = pd.read_sql("PRAGMA table_info(amrfinder_hits)", con).shape[0]
    reg = pd.concat([reg, pd.DataFrame([{"table_name": "amrfinder_hits", "n_rows": len(keep), "n_cols": ncol,
        "description": "NCBI AMRFinderPlus resistance/stress/virulence determinants detected in the reference "
                       "proteome (element symbol, class/subclass, method, %id/%cov); already_in_card flags overlap "
                       "with the 104 CARD-homolog AMR genes."}])], ignore_index=True)
    reg.to_sql("_tables", con, if_exists="replace", index=False)
except Exception as e:
    print("  (_tables update skipped:", e, ")")
con.commit()

amr = keep[keep.etype.str.upper() == "AMR"]
print(f"amrfinder_hits: {len(keep)} total ({len(amr)} AMR, {len(keep)-len(amr)} stress/virulence)")
print(" by subtype:", keep.esub.value_counts().to_dict())
print(" AMR determinants:")
for r in amr.itertuples():
    print(f"   {r.symbol:16s} {str(r.subcls)[:26]:26s} {r.method:12s} id={r.ident} cov={r.cov} locus={r.locus_tag or '-'} in_card={r.already_in_card}")
con.close()
