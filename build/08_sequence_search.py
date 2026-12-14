#!/usr/bin/env python3
"""
08_sequence_search.py — sequence-homology annotation layers (blastp):
  AMR (CARD) · Virulence (VFDB setA) · Orthology (5 pathogen proteomes -> breadth).

BLAST+ mishandles spaces in paths, so all makeblastdb/blastp run in a space-free
WORK dir (/tmp/bps_blast). References are cached under data/annotation/ref/.
Outputs data/annotation/: *_hits.tsv and homology_flags.csv (one row/gene).
"""
import os, tarfile, gzip, shutil, subprocess, urllib.request, ssl
import pandas as pd

PKG = os.path.join(os.getcwd(), "BPS_Transcriptome_Atlas")
G = os.path.join(PKG, "data", "genes")
ANN = os.path.join(PKG, "data", "annotation")
REF = os.path.join(ANN, "ref")
WORK = "/tmp/bps_blast"
for d in (ANN, REF, WORK):
    os.makedirs(d, exist_ok=True)
ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE
shutil.copy(os.path.join(G, "proteins.faa"), os.path.join(WORK, "query.faa"))
HDR = ["Gene", "sseqid", "pident", "length", "evalue", "bitscore", "stitle"]

def dl(url, path, timeout=900):
    if os.path.exists(path) and os.path.getsize(path) > 0:
        return path
    print("  downloading", url, flush=True)
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=timeout, context=ctx) as r, open(path, "wb") as f:
        shutil.copyfileobj(r, f)
    return path

def run(db_fasta, dbname, out_tsv, min_pident, max_targets=1):
    """makeblastdb + blastp inside WORK (no spaces), parse hits."""
    wf = os.path.join(WORK, dbname + ".faa")
    if os.path.abspath(db_fasta) != os.path.abspath(wf):
        shutil.copy(db_fasta, wf)
    subprocess.run(["makeblastdb", "-in", dbname + ".faa", "-dbtype", "prot", "-out", dbname],
                   cwd=WORK, check=True, capture_output=True)
    subprocess.run(["blastp", "-query", "query.faa", "-db", dbname, "-out", dbname + ".tsv",
                    "-evalue", "1e-5", "-max_target_seqs", str(max_targets),
                    "-outfmt", "6 qseqid sseqid pident length evalue bitscore stitle",
                    "-num_threads", "16"], cwd=WORK, check=True)
    h = pd.read_csv(os.path.join(WORK, dbname + ".tsv"), sep="\t", header=None, names=HDR)
    h = h[h.pident >= min_pident].sort_values("bitscore", ascending=False).drop_duplicates("Gene")
    h.to_csv(out_tsv, sep="\t", index=False)
    print(f"  {dbname}: {h.Gene.nunique()} genes (pident>={min_pident})", flush=True)
    return h

def resolve_ref_proteome(taxid):
    r = urllib.request.Request(
        f"https://rest.uniprot.org/proteomes/stream?query=organism_id:{taxid}+AND+proteome_type:1&format=list",
        headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(r, timeout=120, context=ctx) as resp:
        ids = resp.read().decode().split()
    return ids[0] if ids else None

flags = {}

# ---- CARD (AMR) ----
try:
    print("== CARD (AMR) ==", flush=True)
    tar = dl("https://card.mcmaster.ca/latest/data", os.path.join(REF, "card.tar.bz2"))
    faa = os.path.join(REF, "card_homolog.faa")
    if not os.path.exists(faa) or os.path.getsize(faa) == 0:
        with tarfile.open(tar, "r:bz2") as t:
            m = next(x for x in t.getmembers() if "protein_homolog" in x.name and x.name.endswith(".fasta"))
            open(faa, "wb").write(t.extractfile(m).read())
    h = run(faa, "card", os.path.join(ANN, "card_hits.tsv"), 40)
    for _, r in h.iterrows():
        flags.setdefault(r.Gene, {})["AMR_hit"] = str(r.stitle)[:90]
except Exception as e:
    print("  CARD failed:", repr(e), flush=True)

# ---- VFDB (virulence) ----
try:
    print("== VFDB (virulence) ==", flush=True)
    gz = dl("http://www.mgc.ac.cn/VFs/Down/VFDB_setA_pro.fas.gz", os.path.join(REF, "vfdb.faa.gz"))
    faa = os.path.join(REF, "vfdb.faa")
    if not os.path.exists(faa) or os.path.getsize(faa) == 0:
        with gzip.open(gz, "rt", encoding="latin-1") as fh:
            open(faa, "w").write(fh.read())
    h = run(faa, "vfdb", os.path.join(ANN, "vfdb_hits.tsv"), 40)
    for _, r in h.iterrows():
        flags.setdefault(r.Gene, {})["Virulence_hit"] = str(r.stitle)[:110]
except Exception as e:
    print("  VFDB failed:", repr(e), flush=True)

# ---- Orthology / broad-spectrum ----
ORGS = {"P_aeruginosa": ("UP000002438", 208964), "E_coli": ("UP000000625", 83333),
        "M_tuberculosis": ("UP000001584", 83332), "B_mallei": ("UP000006693", 243160),
        "A_baumannii": (None, 470)}
ortho_rows = []
for org, (up, tax) in ORGS.items():
    try:
        print(f"== ortholog: {org} ==", flush=True)
        faa = os.path.join(REF, f"{org}.faa")
        if not os.path.exists(faa) or os.path.getsize(faa) == 0:
            if up is None:
                up = resolve_ref_proteome(tax); print("  resolved proteome", up, flush=True)
            dl(f"https://rest.uniprot.org/uniprotkb/stream?query=proteome:{up}&format=fasta", faa)
        if os.path.getsize(faa) == 0:
            print("  empty proteome, skip", flush=True); continue
        h = run(faa, org, os.path.join(ANN, f"ortho_{org}.tsv"), 30)
        for g in h.Gene.unique():
            ortho_rows.append({"Gene": g, "organism": org})
    except Exception as e:
        print(f"  {org} failed:", repr(e), flush=True)

n_orgs = len({r["organism"] for r in ortho_rows})
ortho = pd.DataFrame(ortho_rows)
if len(ortho):
    ortho.to_csv(os.path.join(ANN, "ortholog_hits.tsv"), sep="\t", index=False)
    breadth = ortho.groupby("Gene").organism.agg(lambda s: ";".join(sorted(set(s))))
    bn = ortho.groupby("Gene").organism.nunique()
    for g in breadth.index:
        flags.setdefault(g, {}).update({"Ortholog_organisms": breadth[g],
                                        "Conservation_breadth": int(bn[g])})

# ---- combined flags ----
genes = pd.read_csv(os.path.join(G, "gene_annotation.csv"))[["Gene"]]
fl = pd.DataFrame([{"Gene": g, **d} for g, d in flags.items()])
out = genes.merge(fl, on="Gene", how="left") if len(fl) else genes.assign(
    AMR_hit=pd.NA, Virulence_hit=pd.NA, Ortholog_organisms=pd.NA, Conservation_breadth=0)
out["Is_AMR"] = out.get("AMR_hit").notna() if "AMR_hit" in out else False
out["Is_Virulence"] = out.get("Virulence_hit").notna() if "Virulence_hit" in out else False
out["Conservation_breadth"] = out.get("Conservation_breadth", pd.Series(0, index=out.index)).fillna(0).astype(int)
thr = max(2, int(round(0.8 * max(1, n_orgs))))
out["Broad_Spectrum"] = out["Conservation_breadth"] >= thr
out.to_csv(os.path.join(ANN, "homology_flags.csv"), index=False)
print(f"\nDONE. AMR={int(out.Is_AMR.sum())} Virulence={int(out.Is_Virulence.sum())} "
      f"broad-spectrum(>= {thr}/{n_orgs} orgs)={int(out.Broad_Spectrum.sum())}")
