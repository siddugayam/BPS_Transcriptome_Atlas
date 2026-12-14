#!/usr/bin/env python3
"""
17_protein_features.py — pull protein-level features from UniProt: active sites,
ligand-binding sites, DNA-binding regions, PTMs (modified residues), signal
peptide, transmembrane segments and subcellular location. Cached.

Output: data/genes/protein_features.csv  + gene_protein_features table in the DB.
Run from PROJECT ROOT:  python3 BPS_Transcriptome_Atlas/build/17_protein_features.py
"""
import os, time, re, sqlite3
import requests
import pandas as pd

PKG = os.path.join(os.getcwd(), "BPS_Transcriptome_Atlas")
G = os.path.join(PKG, "data", "genes")
DB = os.path.join(PKG, "database", "bps_transcriptome.db")
RAW = os.path.join(G, "uniprot_features.tsv")
API = "https://rest.uniprot.org"
FIELDS = ("accession,ft_act_site,ft_binding,ft_dna_bind,ft_mod_res,ft_carbohyd,"
          "ft_lipid,ft_disulfid,ft_signal,ft_transmem,cc_subcellular_location")

def fetch():
    genes = pd.read_csv(os.path.join(G, "gene_annotation.csv"))
    ids = sorted(genes["Protein_ID"].dropna().astype(str).unique())
    ids = [i for i in ids if i and i != "nan"]
    print(f"Fetching UniProt features for {len(ids)} proteins ...", flush=True)
    header, all_rows = None, []
    for i in range(0, len(ids), 5000):
        chunk = ids[i:i+5000]
        r = requests.post(f"{API}/idmapping/run",
                          data={"from": "RefSeq_Protein", "to": "UniProtKB", "ids": ",".join(chunk)}, timeout=60)
        job = r.json()["jobId"]
        for _ in range(80):
            s = requests.get(f"{API}/idmapping/status/{job}", timeout=60).json()
            if s.get("jobStatus") == "FINISHED" or "results" in s or "failedIds" in s:
                break
            time.sleep(3)
        url = f"{API}/idmapping/uniprotkb/results/{job}"
        params = {"fields": FIELDS, "format": "tsv", "size": 500}
        while url:
            rr = requests.get(url, params=params, timeout=120); rr.raise_for_status()
            params = None
            lines = rr.text.rstrip("\n").split("\n")
            if header is None:
                header = lines[0]
            all_rows += lines[1:]
            link = rr.headers.get("Link", ""); url = None
            if 'rel="next"' in link:
                url = link[link.find("<")+1:link.find(">")]
            print(f"  {len(all_rows)} rows ...", flush=True)
    open(RAW, "w").write(header + "\n" + "\n".join(all_rows) + "\n")

if not os.path.exists(RAW):
    fetch()
else:
    print("Reusing cached uniprot_features.tsv")

df = pd.read_csv(RAW, sep="\t", dtype=str)
print("feature rows:", len(df), "cols:", list(df.columns))

def count(txt, kw):
    return 0 if pd.isna(txt) else str(txt).count(kw)
def ligands(txt):
    if pd.isna(txt):
        return ""
    L = re.findall(r'/ligand="([^"]+)"', str(txt))
    return "; ".join(sorted(set(L)))[:120]
def short(txt, n=160):
    return "" if pd.isna(txt) else re.sub(r"\s+", " ", str(txt))[:n]

col = {c.lower(): c for c in df.columns}
def C(name): return col.get(name)
out = pd.DataFrame({"Protein_ID": df[C("from")] if C("from") else df.iloc[:, 0]})
out["UniProt"] = df[C("entry")] if C("entry") else None
out["n_active_site"] = df[C("active site")].map(lambda t: count(t, "ACT_SITE")) if C("active site") else 0
out["n_binding_site"] = df[C("binding site")].map(lambda t: count(t, "BINDING")) if C("binding site") else 0
out["binding_ligands"] = df[C("binding site")].map(ligands) if C("binding site") else ""
out["n_dna_binding"] = df[C("dna binding")].map(lambda t: count(t, "DNA_BIND")) if C("dna binding") else 0
out["n_ptm"] = (df[C("modified residue")].map(lambda t: count(t, "MOD_RES")) if C("modified residue") else 0)
out["ptm_detail"] = df[C("modified residue")].map(short) if C("modified residue") else ""
out["signal_peptide"] = df[C("signal peptide")].map(lambda t: 1 if not pd.isna(t) and str(t).strip() else 0) if C("signal peptide") else 0
out["n_transmembrane"] = df[C("transmembrane")].map(lambda t: count(t, "TRANSMEM")) if C("transmembrane") else 0
out["subcellular_location"] = df[C("subcellular location [cc]")].map(
    lambda t: short(re.sub(r"SUBCELLULAR LOCATION: ", "", str(t)), 200) if not pd.isna(t) else "") if C("subcellular location [cc]") else ""
# dedupe to one row per protein (richest)
out["_score"] = out[["n_active_site", "n_binding_site", "n_dna_binding", "n_ptm", "n_transmembrane"]].sum(axis=1) \
    + (out.subcellular_location != "").astype(int)
out = out.sort_values("_score", ascending=False).drop_duplicates("Protein_ID").drop(columns="_score")

genes = pd.read_csv(os.path.join(G, "gene_annotation.csv"))[["Gene", "Protein_ID"]]
feat = genes.merge(out, on="Protein_ID", how="left")
# druggability hint: accessible if signal peptide / TM / membrane-extracytoplasmic
feat["Accessibility"] = feat.apply(lambda r: "Surface/secreted" if (r.signal_peptide == 1) else
    ("Membrane" if (r.n_transmembrane or 0) >= 1 else
     ("Extracytoplasmic" if isinstance(r.subcellular_location, str) and
      re.search(r"membrane|secreted|periplasm|cell surface|outer", str(r.subcellular_location), re.I)
      else "Cytoplasmic/unknown")), axis=1)
feat.to_csv(os.path.join(G, "protein_features.csv"), index=False)

con = sqlite3.connect(DB)
feat.to_sql("gene_protein_features", con, if_exists="replace", index=False)
con.execute("CREATE INDEX IF NOT EXISTS ix_feat_gene ON gene_protein_features(Gene)")
reg = pd.read_sql("SELECT * FROM _tables", con)
reg = reg[reg.table_name != "gene_protein_features"]
reg = pd.concat([reg, pd.DataFrame([{"table_name": "gene_protein_features", "n_rows": len(feat),
    "n_cols": feat.shape[1], "description": "Protein-level features from UniProt: active/binding/DNA "
    "sites, PTMs, signal peptide, transmembrane, subcellular location, druggability accessibility."}])],
    ignore_index=True)
reg.to_sql("_tables", con, if_exists="replace", index=False)
con.commit(); con.close()
print(f"\nDONE. protein_features: {len(feat)} genes | with binding site: {(feat.n_binding_site>0).sum()} "
      f"| with PTM: {(feat.n_ptm>0).sum()} | signal peptide: {(feat.signal_peptide==1).sum()} "
      f"| surface/secreted: {(feat.Accessibility=='Surface/secreted').sum()}")
