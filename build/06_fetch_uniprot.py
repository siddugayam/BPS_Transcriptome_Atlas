#!/usr/bin/env python3
"""
06_fetch_uniprot.py — map every gene's RefSeq protein (WP_*) to UniProtKB and
pull rich functional annotation + cross-reference IDs. Output:
    data/genes/uniprot_raw.tsv   (one row per mapped protein)

Uses the UniProt ID-mapping REST API (RefSeq_Protein -> UniProtKB), paginated.
"""
import os, time, sys
import requests
import pandas as pd

PKG = os.path.join(os.getcwd(), "BPS_Transcriptome_Atlas")
GENES = os.path.join(PKG, "data", "genes", "gene_annotation.csv")
OUT = os.path.join(PKG, "data", "genes", "uniprot_raw.tsv")
API = "https://rest.uniprot.org"
FIELDS = ("accession,id,gene_primary,gene_names,protein_name,ec,cc_function,"
          "go_id,go_p,go_f,go_c,xref_kegg,xref_string,xref_pfam,xref_interpro,"
          "xref_chembl,xref_drugbank,xref_pdb,keyword,protein_existence,length")

def submit(ids):
    r = requests.post(f"{API}/idmapping/run",
                      data={"from": "RefSeq_Protein", "to": "UniProtKB", "ids": ",".join(ids)},
                      timeout=60)
    r.raise_for_status()
    return r.json()["jobId"]

def wait(job, tries=60):
    for _ in range(tries):
        s = requests.get(f"{API}/idmapping/status/{job}", timeout=60)
        j = s.json()
        st = j.get("jobStatus")
        if st == "FINISHED" or "results" in j or "failedIds" in j:
            return
        if st in ("RUNNING", "NEW", None):
            time.sleep(3); continue
        time.sleep(3)
    raise RuntimeError("idmapping timed out")

def fetch_all(job):
    url = f"{API}/idmapping/uniprotkb/results/{job}"
    params = {"fields": FIELDS, "format": "tsv", "size": 500}
    rows, header = [], None
    while url:
        r = requests.get(url, params=params, timeout=120); r.raise_for_status()
        params = None  # subsequent pages carry full URL
        lines = r.text.rstrip("\n").split("\n")
        if header is None:
            header = lines[0]; rows.extend(lines[1:])
        else:
            rows.extend(lines[1:])
        link = r.headers.get("Link", "")
        url = None
        if 'rel="next"' in link:
            url = link[link.find("<")+1:link.find(">")]
        print(f"  fetched {len(rows)} rows ...", flush=True)
    return header, rows

def main():
    genes = pd.read_csv(GENES)
    ids = sorted(genes["Protein_ID"].dropna().astype(str).unique())
    ids = [i for i in ids if i and i != "nan"]
    print(f"Mapping {len(ids)} RefSeq proteins -> UniProtKB ...", flush=True)
    # batch in chunks (be gentle); UniProt handles large jobs but chunk for safety
    CHUNK = 5000
    header, all_rows = None, []
    for i in range(0, len(ids), CHUNK):
        chunk = ids[i:i+CHUNK]
        job = submit(chunk); print(f" job {job} for {len(chunk)} ids", flush=True)
        wait(job)
        h, rows = fetch_all(job)
        header = header or h
        all_rows.extend(rows)
    with open(OUT, "w") as f:
        f.write(header + "\n" + "\n".join(all_rows) + "\n")
    df = pd.read_csv(OUT, sep="\t")
    print(f"DONE. {len(df)} UniProt rows -> {OUT}")
    print("Non-empty: EC %d | Function %d | Pfam %d | ChEMBL %d | DrugBank %d" % (
        df['EC number'].notna().sum(), df['Function [CC]'].notna().sum(),
        df['Pfam'].notna().sum(), df.get('ChEMBL', pd.Series(dtype=str)).notna().sum(),
        df.get('DrugBank', pd.Series(dtype=str)).notna().sum()))

if __name__ == "__main__":
    main()
