#!/usr/bin/env python3
"""29_drug_likeness.py — add physicochemical / drug-likeness properties (PubChem)
to drug_molecules: XLogP, H-bond donors/acceptors, rotatable bonds, TPSA, and a
Lipinski Rule-of-5 pass/violation count. Cached."""
import os, json, sqlite3, time
import requests
import pandas as pd

PKG = os.path.join(os.getcwd(), "BPS_Transcriptome_Atlas")
DB = os.path.join(PKG, "database", "bps_transcriptome.db")
CACHE = os.path.join(PKG, "data", "drug_targets", "pubchem_props.json")
con = sqlite3.connect(DB)
dm = pd.read_sql("SELECT * FROM drug_molecules", con)
cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
PROPS = "MolecularWeight,XLogP,HBondDonorCount,HBondAcceptorCount,RotatableBondCount,TPSA"
for cid in dm.pubchem_cid.dropna().astype(int).unique():
    k = str(cid)
    if k in cache:
        continue
    try:
        r = requests.get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/{PROPS}/JSON", timeout=25)
        cache[k] = r.json()["PropertyTable"]["Properties"][0] if r.status_code == 200 else {}
    except Exception:
        cache[k] = {}
    time.sleep(0.25)
json.dump(cache, open(CACHE, "w"))

def get(cid, key):
    if pd.isna(cid):
        return None
    return cache.get(str(int(cid)), {}).get(key)
for col, key in [("XLogP", "XLogP"), ("HBD", "HBondDonorCount"), ("HBA", "HBondAcceptorCount"),
                 ("RotBonds", "RotatableBondCount"), ("TPSA", "TPSA")]:
    dm[col] = dm.pubchem_cid.map(lambda c: get(c, key))

def lipinski(r):
    if pd.isna(r.pubchem_cid):
        return None
    v = 0
    mw = pd.to_numeric(r.mol_weight, errors="coerce")
    if pd.notna(mw) and mw > 500: v += 1
    if pd.notna(r.XLogP) and r.XLogP > 5: v += 1
    if pd.notna(r.HBD) and r.HBD > 5: v += 1
    if pd.notna(r.HBA) and r.HBA > 10: v += 1
    return v
dm["Lipinski_violations"] = dm.apply(lipinski, axis=1)
dm["Drug_like"] = dm.Lipinski_violations.map(lambda v: None if pd.isna(v) else (v <= 1))
dm.to_sql("drug_molecules", con, if_exists="replace", index=False)
dm.to_csv(os.path.join(PKG, "data", "drug_targets", "drug_molecules.csv"), index=False)
con.commit(); con.close()
print(f"DONE. drug-likeness added for {dm.XLogP.notna().sum()} drugs.")
print(dm[dm.pubchem_cid.notna()][["drug", "mol_weight", "XLogP", "HBD", "HBA", "Lipinski_violations", "Drug_like"]].to_string(index=False))
