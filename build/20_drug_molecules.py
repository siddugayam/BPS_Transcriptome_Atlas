#!/usr/bin/env python3
"""
20_drug_molecules.py — add chemical-structure data for the drug catalogue from
PubChem (CID, SMILES, formula, molecular weight, IUPAC name, 2D image URL). Cached.
Output: drug_molecules table + data/drug_targets/drug_molecules.csv
Run from PROJECT ROOT:  python3 BPS_Transcriptome_Atlas/build/20_drug_molecules.py
"""
import os, re, json, sqlite3, time
import requests
import pandas as pd

PKG = os.path.join(os.getcwd(), "BPS_Transcriptome_Atlas")
DB = os.path.join(PKG, "database", "bps_transcriptome.db")
DD = os.path.join(PKG, "data", "drug_targets")
CACHE = os.path.join(DD, "pubchem_cache.json")
PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
con = sqlite3.connect(DB)
drugs = pd.read_sql("SELECT DISTINCT drug FROM drugs", con)

cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}

def query_name(drug):
    # clean for PubChem: drop parentheticals; skip investigational/combo placeholders
    if "investigational" in drug.lower():
        return None
    name = re.sub(r"\s*\(.*?\)\s*", " ", drug).strip()
    name = name.replace("Co-trimoxazole", "Sulfamethoxazole and Trimethoprim")
    return name

def fetch(drug):
    name = query_name(drug)
    if not name:
        return {}
    try:
        cids = requests.get(f"{PUG}/compound/name/{requests.utils.quote(name)}/cids/JSON", timeout=25)
        if cids.status_code != 200:
            return {}
        cid = cids.json()["IdentifierList"]["CID"][0]
        p = requests.get(f"{PUG}/compound/cid/{cid}/property/SMILES,MolecularFormula,MolecularWeight,IUPACName/JSON",
                         timeout=25).json()["PropertyTable"]["Properties"][0]
        return {"pubchem_cid": cid, "smiles": p.get("SMILES"), "formula": p.get("MolecularFormula"),
                "mol_weight": p.get("MolecularWeight"), "iupac_name": p.get("IUPACName"),
                "image_url": f"{PUG}/compound/cid/{cid}/PNG"}
    except Exception as e:
        return {"error": str(e)[:60]}

rows = []
for d in drugs.drug:
    if d not in cache:
        cache[d] = fetch(d); time.sleep(0.3)
    rows.append({"drug": d, **cache[d]})
json.dump(cache, open(CACHE, "w"))

dm = pd.DataFrame(rows)
dm.to_csv(os.path.join(DD, "drug_molecules.csv"), index=False)
dm.to_sql("drug_molecules", con, if_exists="replace", index=False)
con.execute("CREATE INDEX IF NOT EXISTS ix_dm ON drug_molecules(drug)")
reg = pd.read_sql("SELECT * FROM _tables", con); reg = reg[reg.table_name != "drug_molecules"]
reg = pd.concat([reg, pd.DataFrame([{"table_name": "drug_molecules", "n_rows": len(dm), "n_cols": dm.shape[1],
    "description": "Chemical structures for the drug catalogue (PubChem CID, SMILES, formula, MW, 2D image URL)."}])],
    ignore_index=True)
reg.to_sql("_tables", con, if_exists="replace", index=False)
con.commit(); con.close()
got = dm["pubchem_cid"].notna().sum() if "pubchem_cid" in dm else 0
print(f"DONE. drug_molecules: {len(dm)} drugs, {got} with PubChem structure.")
print(dm[[c for c in ["drug", "pubchem_cid", "formula", "mol_weight"] if c in dm.columns]].to_string(index=False))
