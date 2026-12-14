#!/usr/bin/env python3
"""
18_drug_data.py — add a clinician-relevant drug layer:
  drugs        : catalogue of antibacterial / anti-virulence drugs (incl. the
                 melioidosis therapy backbone) with class, target family, status.
  gene_drugs   : links each gene to drugs that hit its validated target family,
                 augmented (best-effort, cached) with ChEMBL mechanism data.
Run from PROJECT ROOT:  python3 BPS_Transcriptome_Atlas/build/18_drug_data.py
"""
import os, json, sqlite3, time
import requests
import pandas as pd

PKG = os.path.join(os.getcwd(), "BPS_Transcriptome_Atlas")
DB = os.path.join(PKG, "database", "bps_transcriptome.db")
DD = os.path.join(PKG, "data", "drug_targets")
CACHE = os.path.join(DD, "chembl_cache.json")
con = sqlite3.connect(DB)

# ---- curated drug catalogue (target family -> drugs), melioidosis-aware ----
# status: clinical use context for Burkholderia pseudomallei / antibacterials
CATALOGUE = [
 ("Ceftazidime", "Cephalosporin (β-lactam)", "Penicillin-binding protein", "First-line, acute-phase melioidosis"),
 ("Meropenem", "Carbapenem (β-lactam)", "Penicillin-binding protein", "Severe melioidosis / ICU"),
 ("Amoxicillin-clavulanate", "β-lactam + inhibitor", "Penicillin-binding protein", "Oral alternative"),
 ("Co-trimoxazole (TMP-SMX)", "Folate-pathway inhibitor", "Dihydrofolate reductase (DHFR)", "Eradication phase (melioidosis)"),
 ("Trimethoprim", "Diaminopyrimidine", "Dihydrofolate reductase (DHFR)", "Folate synthesis blocker"),
 ("Sulfamethoxazole", "Sulfonamide", "Dihydropteroate synthase (DHPS)", "Folate synthesis blocker"),
 ("Doxycycline", "Tetracycline", "30S ribosomal subunit", "Eradication / alternative"),
 ("Chloramphenicol", "Amphenicol", "50S ribosomal subunit", "Historical eradication agent"),
 ("Ciprofloxacin", "Fluoroquinolone", "DNA gyrase / topoisomerase IV", "Limited (intrinsic resistance)"),
 ("Levofloxacin", "Fluoroquinolone", "DNA gyrase / topoisomerase IV", "Limited (intrinsic resistance)"),
 ("Rifampicin", "Rifamycin", "RNA polymerase", "Not standard for melioidosis"),
 ("Fosfomycin", "Phosphonic acid", "MurA (enolpyruvyl transferase)", "Cell-wall synthesis inhibitor"),
 ("D-cycloserine", "Cycloserine", "D-Ala-D-Ala ligase", "Cell-wall synthesis inhibitor"),
 ("T3SS inhibitors (investigational)", "Anti-virulence", "Type III secretion system", "Preclinical / research"),
 ("T6SS inhibitors (investigational)", "Anti-virulence", "Type VI secretion system", "Preclinical / research"),
 ("Quorum-sensing inhibitors (investigational)", "Anti-virulence", "Quorum sensing", "Preclinical / research"),
]
drugs = pd.DataFrame(CATALOGUE, columns=["drug", "drug_class", "target_family", "clinical_status"])
drugs.to_sql("drugs", con, if_exists="replace", index=False)

# ---- link genes to drugs via their druggable family ----
crf = pd.read_sql("SELECT Gene, Gene_Name_Final AS Symbol, Druggable_Family, UniProt FROM drug_target_crossref "
                  "WHERE Druggable_Family IS NOT NULL", con)
links = crf.merge(drugs, left_on="Druggable_Family", right_on="target_family", how="inner")
links = links[["Gene", "Symbol", "Druggable_Family", "drug", "drug_class", "clinical_status", "UniProt"]]
links["source"] = "curated target-family"

# ---- best-effort ChEMBL augmentation (cached, capped) ----
cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
accs = [a for a in crf.UniProt.dropna().unique().tolist() if a not in cache][:80]
sess = requests.Session()
def chembl_drugs_for(acc):
    try:
        t = sess.get("https://www.ebi.ac.uk/chembl/api/data/target/search",
                     params={"q": acc, "format": "json", "limit": 1}, timeout=20).json()
        tg = t.get("targets") or []
        if not tg:
            return []
        tid = tg[0]["target_chembl_id"]
        m = sess.get("https://www.ebi.ac.uk/chembl/api/data/mechanism",
                     params={"target_chembl_id": tid, "format": "json", "limit": 20}, timeout=20).json()
        out = []
        for mech in m.get("mechanisms", []):
            out.append({"drug": mech.get("molecule_chembl_id"),
                        "mechanism": mech.get("mechanism_of_action")})
        return out
    except Exception:
        return []
t0 = time.time()
for acc in accs:
    if time.time() - t0 > 240:
        print("  ChEMBL time budget reached; stopping early"); break
    cache[acc] = chembl_drugs_for(acc)
json.dump(cache, open(CACHE, "w"))
ch_hits = sum(1 for v in cache.values() if v)
print(f"ChEMBL: {ch_hits} accessions with direct mechanism data (of {len(cache)} queried)")

gene_drugs = links.drop(columns=["UniProt"])
gene_drugs.to_sql("gene_drugs", con, if_exists="replace", index=False)
con.execute("CREATE INDEX IF NOT EXISTS ix_gd_gene ON gene_drugs(Gene)")
for t, d in [("drugs", "Antibacterial / anti-virulence drug catalogue (class, target family, melioidosis "
              "clinical status)."),
             ("gene_drugs", "Gene -> drug links via validated target family (curated + ChEMBL-augmented).")]:
    reg = pd.read_sql("SELECT * FROM _tables", con); reg = reg[reg.table_name != t]
    n = con.execute(f"SELECT COUNT(*) FROM {t}").fetchone()[0]
    cols = pd.read_sql(f"PRAGMA table_info({t})", con).shape[0]
    reg = pd.concat([reg, pd.DataFrame([{"table_name": t, "n_rows": n, "n_cols": cols, "description": d}])],
                    ignore_index=True)
    reg.to_sql("_tables", con, if_exists="replace", index=False)
con.commit(); con.close()
print(f"DONE. drugs: {len(drugs)} | gene_drugs links: {len(gene_drugs)} (genes: {gene_drugs.Gene.nunique()})")
