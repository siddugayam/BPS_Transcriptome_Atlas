#!/usr/bin/env python3
"""35_resistance_mutations.py — curated, PubMed-verified catalogue of known Burkholderia pseudomallei
antimicrobial-resistance mutations / mechanisms -> table `resistance_mutations`.

Every entry is attributed to a primary study retrieved and verified via PubMed (PMID + DOI stored in
the table). This is the clinically meaningful reference layer the atlas lacked: the specific mutations
and mechanisms that confer resistance in B. pseudomallei, which build/36 then cross-references against
the observed RNA-seq variants.

Sources (PubMed-verified): Chirakul 2018 Sci Rep (10.1038/s41598-018-28843-7); Bugrysheva 2017 AAC
(10.1128/AAC.00010-17); Tian 2024 Drug Resist Updat (10.1016/j.drup.2024.101121); Randall 2016 AAC
(10.1128/AAC.02444-15); Podnecky 2017 mBio (10.1128/mBio.01357-17); Rhodes 2018 Microbiology
(10.1099/mic.0.000691); Podin 2013 AAC (10.1128/AAC.01842-13); Kumar 2008 Trans R Soc Trop Med Hyg
(10.1016/S0035-9203(08)70032-4); McCurdy 2022 Microbiol Spectr (10.1128/spectrum.00903-22).

Run:  /home/beerus/anaconda3/envs/pubtools/bin/python build/35_resistance_mutations.py
"""
import os, sqlite3
import pandas as pd

BASE = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DB = os.path.join(BASE, "database", "bps_transcriptome.db")

REFS = {  # refkey -> (pmid, doi, short citation)
 "chirakul2018":  ("30006637", "10.1038/s41598-018-28843-7", "Chirakul et al. 2018, Sci Rep 8:10652"),
 "bugrysheva2017":("28396541", "10.1128/AAC.00010-17",      "Bugrysheva et al. 2017, Antimicrob Agents Chemother 61:e00010-17"),
 "tian2024":      ("39018660", "10.1016/j.drup.2024.101121", "Tian et al. 2024, Drug Resist Updat 76:101121"),
 "randall2016":   ("26711764", "10.1128/AAC.02444-15",      "Randall et al. 2016, Antimicrob Agents Chemother 60:1509"),
 "podnecky2017":  ("28874476", "10.1128/mBio.01357-17",     "Podnecky et al. 2017, mBio 8:e01357-17"),
 "rhodes2018":    ("30024368", "10.1099/mic.0.000691",      "Rhodes et al. 2018, Microbiology 164:1156"),
 "podin2013":     ("24145517", "10.1128/AAC.01842-13",      "Podin et al. 2013, Antimicrob Agents Chemother 58:162"),
 "kumar2008":     ("19121677", "10.1016/S0035-9203(08)70032-4","Kumar et al. 2008, Trans R Soc Trop Med Hyg 102:S145"),
 "mccurdy2022":   ("35972245", "10.1128/spectrum.00903-22", "McCurdy et al. 2022, Microbiol Spectr 10:e00903-22"),
}

# locus tags already resolved from the atlas genes table
LT = {"penA": "BPS_RS23870", "gyrA": "BPS_RS13525", "folP": "BPS_RS07190", "folA": "BPS_RS13300",
      "amrA": "BPS_RS09580", "amrB": "BPS_RS09575", "amrR": "BPS_RS09585", "bpeE": "BPS_RS20225",
      "bpeEF-oprC": "BPS_RS20225", "bpeB": "BPS_RS04295", "ceoR": "BPS_RS20215",
      "bpeT": "BPS_RS20215", "bpeS": "BPS_RS03845", "ptr1": "BPS_RS18745"}

# gene, drug, drug_class, mechanism_type, change, effect, evidence, refkey
M = [
 ("penA", "Ceftazidime", "Beta-lactam (cephalosporin)", "Target beta-lactamase point mutation", "D240G",
  "Expands PenA substrate spectrum; confers ceftazidime resistance", "Clinical isolate; verified in strain Bp82", "bugrysheva2017"),
 ("penA", "Ceftazidime", "Beta-lactam (cephalosporin)", "Target beta-lactamase point mutation", "P174L",
  "Novel PenA allele conferring ceftazidime resistance", "Clinical isolate (China)", "tian2024"),
 ("penA", "Amoxicillin-clavulanate; Imipenem", "Beta-lactam (penicillin/carbapenem)", "Target beta-lactamase point mutation", "T147A",
  "Raises amoxicillin-clavulanate and imipenem MIC (first carbapenem link for penA)", "Clinical isolate; verified in Bp82", "bugrysheva2017"),
 ("penA", "Ceftazidime", "Beta-lactam", "Target beta-lactamase point mutation", "V261I",
  "penA point mutation in extensively beta-lactam-resistant strain Bp1651", "Genomic (Bp1651)", "bugrysheva2017"),
 ("penA", "Ceftazidime; Meropenem", "Beta-lactam", "Promoter mutation -> overexpression", "nlpD1-penA promoter G->A (anti-termination)",
  "Constitutive PenA overexpression -> extended beta-lactam resistance", "Experimental", "chirakul2018"),
 ("penA", "Ceftazidime", "Beta-lactam", "Gene duplication / amplification", "penA amplification",
  "Increased PenA gene dosage -> ceftazidime resistance", "Experimental", "chirakul2018"),
 ("penA", "Ceftazidime", "Beta-lactam", "Target beta-lactamase (mechanism overview)", "PenA critical-residue / expression mutations",
  "Point mutations affecting expression or critical residues of PenA are the commonest ceftazidime-resistance route", "Review/mechanism", "randall2016"),
 ("ftsI (PBP3)", "Ceftazidime", "Beta-lactam", "Target deletion", "Penicillin-binding protein 3 (ftsI) deletion",
  "Loss of the ceftazidime target PBP3 -> ceftazidime resistance", "Clinical isolate", "chirakul2018"),
 ("bpeT", "Co-trimoxazole; Doxycycline", "Folate inhibitor / tetracycline", "Efflux up-regulation (LysR regulator mutation)", "bpeT C-terminal effector-binding-domain mutations",
  "Constitutive BpeEF-OprC efflux -> trimethoprim and doxycycline resistance", "Clinical & lab isolates", "podnecky2017"),
 ("bpeS", "Co-trimoxazole (TMP-SMX)", "Folate inhibitor", "Efflux up-regulation (LysR regulator mutation)", "bpeS DNA-binding / effector-domain mutations",
  "Constitutive BpeEF-OprC overexpression -> co-trimoxazole (trimethoprim + sulfamethoxazole) resistance", "Lab-selected & clinical", "podnecky2017"),
 ("bpeEF-oprC", "Doxycycline; Co-trimoxazole; Chloramphenicol", "Multiple", "Constitutive RND efflux", "BpeEF-OprC constitutive expression",
  "Multidrug efflux of doxycycline, trimethoprim and chloramphenicol", "Experimental", "rhodes2018"),
 ("bpeEF-oprC", "Ciprofloxacin", "Fluoroquinolone", "RND efflux", "BpeEF-OprC efflux of fluoroquinolones",
  "Efflux compromises ciprofloxacin; fluoroquinolones are not recommended in melioidosis", "Experimental", "mccurdy2022"),
 ("folA (DHFR)", "Trimethoprim", "Folate inhibitor", "Target point mutation", "folA (dihydrofolate reductase) mutation",
  "Reduced trimethoprim binding; contributes mainly when BpeEF-OprC is absent", "Genomic / experimental", "podnecky2017"),
 ("ptr1", "Co-trimoxazole", "Folate inhibitor", "Contributing target mutation", "ptr1 (pterin reductase) mutations",
  "Contribute to co-trimoxazole resistance alongside bpeT/bpeS", "Lab-selected", "podnecky2017"),
 ("folP (DHPS)", "Sulfamethoxazole", "Folate inhibitor", "Drug target (context)", "folP (dihydropteroate synthase)",
  "Sulfonamide target enzyme; folate-pathway resistance context", "Context", "podnecky2017"),
 ("amrB (AmrAB-OprA)", "Gentamicin; Aminoglycosides; Macrolides", "Aminoglycoside / macrolide", "Intrinsic RND efflux", "AmrAB-OprA efflux (loss-of-function amrB -> susceptibility)",
  "AmrAB-OprA mediates intrinsic aminoglycoside & macrolide resistance; amrB mutation restores susceptibility", "Clinical isolates (Sarawak ST881/997)", "podin2013"),
 ("amrR", "Aminoglycosides; Macrolides", "Aminoglycoside / macrolide", "Efflux regulator", "amrR (TetR-family regulator of amrAB-oprA)",
  "Regulates AmrAB-OprA efflux expression", "Expression study", "kumar2008"),
 ("gyrA", "Ciprofloxacin", "Fluoroquinolone", "Target QRDR (general) + efflux-dominated in BPS", "gyrA QRDR; BPS fluoroquinolone resistance chiefly efflux-mediated",
  "gyrA QRDR is the general fluoroquinolone-resistance mechanism; in B. pseudomallei resistance is dominated by BpeEF-OprC efflux", "Context", "mccurdy2022"),
]

con = sqlite3.connect(DB); cur = con.cursor()


def resolve(gene):
    sym = gene.split()[0].split("(")[0].strip()
    if sym in LT: return LT[sym]
    r = cur.execute("SELECT Gene FROM genes WHERE lower(Gene_Name_Final)=lower(?) OR lower(Gene_Name)=lower(?)",
                    (sym, sym)).fetchone()
    if r: return r[0]
    if "PBP3" in gene or sym.lower() == "ftsi":
        r = cur.execute("SELECT Gene FROM genes WHERE Product LIKE '%penicillin-binding protein 3%' "
                        "OR Product LIKE '%FtsI%' OR Product LIKE '%peptidoglycan%transpeptidase%' LIMIT 1").fetchone()
        if r: return r[0]
    return ""


rows = []
for gene, drug, dclass, mech, change, effect, evidence, rk in M:
    pmid, doi, cite = REFS[rk]
    rows.append(dict(gene=gene, locus_tag=resolve(gene), drug=drug, drug_class=dclass,
                     mechanism_type=mech, change=change, effect=effect, evidence=evidence,
                     pmid=pmid, doi=doi, reference=cite, source="Curated (PubMed-verified)"))
df = pd.DataFrame(rows, columns=["gene", "locus_tag", "drug", "drug_class", "mechanism_type",
                                 "change", "effect", "evidence", "pmid", "doi", "reference", "source"])
cur.close(); cur = con.cursor()
df.to_sql("resistance_mutations", con, if_exists="replace", index=False)
cur.execute("CREATE INDEX IF NOT EXISTS ix_resmut_locus ON resistance_mutations(locus_tag)")
cur.execute("CREATE INDEX IF NOT EXISTS ix_resmut_drug ON resistance_mutations(drug)")

# register in _tables
try:
    reg = pd.read_sql("SELECT * FROM _tables", con); reg = reg[reg.table_name != "resistance_mutations"]
    ncol = pd.read_sql("PRAGMA table_info(resistance_mutations)", con).shape[0]
    reg = pd.concat([reg, pd.DataFrame([{"table_name": "resistance_mutations", "n_rows": len(df), "n_cols": ncol,
        "description": "Curated, PubMed-verified known B. pseudomallei antimicrobial-resistance mutations/mechanisms "
                       "(gene, locus tag, drug, mechanism, specific change, effect, evidence, PMID+DOI)."}])],
        ignore_index=True)
    reg.to_sql("_tables", con, if_exists="replace", index=False)
except Exception as e:
    print("  (_tables registry update skipped:", e, ")")

con.commit()
mapped = df[df.locus_tag != ""].shape[0]
print(f"resistance_mutations: {len(df)} curated entries, {mapped} mapped to a locus tag, "
      f"{df.pmid.nunique()} unique PubMed references, {df.drug.nunique()} drug groups")
print("  unmapped genes:", sorted(set(df[df.locus_tag == ''].gene)))
con.close()
