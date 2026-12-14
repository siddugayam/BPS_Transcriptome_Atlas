#!/usr/bin/env python3
"""
40_clinical_and_pharmacology.py — harvest ClinicalTrials.gov melioidosis /
Burkholderia pseudomallei studies and PubChem / FDA pharmacology & GHS safety
monographs for the BPS Transcriptome Atlas drug & probe catalogue. Cached.

Outputs:
  - data/clinical/clinical_pharmacology_cache.json
  - data/clinical/clinical_trials.csv        (-> SQLite table `clinical_trials`)
  - data/clinical/drug_fda_pharmacology.csv  (-> SQLite table `drug_fda_pharmacology`)

Run from repo root:
  python3 build/40_clinical_and_pharmacology.py
  python3 build/40_clinical_and_pharmacology.py --csv-only
"""
import argparse
import json
import os
import re
import sqlite3
import time
import urllib.parse

import pandas as pd
import requests

BASE = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DB = os.path.join(BASE, "database", "bps_transcriptome.db")
CLIN_DIR = os.path.join(BASE, "data", "clinical")
CACHE = os.path.join(CLIN_DIR, "clinical_pharmacology_cache.json")

CT_API = "https://clinicaltrials.gov/api/v2/studies"
PUG_REST = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
PUG_VIEW = "https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound"

CT_COLS = [
    "nct_id",
    "brief_title",
    "overall_status",
    "phase",
    "study_type",
    "enrollment",
    "start_date",
    "completion_date",
    "lead_sponsor",
    "countries",
    "interventions",
    "matched_atlas_drugs",
    "primary_outcome",
    "has_results",
    "brief_summary",
    "trial_url",
]

PHARMA_COLS = [
    "compound",
    "atlas_drug",
    "pubchem_cid",
    "formula",
    "mol_weight",
    "fda_indications",
    "mechanism_of_action",
    "pharmacodynamics",
    "ghs_safety_summary",
    "trade_names",
    "pubchem_url",
]

ATLAS_DRUG_PATTERNS = [
    ("Ceftazidime", [r"\bceftazidime\b"]),
    ("Meropenem", [r"\bmeropenem\b"]),
    ("Imipenem", [r"\bimipenem\b"]),
    ("Amoxicillin-clavulanate", [r"\bamoxicillin[\s\-/]*clavulanate\b", r"\bco[\-\s]?amoxiclav\b", r"\baugmentin\b"]),
    ("Avibactam", [r"\bavibactam\b"]),
    ("Co-trimoxazole (TMP-SMX)", [r"\bco[\-\s]?trimoxazole\b", r"\bcotrimoxazole\b", r"\btmp[\-\s/]*smx\b"]),
    ("Trimethoprim", [r"\btrimethoprim\b", r"\bco[\-\s]?trimoxazole\b"]),
    ("Sulfamethoxazole", [r"\bsulfamethoxazole\b", r"\bco[\-\s]?trimoxazole\b"]),
    ("Doxycycline", [r"\bdoxycycline\b"]),
    ("Chloramphenicol", [r"\bchloramphenicol\b"]),
    ("Ciprofloxacin", [r"\bciprofloxacin\b"]),
    ("Levofloxacin", [r"\blevofloxacin\b"]),
    ("Finafloxacin", [r"\bfinafloxacin\b"]),
    ("Rifampicin", [r"\brifampicin\b", r"\brifampin\b"]),
    ("Fosfomycin", [r"\bfosfomycin\b"]),
    ("D-cycloserine", [r"\bcycloserine\b"]),
    ("Fusidic acid (ARV-1801)", [r"\barv[\-\s]?1801\b", r"\bacg[\-\s]?701\b", r"\bfusidic\s+acid\b", r"\bsodium\s+fusidate\b"]),
]

COMPOUND_CATALOG = [
    ("Ceftazidime", "Ceftazidime", 5481173, "C22H22N6O7S2", 546.60,
     "First-line IV cephalosporin for acute-phase melioidosis"),
    ("Meropenem", "Meropenem", 441130, "C17H25N3O5S", 383.46,
     "First-line IV carbapenem for severe/ICU and neuromelioidosis"),
    ("Imipenem", "Imipenem (schrodinger_admet)", 104838, "C12H17N3O4S", 299.35,
     "IV carbapenem active against B. pseudomallei (clinical comparator)"),
    ("Amoxicillin-clavulanate", "Amoxicillin-clavulanate", 23665637, "C24H27KN4O10S", 602.70,
     "Second-line oral eradication / step-down beta-lactam + PenA inhibitor combination"),
    ("Amoxicillin", "Amoxicillin-clavulanate (Amoxicillin component)", 33613, "C16H19N3O5S", 365.40,
     "Aminopenicillin component of co-amoxiclav; inactivated alone by B. pseudomallei PenA"),
    ("Clavulanic acid", "Amoxicillin-clavulanate (Clavulanic_acid component)", 5280980, "C8H9NO5", 199.16,
     "Mechanism-based PenA Class A beta-lactamase inhibitor partner in co-amoxiclav"),
    ("Avibactam", "Avibactam (schrodinger_admet; PenA DBO inhibitor)", 9835049, "C7H11N3O6S", 265.25,
     "Diazabicyclooctane beta-lactamase inhibitor restoring ceftazidime activity against PenA variants"),
    ("Co-trimoxazole (TMP-SMX)", "Co-trimoxazole (TMP-SMX)", 358641, "C24H29N7O6S", 543.60,
     "Standard-of-care oral eradication-phase regimen (12-20 weeks) and post-exposure prophylaxis"),
    ("Trimethoprim", "Trimethoprim", 5578, "C14H18N4O3", 290.32,
     "Dihydrofolate reductase (FolA) inhibitor; synergistic bactericidal partner in TMP-SMX"),
    ("Sulfamethoxazole", "Sulfamethoxazole", 5329, "C10H11N3O3S", 253.28,
     "Dihydropteroate synthase (FolP) inhibitor; folate pathway partner in TMP-SMX"),
    ("Doxycycline", "Doxycycline", 54671203, "C22H24N2O8", 444.44,
     "Second-line oral eradication agent when TMP-SMX is contraindicated"),
    ("Chloramphenicol", "Chloramphenicol", 5959, "C11H12Cl2N2O5", 323.13,
     "Historical 4-drug melioidosis regimen component; limited by bone-marrow toxicity and BpeEF-OprC efflux"),
    ("Ciprofloxacin", "Ciprofloxacin", 2764, "C17H18FN3O3", 331.35,
     "Fluoroquinolone with high clinical failure rates in melioidosis due to BpeEF-OprC efflux"),
    ("Levofloxacin", "Levofloxacin", 149096, "C18H20FN3O4", 361.37,
     "Fluoroquinolone comparator used in transcriptomic perturbation studies; limited clinical efficacy"),
    ("Finafloxacin", "Finafloxacin (clinical comparator)", 11567473, "C20H19FN4O4", 398.40,
     "Investigational acidic-pH-enhanced fluoroquinolone evaluated against intracellular B. pseudomallei"),
    ("Rifampicin", "Rifampicin", 135398735, "C43H58N4O12", 822.95,
     "RpoB RNA polymerase inhibitor; high MICs preclude standard monotherapy in melioidosis"),
    ("Fosfomycin", "Fosfomycin", 446987, "C3H7O4P", 138.06,
     "MurA cell-wall synthesis inhibitor explored for synergy with carbapenems/cephalosporins"),
    ("D-cycloserine", "D-cycloserine", 6234, "C3H6N2O2", 102.09,
     "Alr/Ddl peptidoglycan precursor inhibitor included in atlas cell-wall target panel"),
    ("Fusidic acid (ARV-1801)", "Fusidic acid (ARV-1801; Phase 2 NCT05105035)", 3000226, "C31H48O6", 516.70,
     "Elongation factor G (FusA) inhibitor evaluated as oral ARV-1801 adjunct in Phase 2 melioidosis trial NCT05105035"),
    ("ATP", "ATP (schrodinger_admet endogenous control)", 5957, "C10H16N5O13P3", 507.18,
     "Endogenous nucleotide substrate benchmark for docking against virulence ATPases (SctN, BsaS, TssH)"),
    ("ADP", "ADP (schrodinger_admet endogenous control)", 6022, "C10H15N5O10P2", 427.20,
     "Endogenous hydrolysis product benchmark for virulence secretion ATPase active sites"),
    ("AMP-PNP", "AMP-PNP (schrodinger_admet ATPase probe)", 33113, "C10H17N6O12P3", 506.20,
     "Non-hydrolyzable beta,gamma-imidoadenosine 5'-triphosphate competitive ATPase probe"),
    ("INP0007", "T3SS inhibitors (investigational) [INP0007]", 135604310, "C14H10BrN3O4", 364.15,
     "Salicylidene acylhydrazide preclinical anti-virulence inhibitor targeting Gram-negative T3SS"),
    ("SE-1_Hydroxyquinoline", "T3SS inhibitors (investigational) [SE-1_Hydroxyquinoline]", None, "C17H14N4OS", 322.38,
     "Hydroxyquinoline-thiosemicarbazone preclinical scaffold docked against T3SS SctN/BsaS ATPases"),
    ("CB-5083", "T6SS inhibitors (investigational) [CB-5083]", 73051434, "C24H23N5O2", 413.50,
     "Oral AAA+ ATPase (p97/VCP) clinical-stage scaffold repurposed in silico as T6SS ClpV/TssH ATPase probe"),
    ("DBeQ", "T6SS inhibitors (investigational) [DBeQ]", 676352, "C22H20N4", 340.43,
     "Reversible quinazoline AAA+ ATPase inhibitor docked as T6SS TssH catalytic pocket probe"),
    ("Quercetin", "Quorum-sensing inhibitors (investigational) [Quercetin]", 5280343, "C15H10O7", 302.23,
     "Dietary polyphenolic flavonoid studied as bacterial ATPase and quorum-sensing/biofilm modulator"),
]


def clean_text(txt: str, max_len: int = 1200) -> str:
    if not txt:
        return ""
    txt = re.sub(r"<[^>]+>", "", txt)
    txt = re.sub(r"\[([LAF]\d+(?:,\s*[LAF]\d+)*)\]", "", txt)
    txt = re.sub(r"\\([\[\]])", r"\1", txt)
    txt = re.sub(r"\[([A-Za-z0-9\-\s/βα]+)\]", r"\1", txt)
    txt = re.sub(r"\s*/EXPL THER/\s*", " ", txt)
    txt = re.sub(r"\s+", " ", txt).strip()
    if len(txt) > max_len:
        cut = txt[:max_len].rsplit(". ", 1)[0]
        txt = (cut + ".") if len(cut) > max_len // 2 else (txt[:max_len].rstrip() + "...")
    return txt


def fetch_clinical_trials_live() -> list[dict]:
    fields = (
        "NCTId,BriefTitle,OfficialTitle,OverallStatus,Phase,StudyType,"
        "EnrollmentCount,StartDate,CompletionDate,LeadSponsorName,LocationCountry,"
        "ArmsInterventionsModule,OutcomesModule,BriefSummary,ResultsFirstPostDate,HasResults"
    )
    studies_by_nct = {}
    for cond in ["melioidosis", "Burkholderia pseudomallei"]:
        params = {"query.cond": cond, "fields": fields, "pageSize": 100, "countTotal": "true"}
        resp = requests.get(CT_API, params=params, timeout=30)
        resp.raise_for_status()
        for st in resp.json().get("studies", []):
            nct = st["protocolSection"]["identificationModule"]["nctId"]
            if nct not in studies_by_nct:
                studies_by_nct[nct] = st
        time.sleep(1.0)

    records = []
    for nct in sorted(studies_by_nct.keys()):
        st = studies_by_nct[nct]
        ps = st.get("protocolSection", {})
        idm = ps.get("identificationModule", {})
        stm = ps.get("statusModule", {})
        dsm = ps.get("designModule", {})
        spm = ps.get("sponsorCollaboratorsModule", {})
        aim = ps.get("armsInterventionsModule", {})
        ocm = ps.get("outcomesModule", {})
        clm = ps.get("contactsLocationsModule", {})
        dcm = ps.get("descriptionModule", {})

        phases = dsm.get("phases", [])
        study_type = dsm.get("studyType", "")
        phases_clean = ["Not Applicable" if p == "NA" else p for p in phases]
        phase_str = "; ".join(phases_clean) if phases_clean else ("Observational" if study_type == "OBSERVATIONAL" else "Not Applicable")
        enrollment = dsm.get("enrollmentInfo", {}).get("count")
        countries = sorted({loc.get("country", "").strip() for loc in clm.get("locations", []) if loc.get("country")})

        intr_items = []
        blob_parts = [idm.get("briefTitle", ""), idm.get("officialTitle", "")]
        for intr in aim.get("interventions", []):
            itype, iname = intr.get("type", "OTHER"), intr.get("name", "").strip()
            if iname:
                intr_items.append(f"{itype}: {iname}")
            if itype in ("DRUG", "BIOLOGICAL"):
                blob_parts.extend([iname, intr.get("description", "")])
        for arm in aim.get("armGroups", []):
            if arm.get("type") in ("EXPERIMENTAL", "ACTIVE_COMPARATOR"):
                blob_parts.extend([arm.get("label", ""), arm.get("description", "")])

        blob = " ".join(blob_parts)
        matched = [d for d, pats in ATLAS_DRUG_PATTERNS if any(re.search(p, blob, re.I) for p in pats)]

        prim_outcomes = []
        for po in ocm.get("primaryOutcomes", []):
            m = clean_text(po.get("measure", ""), 300)
            tf = clean_text(po.get("timeFrame", ""), 80)
            if m:
                prim_outcomes.append(f"{m} ({tf})" if tf else m)

        records.append({
            "nct_id": nct,
            "brief_title": clean_text(idm.get("briefTitle", ""), 300),
            "official_title": clean_text(idm.get("officialTitle", ""), 500),
            "overall_status": stm.get("overallStatus", ""),
            "phase": phase_str,
            "study_type": study_type,
            "enrollment": int(enrollment) if enrollment is not None else None,
            "start_date": stm.get("startDateStruct", {}).get("date", ""),
            "completion_date": stm.get("completionDateStruct", {}).get("date", ""),
            "lead_sponsor": clean_text(spm.get("leadSponsor", {}).get("name", ""), 200),
            "countries": "; ".join(countries),
            "interventions": "; ".join(intr_items) if intr_items else "Observational (non-interventional)",
            "matched_atlas_drugs": "; ".join(matched),
            "primary_outcome": "; ".join(prim_outcomes[:2]),
            "has_results": bool(st.get("hasResults", False) or stm.get("resultsFirstPostDateStruct", {}).get("date")),
            "brief_summary": clean_text(dcm.get("briefSummary", ""), 900),
            "trial_url": f"https://clinicaltrials.gov/study/{nct}",
        })
    return records


def _find_sections(secs, heading):
    out = []
    for s in secs or []:
        if s.get("TOCHeading") == heading:
            out.append(s)
        out.extend(_find_sections(s.get("Section", []), heading))
    return out


def _extract_heading(rec, headings, max_len=900):
    if not rec:
        return ""
    secs = rec.get("Section", [])
    chunks = []
    for h in headings:
        for sec in _find_sections(secs, h):
            for inf in sec.get("Information", []):
                for swm in inf.get("Value", {}).get("StringWithMarkup", []):
                    t = clean_text(swm.get("String", ""), max_len=max_len)
                    if t and len(t) > 12 and t not in chunks:
                        chunks.append(t)
        if chunks:
            break
    return clean_text(" ".join(chunks[:2]), max_len=max_len)


def _extract_ghs(rec):
    if not rec:
        return ""
    ghs_secs = _find_sections(rec.get("Section", []), "GHS Classification")
    if ghs_secs:
        g = ghs_secs[0]
        signal, pictos, h_stmts = "", [], []
        for inf in g.get("Information", []):
            nm, val = inf.get("Name", ""), inf.get("Value", {})
            if nm == "Signal":
                for swm in val.get("StringWithMarkup", []):
                    if swm.get("String", "").strip():
                        signal = swm["String"].strip()
            elif nm == "Pictogram(s)":
                for swm in val.get("StringWithMarkup", []):
                    for mk in swm.get("Markup", []):
                        ex = mk.get("Extra", "").strip()
                        if ex and ex not in pictos:
                            pictos.append(ex)
            elif nm == "GHS Hazard Statements":
                for swm in val.get("StringWithMarkup", []):
                    hs = re.sub(r"\s*\[.*?\]\s*$", "", swm.get("String", "").strip())
                    hs = re.sub(r"\s*\(\d+(\.\d+)?%\)", "", hs)
                    if hs and hs not in h_stmts:
                        h_stmts.append(hs)
        parts = []
        if signal:
            parts.append(f"Signal: {signal}")
        if pictos:
            parts.append(f"Pictograms: {', '.join(pictos)}")
        if h_stmts:
            parts.append("; ".join(h_stmts[:5]))
        if parts:
            return clean_text(" | ".join(parts), 650)
    return _extract_heading(rec, ["Hazards Summary"], max_len=500)


def fetch_pharmacology_live() -> list[dict]:
    cids = [str(c[2]) for c in COMPOUND_CATALOG if c[2]]
    cid_csv = ",".join(cids)
    pr_resp = requests.get(
        f"{PUG_REST}/compound/cid/{cid_csv}/property/MolecularFormula,MolecularWeight/JSON", timeout=30
    ).json()
    props_by_cid = {int(x["CID"]): x for x in pr_resp.get("PropertyTable", {}).get("Properties", [])}
    sy_resp = requests.get(f"{PUG_REST}/compound/cid/{cid_csv}/synonyms/JSON", timeout=30).json()
    syns_by_cid = {int(x["CID"]): x.get("Synonym", []) for x in sy_resp.get("InformationList", {}).get("Information", [])}

    rows = []
    for comp, atlas_drug, cid, fb_formula, fb_mw, role_ctx in COMPOUND_CATALOG:
        rec = None
        if cid:
            r = requests.get(f"{PUG_VIEW}/{cid}/JSON", timeout=30)
            if r.status_code == 200:
                rec = r.json().get("Record")
            time.sleep(0.25)
        pr = props_by_cid.get(cid, {}) if cid else {}
        formula = pr.get("MolecularFormula") or fb_formula
        mw = float(pr["MolecularWeight"]) if pr.get("MolecularWeight") else fb_mw
        indications = _extract_heading(rec, ["Drug Indication", "Therapeutic Uses"]) or role_ctx
        moa = _extract_heading(rec, ["Mechanism of Action", "Record Description"]) or role_ctx
        pd_txt = _extract_heading(rec, ["Pharmacodynamics", "MeSH Pharmacological Classification", "Record Description"]) or role_ctx
        ghs = _extract_ghs(rec) or "No Harmonized/ECHA GHS classification posted in PubChem."
        syns = [s for s in syns_by_cid.get(cid, [])[:10] if not re.match(r"^[\d\-]+$", s)] if cid else []
        rows.append({
            "compound": comp,
            "atlas_drug": atlas_drug,
            "pubchem_cid": cid,
            "formula": formula,
            "mol_weight": round(mw, 2) if mw is not None else None,
            "fda_indications": indications,
            "mechanism_of_action": moa,
            "pharmacodynamics": pd_txt,
            "ghs_safety_summary": ghs,
            "trade_names": "; ".join(syns[:5]),
            "pubchem_url": f"https://pubchem.ncbi.nlm.nih.gov/compound/{cid}" if cid else "",
        })
    return rows


def main():
    ap = argparse.ArgumentParser(description="Build clinical_trials and drug_fda_pharmacology CSVs and SQLite tables.")
    ap.add_argument("--csv-only", action="store_true", help="Write CSVs only without modifying SQLite database.")
    ap.add_argument("--refresh", action="store_true", help="Re-query live ClinicalTrials.gov and PubChem APIs.")
    args = ap.parse_args()

    os.makedirs(CLIN_DIR, exist_ok=True)
    if os.path.exists(CACHE) and not args.refresh:
        cache = json.load(open(CACHE, encoding="utf-8"))
        ct_rows = cache["clinical_trials"]
        ph_rows = cache["drug_fda_pharmacology"]
    else:
        ct_rows = fetch_clinical_trials_live()
        ph_rows = fetch_pharmacology_live()
        cache = {
            "metadata": {
                "sources": [
                    "ClinicalTrials.gov REST API v2 (conditions: melioidosis, Burkholderia pseudomallei)",
                    "NCBI PubChem PUG-REST & PUG-View (Drug & Medication, Pharmacology, GHS Safety)",
                ],
                "n_clinical_trials": len(ct_rows),
                "n_pharmacology_monographs": len(ph_rows),
            },
            "clinical_trials": ct_rows,
            "drug_fda_pharmacology": ph_rows,
        }
        with open(CACHE, "w", encoding="utf-8") as f:
            json.dump(cache, f, indent=2, ensure_ascii=False)

    ct_df = pd.DataFrame(ct_rows)[CT_COLS]
    ct_df["enrollment"] = pd.Series(ct_df["enrollment"], dtype="Int64")

    ph_df = pd.DataFrame(ph_rows)[PHARMA_COLS]
    ph_df["pubchem_cid"] = pd.Series(ph_df["pubchem_cid"], dtype="Int64")

    ct_csv = os.path.join(CLIN_DIR, "clinical_trials.csv")
    ph_csv = os.path.join(CLIN_DIR, "drug_fda_pharmacology.csv")
    ct_df.to_csv(ct_csv, index=False)
    ph_df.to_csv(ph_csv, index=False)
    print(f"Wrote {ct_csv} ({len(ct_df)} rows, {ct_df.shape[1]} cols)")
    print(f"Wrote {ph_csv} ({len(ph_df)} rows, {ph_df.shape[1]} cols)")

    if args.csv_only:
        print("DONE (--csv-only: SQLite database left untouched).")
        return

    con = sqlite3.connect(DB)
    ct_df.to_sql("clinical_trials", con, if_exists="replace", index=False)
    ph_df.to_sql("drug_fda_pharmacology", con, if_exists="replace", index=False)
    con.execute("CREATE INDEX IF NOT EXISTS ix_ct_nct ON clinical_trials(nct_id)")
    con.execute("CREATE INDEX IF NOT EXISTS ix_ct_status ON clinical_trials(overall_status)")
    con.execute("CREATE INDEX IF NOT EXISTS ix_dfp_compound ON drug_fda_pharmacology(compound)")
    con.execute("CREATE INDEX IF NOT EXISTS ix_dfp_cid ON drug_fda_pharmacology(pubchem_cid)")

    try:
        reg = pd.read_sql("SELECT * FROM _tables", con)
        reg = reg[~reg.table_name.isin(["clinical_trials", "drug_fda_pharmacology"])]
        new_entries = pd.DataFrame([
            {
                "table_name": "clinical_trials",
                "n_rows": len(ct_df),
                "n_cols": ct_df.shape[1],
                "description": (
                    "ClinicalTrials.gov melioidosis & B. pseudomallei studies (NCT ID, status, phase, enrollment, "
                    "sponsor, endemic countries, interventions, matched atlas drugs, primary outcomes, summary)."
                ),
            },
            {
                "table_name": "drug_fda_pharmacology",
                "n_rows": len(ph_df),
                "n_cols": ph_df.shape[1],
                "description": (
                    "PubChem & FDA pharmacology and GHS safety monographs for 27 atlas antibacterial drugs, "
                    "beta-lactamase inhibitors, clinical trial comparators, and anti-virulence probes."
                ),
            },
        ])
        reg = pd.concat([reg, new_entries], ignore_index=True)
        reg.to_sql("_tables", con, if_exists="replace", index=False)
    except Exception as exc:
        print(f"  (_tables registry update skipped: {exc})")

    con.commit()
    con.close()
    print(f"DONE. Loaded clinical_trials ({len(ct_df)}) and drug_fda_pharmacology ({len(ph_df)}) into SQLite.")


if __name__ == "__main__":
    main()
