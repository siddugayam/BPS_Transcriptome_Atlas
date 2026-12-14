#!/usr/bin/env python3
"""
11_sample_design.py — enrich sample metadata with host / specimen / experimental
design so users can see infection source and whether a study has controls.

Fetches expanded ENA attributes, derives Host_Organism, Specimen_Context,
Isolation_Source, Sample_Role (Case/Control/Comparison), Perturbation, Antibiotic;
updates the `samples` table and builds a `study_design` table.
"""
import os, re, sqlite3, io
import requests
import pandas as pd

PKG = os.path.join(os.getcwd(), "BPS_Transcriptome_Atlas")
DB = os.path.join(PKG, "database", "bps_transcriptome.db")
ENA = os.path.join(PKG, "data", "samples", "ena_attributes.csv")
con = sqlite3.connect(DB)
samples = pd.read_sql("SELECT * FROM samples", con)

# ---- fetch expanded ENA attributes per study ---------------------------
FIELDS = ("run_accession,sample_title,sample_description,experiment_title,host,"
          "host_body_site,isolation_source,tissue_type,host_status,collection_date")
if os.path.exists(ENA):
    ena = pd.read_csv(ENA, dtype=str)
else:
    ena = pd.DataFrame(columns=["run_accession"])
missing_runs = set(samples["Sample_ID"]) - set(ena["run_accession"])
if missing_runs:
    missing_studies = sorted(samples[samples["Sample_ID"].isin(missing_runs)]["study_accession"].dropna().unique())
    frames = [ena] if len(ena) else []
    for st in missing_studies:
        try:
            r = requests.get("https://www.ebi.ac.uk/ena/portal/api/filereport",
                             params={"accession": st, "result": "read_run", "fields": FIELDS,
                                     "format": "tsv"}, timeout=60)
            if r.status_code == 200 and "\t" in r.text:
                sub = pd.read_csv(io.StringIO(r.text), sep="\t", dtype=str)
                sub = sub[sub["run_accession"].isin(set(samples["Sample_ID"]))]
                frames.append(sub)
                print(f"  {st}: {len(sub)} runs")
        except Exception as e:
            print(f"  {st} failed: {e}")
    ena = pd.concat(frames, ignore_index=True).drop_duplicates("run_accession") if frames else ena
    ena.to_csv(ENA, index=False)
print("ENA attributes:", ena.shape)

# merge by run_accession (== Sample_ID here)
key = "run_accession"
ena = ena.rename(columns={key: "Sample_ID"})
df = samples.merge(ena.drop(columns=[c for c in ena.columns
                    if c in samples.columns and c != "Sample_ID"], errors="ignore"),
                   on="Sample_ID", how="left")

def blob(r):
    return " ".join(str(r.get(c) or "") for c in
                    ["sample_title", "sample_description", "study_title", "experiment_title",
                     "host", "isolation_source", "tissue_type", "host_body_site", "Study_Class"]).lower()

ANTIBIOTICS = ["ceftazidime", "meropenem", "imipenem", "doxycycline", "tetracycline",
               "ciprofloxacin", "trimethoprim", "sulfamethoxazole", "co-trimoxazole",
               "amoxicillin", "chloramphenicol", "gentamicin", "kanamycin", "colistin",
               "azithromycin", "ceftriaxone", "piperacillin", "antibiotic"]

def derive(r):
    t = blob(r); sc = str(r.get("Study_Class") or "")
    # host organism
    if re.search(r"\b(mouse|mice|murine|mus musculus|in vivo|in-vivo)\b", t):
        host = "Mouse"
    elif re.search(r"\b(human|homo sapiens|clinical|patient|hhs|serum)\b", t):
        host = "Human"
    else:
        host = "None (in-vitro)"
    # specimen / context
    if "Mouse_Infection" in sc or re.search(r"infected (mice|mouse)|in vivo", t):
        ctx = "In-vivo infection (mouse)"
    elif "Human_Associated" in sc or re.search(r"clinical|human host|hhs|serum", t):
        ctx = "Clinical / human-associated"
    elif "Biofilm" in sc or "biofilm" in t:
        ctx = "Biofilm"
    elif re.search(r"delet|knock\s?out|mutant|transposon|\bwt\b|wild[- ]?type|::|Δ|delta", t):
        ctx = "Genetic mutant (in-vitro)"
    elif "Stress" in sc or re.search(r"stress|acid|oxidativ|h2o2|osmotic|salt|heat|iron|anaerob|hypoxi|starv", t):
        ctx = "Stress condition (in-vitro)"
    else:
        ctx = "Pure culture (in-vitro)"
    # antibiotic
    abx = next((a for a in ANTIBIOTICS if a in t), None)
    # perturbation
    if abx:
        pert = "antibiotic"
    elif ctx.startswith("In-vivo") or ctx.startswith("Clinical"):
        pert = "infection"
    elif ctx.startswith("Genetic"):
        pert = "gene_deletion"
    elif ctx == "Biofilm":
        pert = "biofilm"
    elif ctx.startswith("Stress"):
        pert = "stress"
    else:
        pert = "none"
    # role: control vs case — evaluate sample-specific text ONLY (not study_title / Study_Class)
    stxt = " ".join(str(r.get(c) or "") for c in
                    ["sample_title", "sample_description", "experiment_title", "isolation_source"]).lower()
    sdesc = (str(r.get("sample_description") or "") + " " + str(r.get("experiment_title") or "")).lower()
    is_ctrl = bool(re.search(r"\bwt\b|wild[- ]?type|wildtype|\bparent\b|\bcontrol\b|untreated|absence of treatment|"
                             r"\bmock\b|uninfected|reference|\bt0\b|\b0\s?h\b|time\s?0|no treatment|"
                             r"unstressed|empty vector|planktonic|soil media|soil extract|"
                             r"\bk96243_wt\b|\b1026b_wt\b|\bbp82wt\b|^wt[_\s-]|[_\s-]wt$|[_\s-]wt[_\s\d]", stxt))
    is_case = bool(re.search(r"delet|knock\s?out|\bmutant\b|transposon|::|Δ|delta[a-z0-9_]|insertion|over[- ]?express|"
                             r"infected mice|isolated in mouse|mouse lung|during treatment|presence of treatment|"
                             r"nitrate|nitrite|levofloxacin|meropenem|ceftazidime|human plasma|\bhhs\b|human serum|"
                             r"acidic|oxidative|nitrosative|iron|hypoxi|anaerob|starv|osmotic|heat|bile", stxt))
    if "vs" in str(r.get("sample_title") or "").lower() and sdesc.strip():
        is_ctrl = bool(re.search(r"\bwt\b|wild[- ]?type|bp82\s*wt", sdesc)) and not bool(re.search(r"delta|mutant|delet", sdesc))
        is_case = bool(re.search(r"delta|mutant|delet", sdesc))
    if is_ctrl and not is_case:
        role = "Control / reference"
    elif is_case and not is_ctrl:
        role = "Case / perturbed"
    elif is_ctrl and is_case:
        role = "Case / perturbed" if abx or re.search(r"nitrate|nitrite|treated|challenged", stxt) else "Control / reference"
    else:
        role = "Comparison group"
    iso = str(r.get("isolation_source") or r.get("host") or "").strip() or None
    return pd.Series({"Host_Organism": host, "Specimen_Context": ctx,
                      "Isolation_Source": iso, "Sample_Role": role,
                      "Perturbation": pert, "Antibiotic": abx})

der = df.apply(derive, axis=1)
out = pd.concat([df[["Sample_ID"]], der], axis=1)
# write back into samples
sm = samples.merge(out, on="Sample_ID", how="left")
sm.to_sql("samples", con, if_exists="replace", index=False)
for c in ["Sample_ID", "study_accession", "Study_Class", "QC_Tier", "Host_Organism", "Specimen_Context"]:
    con.execute(f'CREATE INDEX IF NOT EXISTS idx_samples_{c} ON samples("{c}")')
con.commit()

# ---- study design summary ---------------------------------------------
sm2 = sm.copy()
g = sm2.groupby("study_accession")
design = g.agg(
    n_samples=("Sample_ID", "size"),
    study_title=("study_title", "first"),
    context=("Specimen_Context", lambda s: ";".join(sorted(set(s.dropna())))),
    host=("Host_Organism", lambda s: ";".join(sorted(set(s.dropna())))),
    n_control=("Sample_Role", lambda s: int((s == "Control / reference").sum())),
    n_case=("Sample_Role", lambda s: int((s == "Case / perturbed").sum())),
    perturbations=("Perturbation", lambda s: ";".join(sorted(set(s.dropna())))),
    antibiotics=("Antibiotic", lambda s: ";".join(sorted(set(s.dropna())))),
).reset_index()
design["has_controls"] = (design.n_control > 0) & (design.n_case > 0)
design["comparable"] = design.has_controls
design.to_sql("study_design", con, if_exists="replace", index=False)
con.commit()

# registry
reg = pd.read_sql("SELECT * FROM _tables", con)
reg = reg[~reg.table_name.isin(["study_design"])]
reg = pd.concat([reg, pd.DataFrame([{"table_name": "study_design", "n_rows": len(design),
    "n_cols": design.shape[1], "description": "Per-study experimental design: context, host, "
    "control vs case counts, perturbations, antibiotics, comparability."}])], ignore_index=True)
reg.to_sql("_tables", con, if_exists="replace", index=False)
con.commit(); con.close()

print("\nHost organism:\n", sm.Host_Organism.value_counts().to_string())
print("\nSpecimen context:\n", sm.Specimen_Context.value_counts().to_string())
print("\nSample role:\n", sm.Sample_Role.value_counts().to_string())
print(f"\nStudies with controls (comparable): {int(design.comparable.sum())}/{len(design)}")
print(design[design.comparable][["study_accession", "context", "n_control", "n_case"]].to_string(index=False))
