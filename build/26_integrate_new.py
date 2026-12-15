#!/usr/bin/env python3
"""
26_integrate_new.py — fold the 39 newly-aligned BPS samples (counts_new/*.txt)
into the canonical count matrices and metadata, classified by study:
  PRJNA638918 -> Stress_Response ;  PRJNA1290286 -> Mutant_Study
Then the standard rebuild (DESeq + pipeline + package) regenerates everything for
the enlarged 212-sample atlas.   Run from PROJECT ROOT.
"""
import os, glob, shutil
import numpy as np
import pandas as pd

ROOT = os.getcwd()
C, M = os.path.join(ROOT, "counts"), os.path.join(ROOT, "metadata")
NEW = os.path.join(ROOT, "counts_new")
STUDY_CLASS = {"PRJNA638918": "Stress_Response", "PRJNA1290286": "Mutant_Study"}
run2study = dict(zip(pd.read_csv("/tmp/job1_runs.csv").run_accession,
                     pd.read_csv("/tmp/job1_runs.csv").study_accession))
nm = pd.read_csv("/tmp/new_meta.csv").set_index("run_accession")

txts = sorted(glob.glob(os.path.join(NEW, "*.txt")))
txts = [t for t in txts if not t.endswith(".summary")]
print(f"new count files: {len(txts)}")
cols, qc, qc_tot, qc_ass = [], {}, {}, {}
for t in txts:
    run = os.path.basename(t).replace(".txt", "")
    d = pd.read_csv(t, sep="\t", comment="#")
    cols.append(d.iloc[:, [0, -1]].set_axis(["Gene", run], axis=1).set_index("Gene"))
    s = {}
    for ln in open(t + ".summary"):
        if "\t" in ln and not ln.startswith("Status"):
            k, v = ln.split("\t"); s[k] = int(v)
    tot = sum(s.values()); qc_tot[run] = tot; qc_ass[run] = s.get("Assigned", 0)
    qc[run] = round(100*s.get("Assigned", 0)/tot, 2) if tot else 0
newmat = pd.concat(cols, axis=1).reset_index()
print(f"new matrix: {newmat.shape}; mean assignment {pd.Series(qc).mean():.1f}%")

# ---- merge into master + filtered (back up once) ----
master = pd.read_csv(os.path.join(C, "master_counts_matrix.csv"))
if not os.path.exists(os.path.join(C, "master_counts_matrix.pre212.csv")):
    shutil.copy(os.path.join(C, "master_counts_matrix.csv"), os.path.join(C, "master_counts_matrix.pre212.csv"))
add = [r for r in newmat.columns if r != "Gene" and r not in master.columns]
master = master.merge(newmat[["Gene"] + add], on="Gene", how="left")
master.to_csv(os.path.join(C, "master_counts_matrix.csv"), index=False)
filt = pd.read_csv(os.path.join(C, "filtered_counts_matrix.csv"))
keep = [r for r in add if qc.get(r, 0) >= 20]
filt = filt.merge(newmat[["Gene"] + keep], on="Gene", how="left")
filt.to_csv(os.path.join(C, "filtered_counts_matrix.csv"), index=False)
print(f"master: +{len(add)} -> {master.shape[1]-1} samples; filtered +{len(keep)} -> {filt.shape[1]-1}")

# ---- append metadata rows (final_master + comparison_ready) ----
def tier(p): return ("Tier_A_Atlas_Ready" if p >= 70 else "Tier_B_Usable" if p >= 30
                     else "Tier_C_LowSignal" if p >= 10 else "Tier_D_Host_Associated")
for fn, is_cmp in [("final_master_metadata.csv", False), ("comparison_ready_metadata.csv", True)]:
    md = pd.read_csv(os.path.join(M, fn))
    tmpl = {sc: md[md.Study_Class == sc].iloc[0].to_dict() for sc in set(STUDY_CLASS.values()) if (md.Study_Class == sc).any()}
    rows = []
    for run in add:
        sc = STUDY_CLASS[run2study[run]]
        er = nm.loc[run] if run in nm.index else pd.Series(dtype=object)
        tot_r = float(qc_tot.get(run, 0)) if "qc_tot" in globals() else np.nan
        ass_r = float(qc_ass.get(run, 0)) if "qc_ass" in globals() else np.nan
        base = {c: None for c in md.columns}
        base.update({
            "Sample_ID": run, "run_accession": run, "study_accession": run2study[run],
            "experiment_accession": er.get("experiment_accession"),
            "sample_accession": er.get("sample_accession"),
            "Study_Class": sc, "Assignment_Rate": qc.get(run, 0), "QC_Class": tier(qc.get(run, 0)),
            "Assigned": ass_r, "Total_Reads": tot_r,
            "Layout": "PE" if str(er.get("library_layout", "PAIRED")).upper() == "PAIRED" else "SE",
            "scientific_name": str(er.get("scientific_name") or "Burkholderia pseudomallei"),
            "library_strategy": str(er.get("library_strategy") or "RNA-Seq"),
            "library_source": er.get("library_source"),
            "library_selection": er.get("library_selection"),
            "instrument_platform": er.get("instrument_platform"),
            "instrument_model": er.get("instrument_model"),
            "fastq_ftp": er.get("fastq_ftp"),
            "sample_title": str(er.get("sample_title") or sc),
            "study_title": str(er.get("study_title") or er.get("experiment_title") or "")[:120],
        })
        if is_cmp:
            base["Host_State"] = "NonHost"
        rows.append(base)
    out = pd.concat([md, pd.DataFrame(rows)[md.columns]], ignore_index=True)
    out.to_csv(os.path.join(M, fn), index=False)
    print(f"{fn}: {len(md)} -> {len(out)} rows")
print("\nDONE integrating new samples. Now run: SKIP_SWAP=1 bash BPS_Transcriptome_Atlas/build/run_rebuild.sh")
