#!/usr/bin/env python3
"""
14_rebuild_after_requant.py — swap the re-quantified counts in as canonical and
re-derive QC tiers from the corrected assignment rates.

Run from PROJECT ROOT after 13_requantify.py finishes:
    python3 BPS_Transcriptome_Atlas/build/14_rebuild_after_requant.py

- backs up the old (pre-strand-fix) matrices to *.prestrand.csv
- writes corrected counts/master_counts_matrix.csv and filtered_counts_matrix.csv
- updates Assignment_Rate + QC_Class in metadata/final_master_metadata.csv
After this: re-run DESeq (R) + the analysis pipeline + the package build.
"""
import os, shutil
import pandas as pd

ROOT = os.getcwd()
C = os.path.join(ROOT, "counts")
M = os.path.join(ROOT, "metadata")

master = pd.read_csv(os.path.join(C, "master_counts_matrix.requant.csv"))
qc = pd.read_csv(os.path.join(ROOT, "counts_requant", "requant_qc.csv"))
print("requant master:", master.shape, "| qc rows:", len(qc))

# --- back up & install corrected master ---
old = os.path.join(C, "master_counts_matrix.csv")
if not os.path.exists(os.path.join(C, "master_counts_matrix.prestrand.csv")):
    shutil.copy(old, os.path.join(C, "master_counts_matrix.prestrand.csv"))
master.to_csv(old, index=False)

# --- new assignment rate + QC tier ---
def tier(p):
    return ("Tier_A_Atlas_Ready" if p >= 70 else "Tier_B_Usable" if p >= 30
            else "Tier_C_LowSignal" if p >= 10 else "Tier_D_Host_Associated")
qc["QC_Class_new"] = qc["New_Pct_Assigned"].map(tier)
rate = dict(zip(qc.Sample_ID, qc.New_Pct_Assigned))
tnew = dict(zip(qc.Sample_ID, qc.QC_Class_new))
lay = dict(zip(qc.Sample_ID, qc.Layout))
strand = dict(zip(qc.Sample_ID, qc.Chosen_s))

# --- filtered matrix: samples with usable bacterial signal (>=20% assigned) ---
good = [s for s in master.columns[1:] if rate.get(s, 0) >= 20]
filt = master[["Gene"] + good]
fold = os.path.join(C, "filtered_counts_matrix.csv")
if not os.path.exists(os.path.join(C, "filtered_counts_matrix.prestrand.csv")) and os.path.exists(fold):
    shutil.copy(fold, os.path.join(C, "filtered_counts_matrix.prestrand.csv"))
filt.to_csv(fold, index=False)
print(f"filtered matrix: {filt.shape[1]-1} samples (>=20% assigned) "
      f"vs {pd.read_csv(os.path.join(C,'filtered_counts_matrix.prestrand.csv'),nrows=0).shape[1]-1 if os.path.exists(os.path.join(C,'filtered_counts_matrix.prestrand.csv')) else '?'} before")

# --- update metadata QC columns ---
meta = pd.read_csv(os.path.join(M, "final_master_metadata.csv"))
if "Assignment_Rate_prestrand" not in meta.columns:
    meta["Assignment_Rate_prestrand"] = meta["Assignment_Rate"]
    meta["QC_Class_prestrand"] = meta["QC_Class"]
meta["Assignment_Rate"] = meta["Sample_ID"].map(rate).fillna(meta["Assignment_Rate"])
meta["QC_Class"] = meta["Sample_ID"].map(tnew).fillna(meta["QC_Class"])
meta["Layout_detected"] = meta["Sample_ID"].map(lay)
meta["Strand_setting"] = meta["Sample_ID"].map(strand)
meta.to_csv(os.path.join(M, "final_master_metadata.csv"), index=False)

print("\nQC tier — before → after re-quantification:")
comp = pd.DataFrame({"before": meta.QC_Class_prestrand.value_counts(),
                     "after": meta.QC_Class.value_counts()}).fillna(0).astype(int)
print(comp.to_string())
rescued = meta[(meta.QC_Class_prestrand.isin(["Tier_C_LowSignal", "Tier_D_Host_Associated"])) &
               (meta.QC_Class.isin(["Tier_A_Atlas_Ready", "Tier_B_Usable"]))]
print(f"\nSamples RESCUED from low-signal → usable by the strand fix: {len(rescued)}")
print(f"Mean assignment: {meta.Assignment_Rate_prestrand.mean():.1f}% → {meta.Assignment_Rate.mean():.1f}%")
