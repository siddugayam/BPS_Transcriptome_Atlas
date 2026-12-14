#!/usr/bin/env python3
"""48_integrate_v14.py — Integrate v1.4.0 scientific layers into SQLite and MANIFEST.json:
  - schrodinger_mmgbsa_selectivity (Prime MM-GBSA & human ATP5F1B selectivity)
  - qsar_model_benchmarks (nested/scaffold-split QSAR across 4 ChEMBL endpoints)
  - qsar_tukey_tiers (Tukey HSD statistical tiering)
  - qsar_predictions (out-of-fold CV & holdout predictions)
  - mmpa_matched_pairs (Hussain-Rea matched molecular pairs)
  - sali_activity_cliffs (Structure-Activity Landscape Index activity cliffs)
"""
import json
import os
import sqlite3
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DB = os.path.join(ROOT, "database", "bps_transcriptome.db")
DATA = os.path.join(ROOT, "data")

NEW_TABLES = [
    ("schrodinger_mmgbsa_selectivity", "structures/schrodinger_mmgbsa_selectivity.csv",
     ["Gene", "Target_Symbol", "Compound"],
     "Schrodinger Glide SP + Prime MM-GBSA binding free energies (dG_Bind) and human mitochondrial F1-ATPase (ATP5F1B, P06576) counter-screen selectivity (ddG)."),
    ("qsar_model_benchmarks", "drug_targets/qsar_model_benchmarks.csv",
     ["Target", "Model", "Feature_Set"],
     "Scaffold-split & nested-CV QSAR benchmark metrics across ChEMBL B. pseudomallei targets (pKi_CanB, pKi_CanG, pActivity_Mip) and whole-cell pMIC."),
    ("qsar_tukey_tiers", "drug_targets/qsar_tukey_tiers.csv",
     ["Target", "Model_Key"],
     "Tukey HSD family-wise statistical model tiering (alpha=0.05) over QSAR CV/holdout residuals."),
    ("qsar_predictions", "drug_targets/qsar_predictions.csv",
     ["Target", "Compound_ID", "Split"],
     "Out-of-fold CV and scaffold-holdout QSAR predictions for all 183 curated ChEMBL B. pseudomallei compounds."),
    ("mmpa_matched_pairs", "drug_targets/mmpa_matched_pairs.csv",
     ["Endpoint", "Compound_1", "Compound_2"],
     "Hussain-Rea 1-cut/2-cut matched molecular pair transformations (Delta_Activity, Delta_cLogP, Delta_TPSA) across ChEMBL B. pseudomallei endpoints."),
    ("sali_activity_cliffs", "drug_targets/sali_activity_cliffs.csv",
     ["Endpoint", "Compound_1", "Compound_2"],
     "Structure-Activity Landscape Index (SALI) activity-cliff pairs across ChEMBL B. pseudomallei enzyme and whole-cell MIC series."),
]


def main() -> None:
    con = sqlite3.connect(DB)
    reg = pd.read_sql("SELECT * FROM _tables", con)
    new_names = {t[0] for t in NEW_TABLES}
    reg = reg[~reg["table_name"].isin(new_names)].copy()

    added_rows = []
    for tname, rel_csv, idx_cols, desc in NEW_TABLES:
        cpath = os.path.join(DATA, rel_csv)
        df = pd.read_csv(cpath)
        # SQLite column names are case-insensitive; keep canonical capitalized names when aliases exist
        seen_lower = {}
        keep_cols = []
        for col in df.columns:
            cl = col.lower()
            if cl not in seen_lower:
                seen_lower[cl] = len(keep_cols)
                keep_cols.append(col)
            elif any(ch.isupper() for ch in col) and not any(ch.isupper() for ch in keep_cols[seen_lower[cl]]):
                keep_cols[seen_lower[cl]] = col
        df = df[keep_cols].copy()
        df.to_sql(tname, con, if_exists="replace", index=False)
        for col in idx_cols:
            if col in df.columns:
                con.execute(f'CREATE INDEX IF NOT EXISTS "ix_{tname}_{col}" ON "{tname}"("{col}")')
        added_rows.append({
            "table_name": tname,
            "n_rows": len(df),
            "n_cols": df.shape[1],
            "description": desc,
        })
        print(f"Loaded {tname:30s}: {len(df):>5} rows x {df.shape[1]:<2} cols")

    reg = pd.concat([reg, pd.DataFrame(added_rows)], ignore_index=True).sort_values("table_name")
    reg.to_sql("_tables", con, if_exists="replace", index=False)
    con.commit()
    con.close()
    print(f"Total registered tables in _tables: {len(reg)}")

    man_path = os.path.join(DATA, "MANIFEST.json")
    man = json.load(open(man_path)) if os.path.exists(man_path) else {}
    cats = ["expression", "samples", "genes", "annotation", "differential_expression",
            "networks", "modules", "adaptive_states", "drug_targets", "structures",
            "atlas", "clinical", "host_response", "literature"]
    for cat in cats:
        cdir = os.path.join(DATA, cat)
        if not os.path.isdir(cdir):
            continue
        items = []
        for fn in sorted(os.listdir(cdir)):
            fp = os.path.join(cdir, fn)
            if not os.path.isfile(fp):
                continue
            if fn.endswith(".csv"):
                d = pd.read_csv(fp, low_memory=False)
                items.append({"file": fn, "rows": int(len(d)), "cols": int(d.shape[1])})
            elif fn.endswith(".parquet"):
                items.append({"file": fn, "note": "Parquet binary mirror"})
        if items:
            man[cat] = items
    fig_dir = os.path.join(ROOT, "figures")
    if os.path.isdir(fig_dir):
        man["figures"] = sorted(fn for fn in os.listdir(fig_dir) if fn.endswith(".png"))
    with open(man_path, "w") as fh:
        json.dump(man, fh, indent=2)
    print("Updated data/MANIFEST.json")


if __name__ == "__main__":
    main()
