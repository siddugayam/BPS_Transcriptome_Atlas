#!/usr/bin/env python3
"""47_qsar_and_mmpa.py — Curate 100% of quantitatively labeled ChEMBL
B. pseudomallei bioactivities (zero downsampling) into a deduplicated
compound-by-endpoint matrix for QSAR benchmarking and MMPA/SALI analysis.

Endpoints:
  - pKi_CanB       (BPS_RS01955, beta-carbonic anhydrase)
  - pKi_CanG       (BPS_RS12120, gamma-carbonic anhydrase)
  - pActivity_Mip  (BPS_RS28695, peptidyl-prolyl cis-trans isomerase Mip)
  - pMIC_WholeCell (organism-level B. pseudomallei MIC converted to molar -log10(M))

Output: data/drug_targets/chembl_qsar_matrix.csv
"""
import math
import os
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
IN_CSV = os.path.join(ROOT, "data", "drug_targets", "chembl_bioactivities.csv")
OUT_CSV = os.path.join(ROOT, "data", "drug_targets", "chembl_qsar_matrix.csv")

ENZYME_MAP = {
    "BPS_RS01955": "pKi_CanB",
    "BPS_RS12120": "pKi_CanG",
    "BPS_RS28695": "pActivity_Mip",
}


def canon_and_mw(smi: str):
    if not isinstance(smi, str) or not smi.strip():
        return None, None
    mol = Chem.MolFromSmiles(smi.strip())
    if mol is None:
        return None, None
    parent = rdMolStandardize.FragmentParent(mol)
    Chem.SanitizeMol(parent)
    return Chem.MolToSmiles(parent, isomericSmiles=True), float(Descriptors.ExactMolWt(parent))


def compute_enzyme_pact(row) -> float | None:
    pv = row.get("pchembl_value")
    if pd.notna(pv):
        return float(pv)
    val = row.get("standard_value")
    units = str(row.get("standard_units") or "").strip()
    if pd.notna(val) and float(val) > 0 and units == "nM":
        return 9.0 - math.log10(float(val))
    return None


def compute_mic_pmic(row, mw: float | None) -> float | None:
    val = row.get("standard_value")
    units = str(row.get("standard_units") or "").strip()
    if pd.isna(val) or float(val) <= 0:
        return None
    val = float(val)
    if units == "nM":
        return 9.0 - math.log10(val)
    if units in ("ug.mL-1", "ug/mL", "mg/L") and mw and mw > 0:
        mic_m = (val * 1e-3) / mw
        return -math.log10(mic_m)
    return None


def main() -> None:
    df = pd.read_csv(IN_CSV)
    records = []
    mol_meta = {}

    for _, row in df.iterrows():
        can_smi, mw = canon_and_mw(row.get("smiles"))
        if not can_smi:
            continue
        cid = str(row.get("molecule_chembl_id") or "").strip()
        if not cid:
            continue
        raw_name = row.get("compound_name")
        cname = str(raw_name).strip() if pd.notna(raw_name) and str(raw_name).strip().lower() not in ("", "nan", "none") else cid
        mol_meta[cid] = {
            "molecule_chembl_id": cid,
            "canonical_smiles": can_smi,
            "compound_name": cname,
        }

        rel = str(row.get("standard_relation") or "=").strip() if pd.notna(row.get("standard_relation")) else "="
        if rel not in ("=", ""):
            continue
        ttype = str(row.get("target_type") or "").strip()
        stype = str(row.get("standard_type") or "").strip()
        gene = str(row.get("Gene") or "").strip()

        if ttype == "SINGLE PROTEIN" and gene in ENZYME_MAP:
            val = compute_enzyme_pact(row)
            if val is not None:
                records.append((cid, ENZYME_MAP[gene], val))
        elif ttype == "ORGANISM" and stype == "MIC":
            val = compute_mic_pmic(row, mw)
            if val is not None:
                records.append((cid, "pMIC_WholeCell", val))

    rec_df = pd.DataFrame(records, columns=["molecule_chembl_id", "endpoint", "value"])
    piv = rec_df.pivot_table(index="molecule_chembl_id", columns="endpoint", values="value", aggfunc="median").reset_index()
    meta_df = pd.DataFrame(list(mol_meta.values()))
    out = meta_df.merge(piv, on="molecule_chembl_id", how="inner")

    cols = ["molecule_chembl_id", "compound_name", "canonical_smiles",
            "pKi_CanB", "pKi_CanG", "pActivity_Mip", "pMIC_WholeCell"]
    for c in cols:
        if c not in out.columns:
            out[c] = None
    out = out[cols].sort_values("molecule_chembl_id").reset_index(drop=True)
    out.to_csv(OUT_CSV, index=False)

    counts = {c: int(out[c].notna().sum()) for c in ["pKi_CanB", "pKi_CanG", "pActivity_Mip", "pMIC_WholeCell"]}
    print(f"Wrote {OUT_CSV}: {len(out)} unique molecules | endpoint counts={counts}")


if __name__ == "__main__":
    main()
