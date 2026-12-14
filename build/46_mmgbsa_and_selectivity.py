#!/usr/bin/env python3
"""46_mmgbsa_and_selectivity.py — Prime MM-GBSA binding free-energy rescoring
and human mitochondrial F1-ATPase (ATP5F1B, P06576) counter-screening for
prioritized B. pseudomallei targets using Schrödinger 2026-3.

Run via:
    /opt/schrodinger2026-3/run python3 build/46_mmgbsa_and_selectivity.py
"""
import os
import re
import shutil
import subprocess
import urllib.request
import numpy as np
import pandas as pd
from schrodinger import structure

SCHROD = "/opt/schrodinger2026-3"
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DATA_STRUCT = os.path.join(ROOT, "data", "structures")
LIG_MAE = os.path.join(DATA_STRUCT, "schrodinger", "atlas_ligands_prep.maegz")
SITEMAP_CSV = os.path.join(DATA_STRUCT, "schrodinger_sitemap.csv")
OUT_CSV = os.path.join(DATA_STRUCT, "schrodinger_mmgbsa_selectivity.csv")
WORK = "/tmp/bps_mmgbsa"

AA3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "HID": "H",
    "HIE": "H", "HIP": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T",
    "TRP": "W", "TYR": "Y", "VAL": "V",
}

TARGETS = [
    ("BPS_RS26365", "sctN", "Q63KG6", "alphafold"),
    ("BPS_RS27110", "bsaS", "Q63K25", "alphafold"),
    ("BPS_RS19195", "tssH", "Q63P32", "alphafold"),
    ("BPS_RS23870", "penA", "3W4P", "pdb"),
    ("HUMAN_ATP5F1B", "ATP5F1B_human", "P06576", "alphafold"),
]


def fetch_pdb(sym: str, acc: str, src_type: str) -> str:
    out_pdb = os.path.join(WORK, f"{sym}_{acc}.pdb")
    if os.path.exists(out_pdb) and os.path.getsize(out_pdb) > 1000:
        return out_pdb
    if src_type == "alphafold":
        urls = [
            f"https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-model_v6.pdb",
            f"https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-model_v4.pdb",
        ]
    else:
        urls = [f"https://files.rcsb.org/download/{acc}.pdb"]
    for url in urls:
        try:
            urllib.request.urlretrieve(url, out_pdb)
            if os.path.getsize(out_pdb) > 1000:
                return out_pdb
        except Exception:
            continue
    raise RuntimeError(f"Failed to download structure for {sym} ({acc})")


def prepare_receptor(sym: str, raw_pdb: str) -> str:
    prep_mae = os.path.join(WORK, f"{sym}_prep.mae")
    if os.path.exists(prep_mae) and os.path.getsize(prep_mae) > 1000:
        return prep_mae
    cmd1 = [
        f"{SCHROD}/utilities/prepwizard", raw_pdb, prep_mae,
        "-noprotassign", "-simplified_pH", "neutral", "-rmsd", "0.30",
        "-JOBNAME", f"prep_{sym}", "-WAIT",
    ]
    subprocess.run(cmd1, cwd=WORK, capture_output=True, text=True)
    if not os.path.exists(prep_mae):
        cmd2 = [
            f"{SCHROD}/utilities/prepwizard", raw_pdb, prep_mae,
            "-noprotassign", "-norefine", "-JOBNAME", f"prep2_{sym}", "-WAIT",
        ]
        subprocess.run(cmd2, cwd=WORK, capture_output=True, text=True, check=True)
    return prep_mae


def find_grid_center(sym: str, prep_mae: str, sm_df: pd.DataFrame) -> tuple:
    if sym == "ATP5F1B_human":
        st = next(structure.StructureReader(prep_mae))
        residues = [r for r in st.residue if r.pdbres.strip() in AA3TO1]
        seq = "".join(AA3TO1[r.pdbres.strip()] for r in residues)
        m = re.search(r"G[A-Z]{4}GKT", seq)
        if not m:
            raise RuntimeError("Walker A motif G....GKT not found in ATP5F1B")
        motif_res = residues[m.start():m.end()]
        pts = [
            a.xyz for r in motif_res for a in r.atom
            if a.pdbname.strip() in ("CA", "N")
        ]
        c = np.mean(pts, axis=0)
        res_nums = f"{motif_res[0].resnum}-{motif_res[-1].resnum}"
        return float(c[0]), float(c[1]), float(c[2]), f"WalkerA_Ploop_{m.group(0)}_{res_nums}"

    if sym == "penA":
        st = next(structure.StructureReader(prep_mae))
        ser_xyz = [
            a.xyz for r in st.residue
            if r.pdbres.strip() == "SER" and r.resnum in (70, 76)
            for a in r.atom if a.pdbname.strip() == "OG"
        ]
        if ser_xyz:
            cx, cy, cz = [float(v) for v in ser_xyz[0]]
            return cx, cy, cz, "Catalytic_Ser70_Pocket"

    row = sm_df[(sm_df["Symbol"] == sym) & (sm_df["Site_Rank"] == 1)].iloc[0]
    return float(row["Center_X"]), float(row["Center_Y"]), float(row["Center_Z"]), str(row["Site_Title"])


def run_glide_and_mmgbsa(gene: str, sym: str, acc: str, prep_mae: str, cx: float, cy: float, cz: float, pocket_name: str) -> list:
    grid_zip = os.path.join(WORK, f"{sym}_grid.zip")
    grid_in = os.path.join(WORK, f"{sym}_grid.in")
    dock_job = f"{sym}_sp_dock"
    dock_in = os.path.join(WORK, f"{dock_job}.in")
    pv_file = os.path.join(WORK, f"{dock_job}_pv.maegz")

    if not (os.path.exists(pv_file) and os.path.getsize(pv_file) > 1000):
        with open(grid_in, "w") as f:
            f.write(f"GRIDFILE {grid_zip}\n")
            f.write(f"RECEP_FILE {prep_mae}\n")
            f.write(f"GRID_CENTER {cx:.3f}, {cy:.3f}, {cz:.3f}\n")
            f.write("INNERBOX 10, 10, 10\n")
            f.write("OUTERBOX 28, 28, 28\n")
        res_g = subprocess.run([f"{SCHROD}/glide", grid_in, "-OVERWRITE", "-WAIT"], cwd=WORK, capture_output=True, text=True)
        if not os.path.exists(grid_zip):
            raise RuntimeError(f"Glide grid failed for {sym}: {res_g.stderr[-300:]}")

        with open(dock_in, "w") as f:
            f.write(f"GRIDFILE {grid_zip}\n")
            f.write(f"LIGANDFILE {LIG_MAE}\n")
            f.write("PRECISION SP\n")
            f.write("POSES_PER_LIG 1\n")
            f.write("POSTDOCK_NPOSE 5\n")
        res_d = subprocess.run(
            [f"{SCHROD}/glide", dock_in, "-HOST", "localhost:12", "-NJOBS", "8", "-OVERWRITE", "-WAIT"],
            cwd=WORK, capture_output=True, text=True,
        )
        if os.path.exists(grid_zip):
            os.remove(grid_zip)
        if not os.path.exists(pv_file):
            raise RuntimeError(f"Glide SP failed for {sym}: {res_d.stderr[-300:]}")

    mm_job = f"mmgbsa_{sym}"
    mm_out = os.path.join(WORK, f"{mm_job}-out.maegz")
    if os.path.exists(mm_out) and os.path.getsize(mm_out) > 1000:
        use_mmgbsa = True
    else:
        res_m = subprocess.run(
            [f"{SCHROD}/prime_mmgbsa", pv_file, "-jobname", mm_job, "-HOST", "localhost:12", "-NJOBS", "12", "-WAIT"],
            cwd=WORK, capture_output=True, text=True,
        )
        use_mmgbsa = res_m.returncode == 0 and os.path.exists(mm_out) and os.path.getsize(mm_out) > 1000
    read_path = mm_out if use_mmgbsa else pv_file
    scoring_method = "Glide_SP + Prime_MMGBSA" if use_mmgbsa else "Glide_SP_only (Prime fallback)"

    sts = list(structure.StructureReader(read_path))
    lig_sts = sts[1:] if len(sts) > 1 else sts
    best_by_cmpd = {}
    for lp in lig_sts:
        cname = str(lp.title).strip()
        if not cname:
            continue
        p = lp.property
        ds = p.get("r_i_docking_score")
        dg = p.get("r_psp_MMGBSA_dG_Bind")
        if ds is None and dg is None:
            continue
        key_score = float(dg) if dg is not None else float(ds)
        prev = best_by_cmpd.get(cname)
        if prev is not None and key_score >= prev["_sort_key"]:
            continue
        best_by_cmpd[cname] = {
            "_sort_key": key_score,
            "Gene": gene,
            "Target_Symbol": sym,
            "Structure_ID": acc,
            "Pocket": pocket_name,
            "Compound": cname,
            "Scoring_Method": scoring_method,
            "Docking_Score_kcal_mol": round(float(ds), 3) if ds is not None else None,
            "Glide_Emodel": round(float(p.get("r_i_glide_emodel", 0.0)), 2),
            "Glide_Energy": round(float(p.get("r_i_glide_energy", 0.0)), 2),
            "MMGBSA_dG_Bind_kcal_mol": round(float(dg), 2) if dg is not None else None,
            "MMGBSA_Coulomb": round(float(p["r_psp_MMGBSA_dG_Bind_Coulomb"]), 2) if "r_psp_MMGBSA_dG_Bind_Coulomb" in p else None,
            "MMGBSA_Lipo": round(float(p["r_psp_MMGBSA_dG_Bind_Lipo"]), 2) if "r_psp_MMGBSA_dG_Bind_Lipo" in p else None,
            "MMGBSA_vdW": round(float(p["r_psp_MMGBSA_dG_Bind_vdW"]), 2) if "r_psp_MMGBSA_dG_Bind_vdW" in p else None,
            "MMGBSA_Solv_GB": round(float(p["r_psp_MMGBSA_dG_Bind_Solv_GB"]), 2) if "r_psp_MMGBSA_dG_Bind_Solv_GB" in p else None,
            "Lig_Strain_kcal_mol": round(float(p["r_psp_Lig_Strain_Energy"]), 2) if "r_psp_Lig_Strain_Energy" in p else None,
        }
    rows = list(best_by_cmpd.values())
    for r in rows:
        r.pop("_sort_key", None)
    return rows


def main() -> None:
    os.makedirs(WORK, exist_ok=True)
    sm_df = pd.read_csv(SITEMAP_CSV)
    all_rows = []
    try:
        for gene, sym, acc, src_type in TARGETS:
            raw_pdb = fetch_pdb(sym, acc, src_type)
            prep_mae = prepare_receptor(sym, raw_pdb)
            cx, cy, cz, pocket_name = find_grid_center(sym, prep_mae, sm_df)
            rows = run_glide_and_mmgbsa(gene, sym, acc, prep_mae, cx, cy, cz, pocket_name)
            all_rows.extend(rows)
            n_mm = sum(1 for r in rows if r["MMGBSA_dG_Bind_kcal_mol"] is not None)
            print(f"{sym:14s} ({acc}): {len(rows)} compounds | MM-GBSA={n_mm} | pocket={pocket_name}")

        df = pd.DataFrame(all_rows)
        human = df[df["Target_Symbol"] == "ATP5F1B_human"][
            ["Compound", "Docking_Score_kcal_mol", "MMGBSA_dG_Bind_kcal_mol"]
        ].rename(columns={
            "Docking_Score_kcal_mol": "Human_ATP5F1B_Docking_kcal_mol",
            "MMGBSA_dG_Bind_kcal_mol": "Human_ATP5F1B_dG_Bind_kcal_mol",
        })
        df = df.merge(human, on="Compound", how="left")
        df["ddG_Selectivity_vs_ATP5F1B"] = (
            df["Human_ATP5F1B_dG_Bind_kcal_mol"] - df["MMGBSA_dG_Bind_kcal_mol"]
        ).round(2)
        df["dDocking_Selectivity_vs_ATP5F1B"] = (
            df["Human_ATP5F1B_Docking_kcal_mol"] - df["Docking_Score_kcal_mol"]
        ).round(3)

        def classify_window(r):
            if r["Target_Symbol"] == "ATP5F1B_human":
                return "Human counter-screen reference"
            ddg = r["ddG_Selectivity_vs_ATP5F1B"]
            if pd.notna(ddg):
                if ddg >= 3.0:
                    return "Selective (ddG >= +3 kcal/mol)"
                if ddg >= 0.0:
                    return "Moderate (0 to +3)"
                return "Off-target risk (< 0)"
            dd = r["dDocking_Selectivity_vs_ATP5F1B"]
            if pd.notna(dd):
                return "Selective (Glide dDock >= +1.0)" if dd >= 1.0 else (
                    "Moderate (0 to +1.0)" if dd >= 0.0 else "Off-target risk (< 0)"
                )
            return "Unclassified"

        df["Selectivity_Window"] = df.apply(classify_window, axis=1)
        df.loc[df["Target_Symbol"] == "ATP5F1B_human", ["ddG_Selectivity_vs_ATP5F1B", "dDocking_Selectivity_vs_ATP5F1B"]] = None
        df = df.sort_values(["Target_Symbol", "MMGBSA_dG_Bind_kcal_mol", "Docking_Score_kcal_mol"], na_position="last")
        df.to_csv(OUT_CSV, index=False)
        print(f"Wrote {OUT_CSV}: {len(df)} rows x {df.shape[1]} cols")
        bact = df[df["Target_Symbol"] != "ATP5F1B_human"]
        print("Selectivity summary:", bact["Selectivity_Window"].value_counts().to_dict())
    finally:
        shutil.rmtree(WORK, ignore_errors=True)


if __name__ == "__main__":
    main()
