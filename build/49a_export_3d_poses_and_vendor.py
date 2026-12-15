#!/usr/bin/env python3
"""49a_export_3d_poses_and_vendor.py — Bundle offline vendor libraries
(3Dmol.js + KaTeX) and pre-packaged 3D protein / co-crystal / Glide SP docked
pose chunks under site/vendor/ and site/struct3d/ so the static web portal
renders 3D docked complexes, binding-site surfaces, and H-bond contacts with
zero CDN dependency.

Run via:
    /opt/schrodinger2026-3/run python3 build/49a_export_3d_poses_and_vendor.py
"""
import json
import math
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
MMGBSA_CSV = os.path.join(DATA_STRUCT, "schrodinger_mmgbsa_selectivity.csv")
SITE = os.path.join(ROOT, "site")
VENDOR_DIR = os.path.join(SITE, "vendor")
STRUCT3D_DIR = os.path.join(SITE, "struct3d")
REF_VENDOR = "/tmp/miRBioGenAtlas_ref/docs/vendor"
WORK = "/tmp/bps_pose_export"

AA3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "HID": "H",
    "HIE": "H", "HIP": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T",
    "TRP": "W", "TYR": "Y", "VAL": "V",
}

DOCK_TARGETS = [
    ("BPS_RS26365", "sctN", "Q63KG6", "alphafold"),
    ("BPS_RS27110", "bsaS", "Q63K25", "alphafold"),
    ("BPS_RS19195", "tssH", "Q63P32", "alphafold"),
    ("BPS_RS23870", "penA", "3W4P", "pdb"),
    ("HUMAN_ATP5F1B", "ATP5F1B_human", "P06576", "alphafold"),
]

EXTRA_STRUCTURES = [
    ("BPS_RS19125", "tssL", "Q63P44", "alphafold", "T6SS-1 inner-membrane DotU/TssL subunit (SiteMap Dscore 1.003)"),
    ("BPS_RS26400", "sctV", "Q63KF9", "alphafold", "T3SS-1 export apparatus gate SctV (SiteMap Dscore 0.947)"),
    ("BPS_RS27105", "bsaT", "Q63K26", "alphafold", "Bsa T3SS-3 needle/translocon chaperone BsaT (Foldseek resolved)"),
    ("BPS_RS26940", "tssI", "A5PM34", "alphafold", "T6SS DUF4150/PAAR spike tip protein TssI"),
    ("BPS_RS30235", "tssI_VgrG", "A0A0H3HZW6", "alphafold", "T6SS VgrG spike protein TssI"),
    ("BPS_RS23870", "PDB_9JSE", "9JSE", "pdb", "PenA class-A beta-lactamase co-crystal with taniborbactam"),
    ("BPS_RS25500", "PDB_9HPW", "9HPW", "pdb", "OXA-57 class-D carbapenemase acyl-enzyme complex with meropenem"),
    ("BPS_RS14770", "PDB_8JTO", "8JTO", "pdb", "Outer-membrane porin Omp38 complex with ceftazidime"),
]


def copy_vendor_assets() -> None:
    os.makedirs(VENDOR_DIR, exist_ok=True)
    if os.path.isdir(REF_VENDOR):
        for item in os.listdir(REF_VENDOR):
            src = os.path.join(REF_VENDOR, item)
            dst = os.path.join(VENDOR_DIR, item)
            if os.path.isdir(src):
                if os.path.exists(dst):
                    shutil.rmtree(dst)
                shutil.copytree(src, dst)
            else:
                shutil.copy2(src, dst)
        print("Copied offline vendor assets from", REF_VENDOR)
    else:
        raise RuntimeError(f"Reference vendor folder not found: {REF_VENDOR}")


def fetch_raw_pdb(key: str, acc: str, src_type: str) -> str:
    out_pdb = os.path.join(WORK, f"{key}_{acc}.pdb")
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
    raise RuntimeError(f"Could not download {key} ({acc})")


def strip_pdb_heavy_atoms(pdb_path: str, keep_chains=("A", "")) -> str:
    """Keep ATOM and non-water HETATM heavy-atom lines on primary chain for compact WebGL transfer."""
    chosen_chain = None
    lines = []
    with open(pdb_path, "r", encoding="utf-8", errors="ignore") as f:
        for ln in f:
            if ln.startswith("ENDMDL"):
                break
            if not (ln.startswith("ATOM  ") or ln.startswith("HETATM")):
                continue
            resname = ln[17:20].strip()
            if resname in ("HOH", "WAT", "DOD"):
                continue
            elem = ln[76:78].strip().upper()
            aname = ln[12:16].strip().upper()
            if elem == "H" or (not elem and aname.startswith("H")):
                continue
            ch = ln[21:22].strip()
            if chosen_chain is None and ln.startswith("ATOM  "):
                chosen_chain = ch
            if chosen_chain and ch and ch != chosen_chain:
                continue
            lines.append(ln.rstrip("\n"))
    lines.append("END")
    return "\n".join(lines) + "\n"


def extract_ca_trace(pdb_text: str) -> list:
    """Return compact C-alpha trace [[resnum, aa1, x, y, z, bfactor], ...] for 2D contact maps & sequence tracks."""
    trace = []
    seen = set()
    for ln in pdb_text.splitlines():
        if not ln.startswith("ATOM  "):
            continue
        if ln[12:16].strip() != "CA":
            continue
        try:
            resnum = int(ln[22:26].strip())
            if resnum in seen:
                continue
            seen.add(resnum)
            aa = AA3TO1.get(ln[17:20].strip(), "X")
            x = round(float(ln[30:38]), 2)
            y = round(float(ln[38:46]), 2)
            z = round(float(ln[46:54]), 2)
            bf = round(float(ln[60:66]), 1)
            trace.append([resnum, aa, x, y, z, bf])
        except Exception:
            continue
    return trace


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
            raise RuntimeError("Walker A motif not found in ATP5F1B")
        motif_res = residues[m.start():m.end()]
        pts = [a.xyz for r in motif_res for a in r.atom if a.pdbname.strip() in ("CA", "N")]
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


def dock_and_export_target(gene: str, sym: str, acc: str, src_type: str, sm_df: pd.DataFrame, mm_df: pd.DataFrame) -> dict:
    raw_pdb = fetch_raw_pdb(sym, acc, src_type)
    prep_mae = prepare_receptor(sym, raw_pdb)
    cx, cy, cz, pocket_name = find_grid_center(sym, prep_mae, sm_df)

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
        subprocess.run([f"{SCHROD}/glide", grid_in, "-OVERWRITE", "-WAIT"], cwd=WORK, capture_output=True, text=True, check=True)

        with open(dock_in, "w") as f:
            f.write(f"GRIDFILE {grid_zip}\n")
            f.write(f"LIGANDFILE {LIG_MAE}\n")
            f.write("PRECISION SP\n")
            f.write("POSES_PER_LIG 1\n")
            f.write("POSTDOCK_NPOSE 5\n")
        subprocess.run(
            [f"{SCHROD}/glide", dock_in, "-HOST", "localhost:4", "-NJOBS", "4", "-OVERWRITE", "-WAIT"],
            cwd=WORK, capture_output=True, text=True, check=True,
        )

    sts = list(structure.StructureReader(pv_file))
    rec_st = sts[0]
    rec_pdb_tmp = os.path.join(WORK, f"{sym}_rec_out.pdb")
    rec_st.write(rec_pdb_tmp)
    # Preserve AlphaFold B-factors (pLDDT) from raw_pdb where residue numbers align
    raw_stripped = strip_pdb_heavy_atoms(raw_pdb)
    rec_stripped = raw_stripped if src_type == "alphafold" else strip_pdb_heavy_atoms(rec_pdb_tmp)
    ca_trace = extract_ca_trace(rec_stripped)

    # Build receptor heavy-atom spatial table for fast ligand-receptor contact & H-bond extraction
    rec_heavy = []
    for a in rec_st.atom:
        if a.element == "H":
            continue
        resname = a.pdbres.strip()
        if resname in ("HOH", "WAT"):
            continue
        rec_heavy.append((a.xyz[0], a.xyz[1], a.xyz[2], resname, int(a.resnum), a.pdbname.strip(), a.element))
    rec_xyz = np.array([[r[0], r[1], r[2]] for r in rec_heavy], dtype=float)

    mm_sub = mm_df[mm_df["Target_Symbol"] == sym].set_index("Compound").to_dict("index")
    best_ligs = {}
    for lp in sts[1:]:
        cname = str(lp.title).strip()
        if not cname:
            continue
        ds = lp.property.get("r_i_docking_score")
        if ds is None:
            continue
        ds = float(ds)
        if cname in best_ligs and ds >= best_ligs[cname][0]:
            continue
        best_ligs[cname] = (ds, lp)

    poses_out = {}
    polar_elems = {"N", "O", "F", "S"}
    for cname, (ds, lp) in sorted(best_ligs.items(), key=lambda kv: kv[1][0]):
        # Strip non-polar hydrogens or keep compact V2000 SDF
        lp_copy = lp.copy()
        h_to_del = [a.index for a in lp_copy.atom if a.element == "H"]
        if h_to_del:
            lp_copy.deleteAtoms(h_to_del)
        sdf_tmp = os.path.join(WORK, f"{sym}_{re.sub(r'[^A-Za-z0-9_]+', '_', cname)}.sdf")
        lp_copy.write(sdf_tmp)
        with open(sdf_tmp, "r", encoding="utf-8", errors="ignore") as fh:
            sdf_block = fh.read().split("$$$$")[0].rstrip() + "\n$$$$\n"

        lig_heavy = [(a.xyz[0], a.xyz[1], a.xyz[2], a.pdbname.strip() or f"{a.element}{a.index}", a.element) for a in lp_copy.atom]
        contacts_45 = set()
        hbonds = []
        for lx, ly, lz, laname, lelem in lig_heavy:
            d2 = (rec_xyz[:, 0] - lx) ** 2 + (rec_xyz[:, 1] - ly) ** 2 + (rec_xyz[:, 2] - lz) ** 2
            near_idx = np.where(d2 <= 20.25)[0]  # 4.5 A
            for idx in near_idx:
                rx, ry, rz, rres, rnum, raname, relem = rec_heavy[int(idx)]
                contacts_45.add(rnum)
                dist = math.sqrt(float(d2[int(idx)]))
                if dist <= 3.5 and lelem in polar_elems and relem in polar_elems:
                    hbonds.append([
                        round(lx, 2), round(ly, 2), round(lz, 2),
                        round(rx, 2), round(ry, 2), round(rz, 2),
                        f"{rres}{rnum}:{raname}", round(dist, 2),
                    ])
        # Keep top 8 shortest unique residue-atom polar contacts
        hbonds.sort(key=lambda h: h[7])
        seen_hb = set()
        dedup_hb = []
        for h in hbonds:
            if h[6] in seen_hb:
                continue
            seen_hb.add(h[6])
            dedup_hb.append(h)
            if len(dedup_hb) >= 8:
                break

        mrec = mm_sub.get(cname, {})
        poses_out[cname] = {
            "sdf": sdf_block,
            "dock": round(float(mrec.get("Docking_Score_kcal_mol", ds) or ds), 3),
            "mmgbsa": round(float(mrec["MMGBSA_dG_Bind_kcal_mol"]), 2) if pd.notna(mrec.get("MMGBSA_dG_Bind_kcal_mol")) else None,
            "ddg_human": round(float(mrec["ddG_Selectivity_vs_ATP5F1B"]), 2) if pd.notna(mrec.get("ddG_Selectivity_vs_ATP5F1B")) else None,
            "window": mrec.get("Selectivity_Window") if pd.notna(mrec.get("Selectivity_Window")) else None,
            "contacts": sorted(contacts_45),
            "hbonds": dedup_hb,
        }

    payload = {
        "key": sym,
        "gene": gene,
        "symbol": sym,
        "accession": acc,
        "source": src_type,
        "pocket": pocket_name,
        "center": [round(cx, 2), round(cy, 2), round(cz, 2)],
        "ca": ca_trace,
        "pdb": rec_stripped,
        "poses": poses_out,
    }
    write_struct_js(sym, payload)
    if gene.startswith("BPS_"):
        # Also register alias by locus tag in manifest
        pass
    print(f"Exported {sym} ({acc}): {len(ca_trace)} CA residues, {len(poses_out)} docked 3D poses")
    return {
        "key": sym,
        "gene": gene,
        "symbol": sym,
        "accession": acc,
        "source": src_type,
        "pocket": pocket_name,
        "center": [round(cx, 2), round(cy, 2), round(cz, 2)],
        "n_residues": len(ca_trace),
        "poses": list(poses_out.keys()),
    }


def write_struct_js(key: str, payload: dict) -> None:
    os.makedirs(STRUCT3D_DIR, exist_ok=True)
    out_path = os.path.join(STRUCT3D_DIR, f"{key}.js")
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("window.BPS_STRUCT3D_CACHE=window.BPS_STRUCT3D_CACHE||{};window.BPS_STRUCT3D_CACHE[")
        json.dump(key, f)
        f.write("]=")
        json.dump(payload, f, separators=(",", ":"))
        f.write(";\n")


def export_extra_structure(gene: str, key: str, acc: str, src_type: str, desc: str, sm_df: pd.DataFrame) -> dict:
    raw_pdb = fetch_raw_pdb(key, acc, src_type)
    stripped = strip_pdb_heavy_atoms(raw_pdb)
    ca_trace = extract_ca_trace(stripped)
    center = None
    pocket = desc
    sm_hit = sm_df[(sm_df["Gene"] == gene) & (sm_df["Site_Rank"] == 1)]
    if len(sm_hit) and src_type == "alphafold":
        r0 = sm_hit.iloc[0]
        center = [round(float(r0["Center_X"]), 2), round(float(r0["Center_Y"]), 2), round(float(r0["Center_Z"]), 2)]
        pocket = str(r0["Site_Title"])
    payload = {
        "key": key,
        "gene": gene,
        "symbol": key,
        "accession": acc,
        "source": src_type,
        "pocket": pocket,
        "center": center,
        "ca": ca_trace,
        "pdb": stripped,
        "poses": {},
    }
    write_struct_js(key, payload)
    print(f"Exported extra 3D structure {key} ({acc}): {len(ca_trace)} CA residues")
    return {
        "key": key,
        "gene": gene,
        "symbol": key,
        "accession": acc,
        "source": src_type,
        "pocket": pocket,
        "center": center,
        "n_residues": len(ca_trace),
        "poses": [],
    }


def main() -> None:
    os.makedirs(WORK, exist_ok=True)
    os.makedirs(STRUCT3D_DIR, exist_ok=True)
    copy_vendor_assets()
    sm_df = pd.read_csv(SITEMAP_CSV)
    mm_df = pd.read_csv(MMGBSA_CSV)
    manifest = {"docked_targets": [], "extra_structures": [], "gene_to_key": {}, "pdb_to_key": {}}
    try:
        for gene, sym, acc, src_type in DOCK_TARGETS:
            info = dock_and_export_target(gene, sym, acc, src_type, sm_df, mm_df)
            manifest["docked_targets"].append(info)
            manifest["gene_to_key"][gene] = sym
            if src_type == "pdb":
                manifest["pdb_to_key"][acc] = sym
        for gene, key, acc, src_type, desc in EXTRA_STRUCTURES:
            info = export_extra_structure(gene, key, acc, src_type, desc, sm_df)
            manifest["extra_structures"].append(info)
            if gene not in manifest["gene_to_key"]:
                manifest["gene_to_key"][gene] = key
            if src_type == "pdb":
                manifest["pdb_to_key"][acc] = key
        with open(os.path.join(STRUCT3D_DIR, "manifest.json"), "w", encoding="utf-8") as f:
            json.dump(manifest, f, indent=2)
        print("Wrote site/struct3d/manifest.json successfully.")
    finally:
        shutil.rmtree(WORK, ignore_errors=True)


if __name__ == "__main__":
    main()
