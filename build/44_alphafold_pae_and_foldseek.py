#!/usr/bin/env python3
"""44_alphafold_pae_and_foldseek.py — Reproducible builder for AlphaFold DB v6
pLDDT confidence / PAE rigid-domain boundary analyses and Foldseek 3D structural
homology searches on prioritized Burkholderia pseudomallei K96243 targets.

Reproduces from cached official skill wrapper stdout/Markdown outputs in:
  - `data/cache/alphafold_pae/` (`AF-<ACC>-F1-metadata.json`, `<ACC>_plddt.txt`, `<ACC>_pae.txt`)
  - `data/structures/foldseek_reports/` (`<symbol>_foldseek.md` and `<symbol>_foldseek.json`)

Or refreshes live via `/home/beerus/.local/bin/uv run <official_skill_script>` when
`--refresh` is passed. Strictly relies on the official skill scripts (`fetch_structure.py`,
`analyze_plddt.py`, `analyze_pae.py`, and `search.py` `.md` tables) without computing PAE
domain boundaries, parsing raw 3D `.cif` coordinates, or parsing Foldseek `.json` payloads.

Outputs:
  1. `data/structures/alphafold_pae_domains.csv`
  2. `data/structures/foldseek_structural_homologs.csv`

Does NOT modify `database/bps_transcriptome.db`, `webapp/`, or `SHA256SUMS.txt`.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import shutil
import subprocess
import sys
from typing import Any

BASE = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
AF_CACHE_DIR = os.path.join(BASE, "data", "cache", "alphafold_pae")
FOLDSEEK_REPORT_DIR = os.path.join(BASE, "data", "structures", "foldseek_reports")

OUT_PAE_CSV = os.path.join(BASE, "data", "structures", "alphafold_pae_domains.csv")
OUT_FOLDSEEK_CSV = os.path.join(
    BASE, "data", "structures", "foldseek_structural_homologs.csv"
)

UV_BIN = "/home/beerus/.local/bin/uv"
AF_SKILL_SCRIPTS = (
    "/home/beerus/.gemini/config/plugins/structural-biology/skills/"
    "alphafold_database_fetch_and_analyze/scripts"
)
FOLDSEEK_SEARCH_SCRIPT = (
    "/home/beerus/.gemini/config/plugins/structural-biology/skills/"
    "foldseek_structural_search/scripts/search.py"
)

# 9 prioritized B. pseudomallei K96243 secretion-system & dark-matter targets
AF_TARGETS: list[dict[str, Any]] = [
    {
        "Gene": "BPS_RS26365",
        "Symbol": "sctN",
        "uniprot_acc": "Q63KG6",
        "fallback_len": 449,
        "tier_note": "Top #1 (T3SS-3 ATPase)",
    },
    {
        "Gene": "BPS_RS19125",
        "Symbol": "tssL",
        "uniprot_acc": "Q63P44",
        "fallback_len": 433,
        "tier_note": "Top #2 (T6SS-6 inner membrane subunit)",
    },
    {
        "Gene": "BPS_RS26400",
        "Symbol": "sctV",
        "uniprot_acc": "Q63KF9",
        "fallback_len": 705,
        "tier_note": "Top #3 (T3SS-3 export gate)",
    },
    {
        "Gene": "BPS_RS19130",
        "Symbol": "tssM",
        "uniprot_acc": "Q63P43",
        "fallback_len": 1302,
        "tier_note": "Top #4 (T6SS-6 membrane subunit BPSS0103)",
    },
    {
        "Gene": "BPS_RS30235",
        "Symbol": "tssI",
        "uniprot_acc": "A0A0H3HZW6",
        "fallback_len": 734,
        "tier_note": "Top #5 (T6SS VgrG spike)",
    },
    {
        "Gene": "BPS_RS19195",
        "Symbol": "tssH",
        "uniprot_acc": "Q63P32",
        "fallback_len": 881,
        "tier_note": "Strong (T6SS-6 ClpV AAA+ ATPase)",
    },
    {
        "Gene": "BPS_RS27110",
        "Symbol": "bsaS",
        "uniprot_acc": "Q63K25",
        "fallback_len": 435,
        "tier_note": "Strong (Bsa T3SS ATPase)",
    },
    {
        "Gene": "BPS_RS27105",
        "Symbol": "bsaT",
        "uniprot_acc": "Q63K26",
        "fallback_len": 154,
        "tier_note": "Strong (Bsa T3SS protein; 0 standard InterPro domains)",
    },
    {
        "Gene": "BPS_RS26940",
        "Symbol": "tssI",
        "uniprot_acc": "A5PM34",
        "fallback_len": 130,
        "tier_note": "Strong (T6SS PAAR-like spike tip; 0 standard InterPro domains)",
    },
]

# 4 high-interest targets submitted to Foldseek 3D homology search
FOLDSEEK_TARGETS: list[dict[str, str]] = [
    {
        "Gene": "BPS_RS26365",
        "Symbol": "sctN",
        "uniprot_acc": "Q63KG6",
        "report_prefix": "sctN",
    },
    {
        "Gene": "BPS_RS19125",
        "Symbol": "tssL",
        "uniprot_acc": "Q63P44",
        "report_prefix": "tssL",
    },
    {
        "Gene": "BPS_RS27105",
        "Symbol": "bsaT",
        "uniprot_acc": "Q63K26",
        "report_prefix": "bsaT",
    },
    {
        "Gene": "BPS_RS26940",
        "Symbol": "tssI",
        "uniprot_acc": "A5PM34",
        "report_prefix": "tssI_A5PM34",
    },
]


def refresh_from_skills(tmp_dir: str = "/tmp/bps_afdb") -> None:
    """Re-run official AlphaFold and Foldseek skill wrapper scripts via `uv run`."""
    os.makedirs(AF_CACHE_DIR, exist_ok=True)
    os.makedirs(FOLDSEEK_REPORT_DIR, exist_ok=True)
    os.makedirs(tmp_dir, exist_ok=True)

    env = os.environ.copy()
    env.setdefault("POLITE_HTTP_USER_AGENT", "BPS-Transcriptome-Atlas/1.0")

    fetch_script = os.path.join(AF_SKILL_SCRIPTS, "fetch_structure.py")
    plddt_script = os.path.join(AF_SKILL_SCRIPTS, "analyze_plddt.py")
    pae_script = os.path.join(AF_SKILL_SCRIPTS, "analyze_pae.py")

    for target in AF_TARGETS:
        acc = target["uniprot_acc"]
        out_dir = os.path.join(tmp_dir, acc)
        res = subprocess.run(
            [UV_BIN, "run", fetch_script, acc, "-o", out_dir],
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        if res.returncode != 0:
            with open(os.path.join(AF_CACHE_DIR, f"{acc}_fetch.txt"), "w") as f:
                f.write(res.stdout + res.stderr)
            continue

        meta_src = os.path.join(out_dir, f"AF-{acc}-F1-metadata.json")
        if os.path.exists(meta_src):
            shutil.copy2(
                meta_src, os.path.join(AF_CACHE_DIR, f"AF-{acc}-F1-metadata.json")
            )
            plddt_res = subprocess.run(
                [UV_BIN, "run", plddt_script, meta_src],
                env=env,
                capture_output=True,
                text=True,
                check=True,
            )
            with open(os.path.join(AF_CACHE_DIR, f"{acc}_plddt.txt"), "w") as f:
                f.write(plddt_res.stdout)

        pae_files = [
            os.path.join(out_dir, fn)
            for fn in sorted(os.listdir(out_dir))
            if "_predicted_aligned_error" in fn and fn.endswith(".json")
        ]
        if pae_files:
            pae_res = subprocess.run(
                [UV_BIN, "run", pae_script, pae_files[0]],
                env=env,
                capture_output=True,
                text=True,
                check=True,
            )
            with open(os.path.join(AF_CACHE_DIR, f"{acc}_pae.txt"), "w") as f:
                f.write(pae_res.stdout)

    for fs_target in FOLDSEEK_TARGETS:
        acc = fs_target["uniprot_acc"]
        prefix = fs_target["report_prefix"]
        cif_path = os.path.join(tmp_dir, acc, f"AF-{acc}-F1-model_v6.cif")
        if not os.path.exists(cif_path):
            continue
        json_out = os.path.join(FOLDSEEK_REPORT_DIR, f"{prefix}_foldseek.json")
        md_out = os.path.join(FOLDSEEK_REPORT_DIR, f"{prefix}_foldseek.md")
        fs_res = subprocess.run(
            [
                UV_BIN,
                "run",
                FOLDSEEK_SEARCH_SCRIPT,
                cif_path,
                "-o",
                json_out,
                "--databases",
                "pdb100,cath50,afdb-swissprot",
            ],
            env=env,
            capture_output=True,
            text=True,
            check=True,
        )
        with open(md_out, "w") as f:
            f.write(fs_res.stdout)


def parse_plddt_stdout(text: str) -> dict[str, Any]:
    """Extract pLDDT summary metrics printed by official `analyze_plddt.py`."""
    m_global = re.search(r"Overall Global pLDDT\s*:\s*([0-9.]+)", text)
    m_vlow = re.search(
        r"Fraction Very Low \(<50\):\s*([0-9.]+)\s*\(([0-9.]+)%\)", text
    )
    m_low = re.search(
        r"Fraction Low \(50-70\)\s*:\s*([0-9.]+)\s*\(([0-9.]+)%\)", text
    )
    m_conf = re.search(
        r"Fraction Confident\s*:\s*([0-9.]+)\s*\(([0-9.]+)%\)", text
    )
    m_vhigh = re.search(
        r"Fraction Very High\s*:\s*([0-9.]+)\s*\(([0-9.]+)%\)", text
    )
    m_conc = re.search(r"\[\*\] pLDDT Conclusion:\s*\n\s*->\s*(.+)", text)

    frac_vlow = float(m_vlow.group(1)) if m_vlow else 0.0
    frac_low = float(m_low.group(1)) if m_low else 0.0
    frac_conf = float(m_conf.group(1)) if m_conf else 0.0
    frac_vhigh = float(m_vhigh.group(1)) if m_vhigh else 0.0
    conclusion = m_conc.group(1).strip() if m_conc else ""

    return {
        "mean_plddt": round(float(m_global.group(1)), 2) if m_global else "",
        "pct_very_high_plddt": round(frac_vhigh * 100.0, 1),
        "pct_disordered_low": round((frac_vlow + frac_low) * 100.0, 1),
        "pct_vlow_lt50": round(frac_vlow * 100.0, 1),
        "pct_low_50_70": round(frac_low * 100.0, 1),
        "pct_conf_70_90": round(frac_conf * 100.0, 1),
        "conclusion": conclusion,
    }


def parse_pae_stdout(text: str) -> dict[str, Any]:
    """Extract PAE metrics and rigid domain boundaries printed by official `analyze_pae.py`."""
    m_shape = re.search(r"PAE Matrix Shape:\s*(\d+)x\d+", text)
    m_mean = re.search(r"Mean Error:\s*([0-9.]+)\s*Å", text)
    m_max = re.search(r"Max Error:\s*([0-9.]+)\s*Å", text)
    m_pairs = re.search(
        r"Fraction of confident residue pairs \(<5Å PAE\):\s*([0-9.]+)%", text
    )
    m_ndom = re.search(
        r"Number of distinct Global Domains detected:\s*(\d+)", text
    )
    domains = re.findall(
        r"Domain\s+(\d+):\s*residues\s*(\d+)\s*-\s*(\d+)\s*\(Length:\s*(\d+)\s*AAs\)",
        text,
    )
    m_conc = re.search(r"\[\*\] PAE Structural Conclusion:\s*\n\s*->\s*(.+)", text)

    n_dom = int(m_ndom.group(1)) if m_ndom else 0
    if domains:
        if len(domains) == 1:
            _, s, e, ln = domains[0]
            dom_str = f"{s}-{e} ({ln} aa)"
        else:
            dom_str = "; ".join(
                f"D{idx}: {s}-{e} ({ln} aa)" for idx, s, e, ln in domains
            )
    else:
        dom_str = "None (>50 aa)"

    mean_pae = m_mean.group(1) if m_mean else "N/A"
    max_pae = m_max.group(1) if m_max else "N/A"
    pairs_pct = m_pairs.group(1) if m_pairs else "N/A"
    pae_conc = m_conc.group(1).strip() if m_conc else ""

    summary = (
        f"Mean PAE={mean_pae} A, Max PAE={max_pae} A, ConfidentPairs(<5A)={pairs_pct}%; "
        f"{pae_conc}"
    )

    return {
        "seq_length_from_pae": int(m_shape.group(1)) if m_shape else None,
        "n_rigid_domains": n_dom,
        "rigid_domain_boundaries": dom_str,
        "interdomain_pae_summary": summary,
    }


def build_alphafold_pae_csv() -> list[dict[str, Any]]:
    """Compile `data/structures/alphafold_pae_domains.csv` for the 9 prioritized targets."""
    rows: list[dict[str, Any]] = []
    for target in AF_TARGETS:
        acc = target["uniprot_acc"]
        meta_path = os.path.join(AF_CACHE_DIR, f"AF-{acc}-F1-metadata.json")
        plddt_path = os.path.join(AF_CACHE_DIR, f"{acc}_plddt.txt")
        pae_path = os.path.join(AF_CACHE_DIR, f"{acc}_pae.txt")

        if os.path.exists(plddt_path) and os.path.exists(pae_path):
            with open(plddt_path) as f:
                plddt_info = parse_plddt_stdout(f.read())
            with open(pae_path) as f:
                pae_info = parse_pae_stdout(f.read())

            seq_len = pae_info["seq_length_from_pae"] or target["fallback_len"]
            if os.path.exists(meta_path):
                with open(meta_path) as mf:
                    meta = json.load(mf)
                    seq_len = int(meta.get("sequenceEnd", seq_len))

            conf_str = (
                f"{plddt_info['conclusion']} "
                f"[VeryLow<50={plddt_info['pct_vlow_lt50']}%, "
                f"Low50-70={plddt_info['pct_low_50_70']}%, "
                f"Confident70-90={plddt_info['pct_conf_70_90']}%, "
                f"VeryHigh>90={plddt_info['pct_very_high_plddt']}%]"
            )
            rows.append(
                {
                    "Gene": target["Gene"],
                    "Symbol": target["Symbol"],
                    "uniprot_acc": acc,
                    "seq_length": seq_len,
                    "mean_plddt": plddt_info["mean_plddt"],
                    "pct_very_high_plddt": plddt_info["pct_very_high_plddt"],
                    "pct_disordered_low": plddt_info["pct_disordered_low"],
                    "confidence_assessment": conf_str,
                    "n_rigid_domains": pae_info["n_rigid_domains"],
                    "rigid_domain_boundaries": pae_info["rigid_domain_boundaries"],
                    "interdomain_pae_summary": pae_info["interdomain_pae_summary"],
                }
            )
        else:
            # Handle targets genuinely absent from AlphaFold DB v6 (e.g., Q63P43, 1302 AA > 1280 AA TrEMBL cutoff)
            rows.append(
                {
                    "Gene": target["Gene"],
                    "Symbol": target["Symbol"],
                    "uniprot_acc": acc,
                    "seq_length": target["fallback_len"],
                    "mean_plddt": "",
                    "pct_very_high_plddt": "",
                    "pct_disordered_low": "",
                    "confidence_assessment": (
                        "Absent from AlphaFold DB v6 (HTTP 404; UniProtKB entry lacks "
                        "AlphaFoldDB cross-reference, 1302 AA exceeds 1280 AA TrEMBL proteome cutoff)"
                    ),
                    "n_rigid_domains": "",
                    "rigid_domain_boundaries": "N/A (not in AFDB v6)",
                    "interdomain_pae_summary": (
                        "No AFDB v6 entry available; requires custom monomer/complex folding "
                        "(e.g., AlphaFold 3 or Boltz-2 along InterPro domain boundaries)"
                    ),
                }
            )

    os.makedirs(os.path.dirname(OUT_PAE_CSV), exist_ok=True)
    fieldnames = [
        "Gene",
        "Symbol",
        "uniprot_acc",
        "seq_length",
        "mean_plddt",
        "pct_very_high_plddt",
        "pct_disordered_low",
        "confidence_assessment",
        "n_rigid_domains",
        "rigid_domain_boundaries",
        "interdomain_pae_summary",
    ]
    with open(OUT_PAE_CSV, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    return rows


def classify_foldseek_target_cell(target_cell: str) -> tuple[str, str, str]:
    """Classify a `Target ID` cell from `search.py` Markdown table into
    `(database, target_id, description)` without reading the `.json` file.
    """
    cell = target_cell.strip()
    if cell.startswith("AF-"):
        parts = cell.split(" ", 1)
        tid = parts[0]
        desc = parts[1].strip() if len(parts) > 1 else tid
        return "afdb-swissprot", tid, desc
    if ".cif.gz" in cell or "-assembly" in cell:
        parts = cell.split(" ", 1)
        tid = parts[0]
        desc = parts[1].strip() if len(parts) > 1 else tid
        return "pdb100", tid, desc
    if cell.startswith("af_"):
        # e.g. af_Q47154_16_197_3.30.1330.60
        parts = cell.split(" ", 1)
        tid = parts[0]
        tokens = tid.split("_")
        if len(tokens) >= 5:
            cath_code = tokens[-1]
            acc = tokens[1]
            span = f"{tokens[2]}-{tokens[3]}"
            desc = f"CATH superfamily {cath_code} (AF-{acc}:{span})"
        else:
            desc = f"CATH-AFDB domain {tid}"
        return "cath50", tid, desc
    if re.match(r"^[0-9][a-z0-9]{3}[A-Za-z0-9_]+[0-9]{2}$", cell):
        pdb_code = cell[:4].upper()
        chain_id = cell[4:-2]
        dom_num = cell[-2:]
        desc = f"CATH domain {cell} (PDB {pdb_code} chain {chain_id} domain {dom_num})"
        return "cath50", cell, desc
    parts = cell.split(" ", 1)
    return "unknown", parts[0], (parts[1].strip() if len(parts) > 1 else parts[0])


def build_foldseek_csv() -> list[dict[str, Any]]:
    """Parse ONLY the generated `.md` files from `data/structures/foldseek_reports/`
    into `data/structures/foldseek_structural_homologs.csv`.
    """
    rows: list[dict[str, Any]] = []
    for fs_target in FOLDSEEK_TARGETS:
        prefix = fs_target["report_prefix"]
        md_path = os.path.join(FOLDSEEK_REPORT_DIR, f"{prefix}_foldseek.md")
        if not os.path.exists(md_path):
            raise FileNotFoundError(f"Missing Foldseek Markdown report: {md_path}")

        db_ranks: dict[str, int] = {}
        with open(md_path) as f:
            for line in f:
                if not line.startswith("| ") or line.startswith("| Target ID |"):
                    continue
                cols = [c.strip() for c in line.strip().strip("|").split("|")]
                if len(cols) < 6:
                    continue
                target_cell, qcov_str, prob_str, eval_str, seqid_str, _aln_str = cols[:6]
                db_name, tid, desc = classify_foldseek_target_cell(target_cell)
                db_ranks[db_name] = db_ranks.get(db_name, 0) + 1

                qcov_val: Any = (
                    float(qcov_str.rstrip("%"))
                    if qcov_str not in ("N/A", "")
                    else ""
                )
                prob_val: Any = (
                    float(prob_str) if prob_str not in ("N/A", "") else ""
                )
                seqid_val: Any = (
                    float(seqid_str) if seqid_str not in ("N/A", "") else ""
                )
                eval_val: Any = (
                    float(eval_str) if eval_str not in ("N/A", "") else ""
                )

                rows.append(
                    {
                        "Gene": fs_target["Gene"],
                        "Symbol": fs_target["Symbol"],
                        "uniprot_acc": fs_target["uniprot_acc"],
                        "database": db_name,
                        "rank": db_ranks[db_name],
                        "target_id": tid,
                        "description": desc,
                        "prob": prob_val,
                        "seq_identity": seqid_val,
                        "evalue": eval_val,
                        "query_cov": qcov_val,
                    }
                )

    os.makedirs(os.path.dirname(OUT_FOLDSEEK_CSV), exist_ok=True)
    fieldnames = [
        "Gene",
        "Symbol",
        "uniprot_acc",
        "database",
        "rank",
        "target_id",
        "description",
        "prob",
        "seq_identity",
        "evalue",
        "query_cov",
    ]
    with open(OUT_FOLDSEEK_CSV, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Build AlphaFold pLDDT/PAE and Foldseek 3D homology tables."
    )
    parser.add_argument(
        "--refresh",
        action="store_true",
        help="Re-fetch structures and re-run official AlphaFold/Foldseek skill scripts.",
    )
    args = parser.parse_args()

    if args.refresh:
        refresh_from_skills()

    pae_rows = build_alphafold_pae_csv()
    fs_rows = build_foldseek_csv()
    print(
        f"[44_alphafold_pae_and_foldseek] Wrote {len(pae_rows)} rows -> {OUT_PAE_CSV}"
    )
    print(
        f"[44_alphafold_pae_and_foldseek] Wrote {len(fs_rows)} rows -> {OUT_FOLDSEEK_CSV}"
    )


if __name__ == "__main__":
    main()
