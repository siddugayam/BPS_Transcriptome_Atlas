#!/usr/bin/env python3
"""41_chembl_and_medchem.py — ChEMBL drug metadata, regulatory warnings,
Burkholderia pseudomallei bioactivities, and RDKit medicinal chemistry /
CNS MPO / Gram-negative outer-membrane permeation descriptors.

Outputs (CSV only; read-only access to database/bps_transcriptome.db):
  1. data/drug_targets/chembl_drugs_and_warnings.csv
  2. data/drug_targets/chembl_bioactivities.csv
  3. data/drug_targets/medchem_descriptors.csv

Data sources & licensing:
  - ChEMBL Database (EMBL-EBI, CC BY-SA 3.0, https://www.ebi.ac.uk/chembl/),
    queried via chembl_api.py and cached in data/cache/chembl_medchem_cache.json.
  - RDKit (BSD 3-Clause) via cheminformatics-core skill scripts
    (descriptors.py, filter_catalogs.py, synthetic_accessibility_scorer.py,
    standardize_physiological_ionization.py).

Run:
  /home/beerus/.local/bin/uv run --no-project --python /usr/bin/python3 build/41_chembl_and_medchem.py
"""

from __future__ import annotations

import argparse
import json
import os
import sqlite3
import subprocess
import sys
from typing import Any, Dict, List, Optional, Tuple

import pandas as pd
from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize

BASE_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DB_PATH = os.path.join(BASE_DIR, "database", "bps_transcriptome.db")
CACHE_PATH = os.path.join(BASE_DIR, "data", "cache", "chembl_medchem_cache.json")
OUT_DIR = os.path.join(BASE_DIR, "data", "drug_targets")

OUT_DRUGS = os.path.join(OUT_DIR, "chembl_drugs_and_warnings.csv")
OUT_BIOACT = os.path.join(OUT_DIR, "chembl_bioactivities.csv")
OUT_MEDCHEM = os.path.join(OUT_DIR, "medchem_descriptors.csv")

UV_BIN = "/home/beerus/.local/bin/uv"
SKILL_PATHS_SCRIPT = (
    "/home/beerus/.gemini/config/plugins/chemistry/skills/"
    "rdkit_general/scripts/skill_paths.py"
)
CHEMBL_API_SCRIPT = (
    "/home/beerus/.gemini/config/plugins/chemistry/skills/"
    "chembl_database/scripts/chembl_api.py"
)


def _load_cheminformatics_modules() -> None:
    """Dynamically add cheminformatics-core / rdkit-general script dirs via skill_paths.py."""
    paths: List[str] = []
    if os.path.exists(SKILL_PATHS_SCRIPT) and os.path.exists(UV_BIN):
        try:
            res = subprocess.run(
                [UV_BIN, "run", SKILL_PATHS_SCRIPT],
                check=True,
                capture_output=True,
                text=True,
            )
            paths = [p for p in res.stdout.strip().split(":") if p]
        except Exception:
            paths = []
    if not paths:
        fallback = (
            "/home/beerus/.gemini/config/plugins/chemistry/skills/"
            "cheminformatics_core/scripts"
        )
        if os.path.isdir(fallback):
            paths = [fallback]
    for p in reversed(paths):
        if p not in sys.path:
            sys.path.insert(0, p)


_load_cheminformatics_modules()

from descriptors import calculate_cns_mpo, compute_standard_descriptors  # noqa: E402
from filter_catalogs import (  # noqa: E402
    calculate_rule_of_5,
    calculate_veber_rules,
    get_filter_catalog,
)
from standardize_physiological_ionization import standardize_to_ph74  # noqa: E402
from synthetic_accessibility_scorer import calculate_sa_score  # noqa: E402


# Curated mapping of atlas drugs, probes, and modern Gram-negative comparators
# to primary ChEMBL IDs (plus parent/salt ChEMBL IDs for complete roll-up).
COMPOUND_REGISTRY: List[Dict[str, Any]] = [
    # Standard-of-care & legacy melioidosis antibiotics (from drugs / drug_molecules / schrodinger_admet)
    {
        "compound": "Ceftazidime",
        "category": "Cephalosporin (first-line acute melioidosis)",
        "chembl_id": "CHEMBL44354",
        "related_ids": ["CHEMBL44354"],
        "is_mixture": False,
    },
    {
        "compound": "Meropenem",
        "category": "Carbapenem (severe / ICU & neuro-melioidosis)",
        "chembl_id": "CHEMBL127",
        "related_ids": ["CHEMBL127"],
        "is_mixture": False,
    },
    {
        "compound": "Imipenem",
        "category": "Carbapenem (acute melioidosis comparator)",
        "chembl_id": "CHEMBL148",
        "related_ids": ["CHEMBL148", "CHEMBL43708"],
        "is_mixture": False,
    },
    {
        "compound": "Amoxicillin",
        "category": "Aminopenicillin (component of co-amoxiclav)",
        "chembl_id": "CHEMBL1082",
        "related_ids": ["CHEMBL1082"],
        "is_mixture": False,
    },
    {
        "compound": "Clavulanic_acid",
        "category": "Class A beta-lactamase inhibitor (PenA)",
        "chembl_id": "CHEMBL777",
        "related_ids": ["CHEMBL777", "CHEMBL1003"],
        "is_mixture": False,
    },
    {
        "compound": "Amoxicillin-clavulanate",
        "category": "Beta-lactam + BLI combination (oral step-down alternative)",
        "chembl_id": "CHEMBL1697738",
        "related_ids": ["CHEMBL1697738", "CHEMBL2097107", "CHEMBL1082", "CHEMBL777", "CHEMBL1003"],
        "is_mixture": True,
    },
    {
        "compound": "Co-trimoxazole (TMP-SMX)",
        "category": "Folate-pathway synergistic combination (eradication standard)",
        "chembl_id": "CHEMBL58061",
        "related_ids": ["CHEMBL58061", "CHEMBL22", "CHEMBL443"],
        "is_mixture": True,
    },
    {
        "compound": "Trimethoprim",
        "category": "Diaminopyrimidine DHFR inhibitor (TMP-SMX component)",
        "chembl_id": "CHEMBL22",
        "related_ids": ["CHEMBL22", "CHEMBL1201080", "CHEMBL2110367"],
        "is_mixture": False,
    },
    {
        "compound": "Sulfamethoxazole",
        "category": "Sulfonamide DHPS inhibitor (TMP-SMX component)",
        "chembl_id": "CHEMBL443",
        "related_ids": ["CHEMBL443"],
        "is_mixture": False,
    },
    {
        "compound": "Doxycycline",
        "category": "Tetracycline 30S ribosomal inhibitor (oral eradication alternative)",
        "chembl_id": "CHEMBL1433",
        "related_ids": ["CHEMBL1433", "CHEMBL1200699"],
        "is_mixture": False,
    },
    {
        "compound": "Chloramphenicol",
        "category": "Amphenicol 50S ribosomal inhibitor (historical melioidosis agent)",
        "chembl_id": "CHEMBL130",
        "related_ids": ["CHEMBL130"],
        "is_mixture": False,
    },
    {
        "compound": "Ciprofloxacin",
        "category": "Fluoroquinolone GyrA/ParC inhibitor (intrinsic efflux liability)",
        "chembl_id": "CHEMBL8",
        "related_ids": ["CHEMBL8"],
        "is_mixture": False,
    },
    {
        "compound": "Levofloxacin",
        "category": "Fluoroquinolone GyrA/ParC inhibitor (intrinsic efflux liability)",
        "chembl_id": "CHEMBL33",
        "related_ids": ["CHEMBL33", "CHEMBL5315124"],
        "is_mixture": False,
    },
    {
        "compound": "Rifampicin",
        "category": "Rifamycin RNA polymerase (RpoB) inhibitor",
        "chembl_id": "CHEMBL374478",
        "related_ids": ["CHEMBL374478"],
        "is_mixture": False,
    },
    {
        "compound": "Fosfomycin",
        "category": "Phosphonic acid MurA cell-wall synthesis inhibitor",
        "chembl_id": "CHEMBL1757",
        "related_ids": ["CHEMBL1757"],
        "is_mixture": False,
    },
    {
        "compound": "D-cycloserine",
        "category": "Isoxazolidinone Alr/Ddl cell-wall synthesis inhibitor",
        "chembl_id": "CHEMBL771",
        "related_ids": ["CHEMBL771"],
        "is_mixture": False,
    },
    # Modern clinical Gram-negative comparators for melioidosis & PenA resistance
    {
        "compound": "Finafloxacin",
        "category": "Acid-activated fluoroquinolone (intracellular / phagolysosomal comparator)",
        "chembl_id": "CHEMBL1908370",
        "related_ids": ["CHEMBL1908370"],
        "is_mixture": False,
    },
    {
        "compound": "Avibactam",
        "category": "Diazabicyclooctane (DBO) beta-lactamase inhibitor (PenA restore)",
        "chembl_id": "CHEMBL1689063",
        "related_ids": ["CHEMBL1689063"],
        "is_mixture": False,
    },
    {
        "compound": "Relebactam",
        "category": "Diazabicyclooctane (DBO) beta-lactamase inhibitor (imipenem partner)",
        "chembl_id": "CHEMBL3301605",
        "related_ids": ["CHEMBL3301605", "CHEMBL3112741"],
        "is_mixture": False,
    },
    {
        "compound": "Vaborbactam",
        "category": "Cyclic boronic acid beta-lactamase inhibitor (meropenem partner)",
        "chembl_id": "CHEMBL3317857",
        "related_ids": ["CHEMBL3317857"],
        "is_mixture": False,
    },
    {
        "compound": "Tebipenem",
        "category": "Carbapenem active metabolite (oral carbapenem candidate)",
        "chembl_id": "CHEMBL576981",
        "related_ids": ["CHEMBL576981"],
        "is_mixture": False,
    },
    {
        "compound": "Tebipenem pivoxil",
        "category": "Oral carbapenem ester prodrug (eradication / post-exposure candidate)",
        "chembl_id": "CHEMBL2107486",
        "related_ids": ["CHEMBL2107486"],
        "is_mixture": False,
    },
    {
        "compound": "Cefiderocol",
        "category": "Siderophore cephalosporin (Trojan-horse iron-transporter uptake)",
        "chembl_id": "CHEMBL3989974",
        "related_ids": ["CHEMBL3989974"],
        "is_mixture": False,
    },
    # Endogenous nucleotide substrates & anti-virulence / secretion ATPase probes (schrodinger_admet)
    {
        "compound": "ATP",
        "category": "Endogenous nucleotide substrate (SctN/BsaS/TssH ATPase control)",
        "chembl_id": "CHEMBL14249",
        "related_ids": ["CHEMBL14249"],
        "is_mixture": False,
    },
    {
        "compound": "ADP",
        "category": "Endogenous nucleotide product (SctN/BsaS/TssH ATPase control)",
        "chembl_id": "CHEMBL14830",
        "related_ids": ["CHEMBL14830"],
        "is_mixture": False,
    },
    {
        "compound": "AMP-PNP",
        "category": "Non-hydrolyzable ATP analog (secretion ATPase probe)",
        "chembl_id": "CHEMBL1230989",
        "related_ids": ["CHEMBL1230989"],
        "is_mixture": False,
    },
    {
        "compound": "INP0007",
        "category": "Salicylidene acylhydrazide T3SS anti-virulence probe",
        "chembl_id": "CHEMBL555607",
        "related_ids": ["CHEMBL555607"],
        "is_mixture": False,
    },
    {
        "compound": "SE-1_Hydroxyquinoline",
        "category": "Hydroxyquinoline thiosemicarbazone T3SS ATPase (SctN) scaffold",
        "chembl_id": "",
        "related_ids": [],
        "is_mixture": False,
    },
    {
        "compound": "CB-5083",
        "category": "Quinazoline AAA+ ATPase inhibitor (T6SS ClpV/TssH probe)",
        "chembl_id": "CHEMBL3747513",
        "related_ids": ["CHEMBL3747513"],
        "is_mixture": False,
    },
    {
        "compound": "DBeQ",
        "category": "Dibenzylquinazoline AAA+ ATPase inhibitor (T6SS TssH probe)",
        "chembl_id": "CHEMBL1624459",
        "related_ids": ["CHEMBL1624459"],
        "is_mixture": False,
    },
    {
        "compound": "Quercetin",
        "category": "Flavonoid quorum-sensing & ATPase probe",
        "chembl_id": "CHEMBL50",
        "related_ids": ["CHEMBL50"],
        "is_mixture": False,
    },
]


def _run_chembl_cli(args: List[str], out_path: str) -> Dict[str, Any]:
    """Execute chembl_api.py via uv run and return parsed JSON."""
    cmd = [UV_BIN, "run", CHEMBL_API_SCRIPT] + args + ["--output", out_path]
    subprocess.run(cmd, check=True)
    with open(out_path, encoding="utf-8") as f:
        return json.load(f)


def refresh_cache_via_chembl_api(tmp_dir: str = "/tmp/bps_sub2_refresh") -> None:
    """Refresh data/cache/chembl_medchem_cache.json live via chembl_api.py."""
    os.makedirs(tmp_dir, exist_ok=True)
    all_ids = sorted(
        {
            cid
            for entry in COMPOUND_REGISTRY
            for cid in ([entry["chembl_id"]] + entry["related_ids"])
            if cid
        }
    )
    mols_data = _run_chembl_cli(
        ["molecule", "--ids", ";".join(all_ids), "--limit", "100"],
        os.path.join(tmp_dir, "mols.json"),
    )
    drugs_data = _run_chembl_cli(
        ["drug", "--ids", ";".join(all_ids), "--limit", "100"],
        os.path.join(tmp_dir, "drugs.json"),
    )
    mechs_data = _run_chembl_cli(
        [
            "mechanism",
            "--filter",
            f"parent_molecule_chembl_id__in={','.join(all_ids)}",
            "--limit",
            "200",
        ],
        os.path.join(tmp_dir, "mechs.json"),
    )
    tids = sorted(
        {
            m["target_chembl_id"]
            for m in mechs_data.get("mechanisms", [])
            if m.get("target_chembl_id")
        }
    )
    mt_data = _run_chembl_cli(
        ["target", "--ids", ";".join(tids), "--limit", "100"],
        os.path.join(tmp_dir, "mech_targets.json"),
    )
    inds_data = _run_chembl_cli(
        [
            "drug_indication",
            "--filter",
            f"parent_molecule_chembl_id__in={','.join(all_ids)}",
            "max_phase_for_ind=4.0",
            "--limit",
            "500",
        ],
        os.path.join(tmp_dir, "inds.json"),
    )
    warns_data = _run_chembl_cli(
        [
            "drug_warning",
            "--filter",
            f"parent_molecule_chembl_id__in={','.join(all_ids)}",
            "--limit",
            "300",
        ],
        os.path.join(tmp_dir, "warns.json"),
    )
    bps_t_data = _run_chembl_cli(
        ["target", "--filter", "organism__icontains=pseudomallei", "--limit", "100"],
        os.path.join(tmp_dir, "bps_targets.json"),
    )
    act_prot = _run_chembl_cli(
        [
            "activity",
            "--filter",
            "target_chembl_id__in=CHEMBL3091270,CHEMBL4630896,CHEMBL6067458,CHEMBL6196143",
            "--limit",
            "500",
            "--normalize",
        ],
        os.path.join(tmp_dir, "act_prot.json"),
    )
    act_org1 = _run_chembl_cli(
        [
            "activity",
            "--filter",
            "target_chembl_id=CHEMBL3140323",
            "--limit",
            "500",
            "--offset",
            "0",
            "--normalize",
        ],
        os.path.join(tmp_dir, "act_org1.json"),
    )
    act_org2 = _run_chembl_cli(
        [
            "activity",
            "--filter",
            "target_chembl_id=CHEMBL3140323",
            "--limit",
            "500",
            "--offset",
            "500",
            "--normalize",
        ],
        os.path.join(tmp_dir, "act_org2.json"),
    )
    extra_assays = (
        "CHEMBL4035747,CHEMBL5335030,CHEMBL4044726,CHEMBL5335895,CHEMBL3997501,"
        "CHEMBL3864358,CHEMBL4818636,CHEMBL4818637,CHEMBL3864354,CHEMBL5335031,"
        "CHEMBL3876598,CHEMBL4035749,CHEMBL2412835,CHEMBL3997502,CHEMBL4001627"
    )
    act_extra = _run_chembl_cli(
        [
            "activity",
            "--filter",
            f"assay_chembl_id__in={extra_assays}",
            "--limit",
            "500",
            "--normalize",
        ],
        os.path.join(tmp_dir, "act_extra.json"),
    )
    all_acts = (
        act_prot.get("activities", [])
        + act_org1.get("activities", [])
        + act_org2.get("activities", [])
        + act_extra.get("activities", [])
    )
    doc_ids = sorted(
        {a["document_chembl_id"] for a in all_acts if a.get("document_chembl_id")}
    )
    docs_data = _run_chembl_cli(
        ["document", "--ids", ";".join(doc_ids), "--limit", "100"],
        os.path.join(tmp_dir, "docs.json"),
    )

    existing = json.load(open(CACHE_PATH, encoding="utf-8")) if os.path.exists(CACHE_PATH) else {}
    mols = {}
    for m in mols_data.get("molecules", []):
        ms = dict(m.get("molecule_structures") or {})
        ms.pop("molfile", None)
        mols[m["molecule_chembl_id"]] = {
            "molecule_chembl_id": m["molecule_chembl_id"],
            "pref_name": m.get("pref_name"),
            "max_phase": m.get("max_phase"),
            "first_approval": m.get("first_approval"),
            "molecule_type": m.get("molecule_type"),
            "oral": m.get("oral"),
            "parenteral": m.get("parenteral"),
            "topical": m.get("topical"),
            "black_box_warning": m.get("black_box_warning"),
            "withdrawn_flag": m.get("withdrawn_flag"),
            "atc_classifications": m.get("atc_classifications") or [],
            "molecule_hierarchy": m.get("molecule_hierarchy") or {},
            "molecule_structures": ms,
        }
    cache = {
        "_source": "ChEMBL REST API v34+ via chembl_api.py (CC BY-SA 3.0, https://www.ebi.ac.uk/chembl/)",
        "molecules": mols,
        "drugs": {d["molecule_chembl_id"]: d for d in drugs_data.get("drugs", [])},
        "mechanisms": mechs_data.get("mechanisms", []),
        "mechanism_targets": {
            t["target_chembl_id"]: t for t in mt_data.get("targets", [])
        },
        "indications": inds_data.get("drug_indications", []),
        "warnings": warns_data.get("drug_warnings", []),
        "bps_targets": {
            t["target_chembl_id"]: t for t in bps_t_data.get("targets", [])
        },
        "bps_activities": list({a["activity_id"]: a for a in all_acts}.values()),
        "bps_documents": {
            d["document_chembl_id"]: d for d in docs_data.get("documents", [])
        },
        "maegz_reference_smiles": existing.get("maegz_reference_smiles", {}),
    }
    os.makedirs(os.path.dirname(CACHE_PATH), exist_ok=True)
    with open(CACHE_PATH, "w", encoding="utf-8") as f:
        json.dump(cache, f, indent=2)


def build_drugs_and_warnings(
    cache: Dict[str, Any], db_smiles: Dict[str, str]
) -> pd.DataFrame:
    """Assemble Task 1: data/drug_targets/chembl_drugs_and_warnings.csv."""
    mols = cache["molecules"]
    drugs = cache["drugs"]
    mechs = cache["mechanisms"]
    mech_targets = cache["mechanism_targets"]
    inds = cache["indications"]
    warns = cache["warnings"]
    maegz_ref = cache.get("maegz_reference_smiles", {})

    rows: List[Dict[str, Any]] = []
    for entry in COMPOUND_REGISTRY:
        comp = entry["compound"]
        cid = entry["chembl_id"]
        rel_ids = set(entry["related_ids"])

        m_primary = mols.get(cid, {}) if cid else {}
        rel_mols = [mols[r] for r in entry["related_ids"] if r in mols]
        rel_drugs = [drugs[r] for r in entry["related_ids"] if r in drugs]

        # Canonical SMILES priority: primary ChEMBL structure -> DB drug_molecules -> Maestro ligand prep
        raw_smi = (
            (m_primary.get("molecule_structures") or {}).get("canonical_smiles")
            or db_smiles.get(comp)
            or (maegz_ref.get(comp) or {}).get("smiles")
            or ""
        )
        # Canonicalize via RDKit (preserving mixture components for fixed-dose combinations)
        canon_smi = raw_smi
        if raw_smi:
            mol_obj = Chem.MolFromSmiles(raw_smi)
            if mol_obj is not None:
                canon_smi = Chem.MolToSmiles(mol_obj, isomericSmiles=True, canonical=True)

        # Roll up phase, approval, and routes across primary + constituent records
        own_mols = rel_mols
        own_drugs = rel_drugs

        phases = [
            float(x)
            for x in [m.get("max_phase") for m in own_mols]
            + [d.get("max_phase") for d in own_drugs]
            if x is not None
        ]
        max_phase = max(phases) if phases else (0.0 if not cid else None)

        approvals = [
            int(x)
            for x in [m.get("first_approval") for m in own_mols]
            + [d.get("first_approval") for d in own_drugs]
            if x is not None
        ]
        if entry["is_mixture"] and approvals:
            first_approval: Optional[int] = max(approvals)
        else:
            first_approval = min(approvals) if approvals else None

        mol_type = m_primary.get("molecule_type") or ("Small molecule" if canon_smi else "")

        oral = any(bool(m.get("oral")) for m in own_mols) or any(
            bool(d.get("oral")) for d in own_drugs
        )
        parenteral = any(bool(m.get("parenteral")) for m in own_mols) or any(
            bool(d.get("parenteral")) for d in own_drugs
        )
        bbw = int(
            any(int(m.get("black_box_warning") or 0) == 1 for m in own_mols)
            or any(int(d.get("black_box_warning") or 0) == 1 for d in own_drugs)
        )

        atc_set: List[str] = []
        for m in rel_mols:
            for code in m.get("atc_classifications") or []:
                if code not in atc_set:
                    atc_set.append(code)
        atc_codes = "; ".join(atc_set)

        # Mechanisms of action & target names
        comp_mechs = [
            m
            for m in mechs
            if m.get("molecule_chembl_id") in rel_ids
            or m.get("parent_molecule_chembl_id") in rel_ids
        ]
        # Filter out secondary eukaryotic host MMP targets on doxycycline only after keeping primary ribosomal MOA first
        comp_mechs.sort(
            key=lambda m: (
                0
                if "bacterial" in (m.get("mechanism_of_action") or "").lower()
                or "lactamase" in (m.get("mechanism_of_action") or "").lower()
                or "gyrase" in (m.get("mechanism_of_action") or "").lower()
                or "topoisomerase" in (m.get("mechanism_of_action") or "").lower()
                or "ribosome" in (m.get("mechanism_of_action") or "").lower()
                else 1
            )
        )
        action_types: List[str] = []
        moas: List[str] = []
        tnames: List[str] = []
        for m in comp_mechs:
            at = m.get("action_type")
            moa = m.get("mechanism_of_action")
            tid = m.get("target_chembl_id")
            tname = (mech_targets.get(tid) or {}).get("pref_name") if tid else None
            if at and at not in action_types:
                action_types.append(at)
            if moa and moa not in moas:
                moas.append(moa)
            if tname and tname not in tnames:
                tnames.append(tname)

        # Approved (Phase 4) indications (fall back to clinical-trial indications with phase tag if max_phase < 4)
        comp_inds_p4 = [
            i
            for i in inds
            if (
                i.get("molecule_chembl_id") in rel_ids
                or i.get("parent_molecule_chembl_id") in rel_ids
            )
            and float(i.get("max_phase_for_ind") or 0) >= 4.0
        ]
        ind_terms: List[str] = []
        for i in comp_inds_p4:
            term = i.get("efo_term") or i.get("mesh_heading")
            if term and term not in ind_terms:
                ind_terms.append(term)
        approved_indications = "; ".join(ind_terms)

        # Regulatory warnings
        comp_warns = [
            w
            for w in warns
            if w.get("molecule_chembl_id") in rel_ids
            or w.get("parent_molecule_chembl_id") in rel_ids
        ]
        warn_strs: List[str] = []
        for w in comp_warns:
            wtype = w.get("warning_type") or "Warning"
            wcls = w.get("warning_class") or w.get("efo_term") or ""
            wyr = f", {w['warning_year']}" if w.get("warning_year") else ""
            wctry = w.get("warning_country") or ""
            loc = f" ({wctry}{wyr})" if (wctry or wyr) else ""
            desc = (w.get("warning_description") or "").strip()
            label = f"{wtype}{loc}"
            if wcls:
                label += f": {wcls}"
            if desc:
                label += f" [{desc}]"
            if label not in warn_strs:
                warn_strs.append(label)
        if bbw == 1 and not warn_strs:
            warn_strs.append("Black Box Warning (ChEMBL regulatory flag)")

        chembl_url = (
            f"https://www.ebi.ac.uk/chembl/compound_report_card/{cid}/" if cid else ""
        )

        rows.append(
            {
                "compound": comp,
                "canonical_smiles": canon_smi,
                "chembl_id": cid,
                "max_phase": max_phase if max_phase is not None else "",
                "first_approval": int(first_approval) if first_approval is not None else "",
                "molecule_type": mol_type,
                "oral": bool(oral),
                "parenteral": bool(parenteral),
                "black_box_warning": bbw,
                "atc_codes": atc_codes,
                "action_type": "; ".join(action_types),
                "mechanism_of_action": "; ".join(moas),
                "target_name": "; ".join(tnames),
                "approved_indications": approved_indications,
                "regulatory_warnings": "; ".join(warn_strs),
                "chembl_url": chembl_url,
            }
        )

    return pd.DataFrame(rows)


def _resolve_bps_target(
    rec: Dict[str, Any], uniprot_to_gene: Dict[str, str], bps_targets: Dict[str, Any]
) -> Tuple[str, str, str, str]:
    """Map a ChEMBL B. pseudomallei activity record to (target_name, target_type, uniprot_acc, Gene)."""
    tid = rec.get("target_chembl_id") or ""
    desc = (rec.get("assay_description") or "").lower()

    # 1. Explicit ChEMBL SINGLE PROTEIN targets in B. pseudomallei
    if tid in bps_targets and bps_targets[tid].get("target_type") == "SINGLE PROTEIN":
        tinfo = bps_targets[tid]
        accs = tinfo.get("accessions") or []
        uacc = accs[0] if accs else ""
        gene = uniprot_to_gene.get(uacc, "")
        tname = tinfo.get("pref_name") or ""
        if uacc == "Q63J95":
            tname = "Peptidyl-prolyl cis-trans isomerase Mip"
        return (tname, "SINGLE PROTEIN", uacc, gene)

    # 2. Biochemical enzyme assays filed under ChEMBL UNCHECKED (CHEMBL612545)
    if tid == "CHEMBL612545":
        if "mip" in desc:
            uacc = "Q63J95"
            return (
                "Peptidyl-prolyl cis-trans isomerase Mip",
                "SINGLE PROTEIN",
                uacc,
                uniprot_to_gene.get(uacc, "BPS_RS28695"),
            )
        if "beta-ca" in desc or "beta carbonic anhydrase" in desc or "carbonic anhydrase beta" in desc or "beta-carbonic anhydrase" in desc:
            uacc = "Q63Y17"
            return (
                "Beta-carbonic anhydrase (Can)",
                "SINGLE PROTEIN",
                uacc,
                uniprot_to_gene.get(uacc, "BPS_RS01955"),
            )
        if "gamma-ca" in desc or "gamma carbonic anhydrase" in desc or "carbonic anhydrase gamma" in desc or "gamma-carbonic anhydrase" in desc:
            uacc = "Q63SQ4"
            return (
                "Gamma-carbonic anhydrase",
                "SINGLE PROTEIN",
                uacc,
                uniprot_to_gene.get(uacc, "BPS_RS12120"),
            )
        if "methionine aminopeptidase" in desc:
            uacc = "Q63T11"
            return (
                "Methionine aminopeptidase 1 (Map)",
                "SINGLE PROTEIN",
                uacc,
                uniprot_to_gene.get(uacc, "BPS_RS11525"),
            )

    # 3. Whole-cell B. pseudomallei organism assays (MIC / MIC50 / MIC90 / whole-cell IC50 / Inhibition)
    return ("Burkholderia pseudomallei", "ORGANISM", "", "")


def build_bioactivities(
    cache: Dict[str, Any],
    uniprot_to_gene: Dict[str, str],
    chembl_to_atlas_name: Dict[str, str],
) -> pd.DataFrame:
    """Assemble Task 2: data/drug_targets/chembl_bioactivities.csv."""
    allowed_types = {"MIC", "MIC50", "MIC90", "IC50", "Ki", "Kd", "EC50", "Inhibition"}
    molar_units = {"nm": 1.0, "um": 1e3, "µm": 1e3, "mm": 1e6, "m": 1e9, "pm": 1e-3}
    bps_targets = cache["bps_targets"]
    bps_docs = cache["bps_documents"]

    # Sort so non-duplicate records come first
    raw_acts = sorted(
        cache["bps_activities"],
        key=lambda a: (int(a.get("potential_duplicate") or 0), int(a.get("activity_id") or 0)),
    )

    seen_keys = set()
    rows: List[Dict[str, Any]] = []
    for a in raw_acts:
        stype = (a.get("standard_type") or "").strip()
        if stype not in allowed_types:
            continue
        if a.get("data_validity_comment"):
            continue
        sval_raw = a.get("standard_value")
        if sval_raw is None:
            continue
        try:
            sval = float(sval_raw)
        except (TypeError, ValueError):
            continue

        tid = a.get("target_chembl_id") or ""
        desc = a.get("assay_description") or ""
        if tid not in ("CHEMBL3140323", "CHEMBL3091270", "CHEMBL6067458", "CHEMBL6196143") and "pseudomallei" not in desc.lower():
            continue

        tname, ttype, uacc, gene = _resolve_bps_target(a, uniprot_to_gene, bps_targets)
        doc_id = a.get("document_chembl_id") or ""
        doc_info = bps_docs.get(doc_id) or {}
        pmid = doc_info.get("pubmed_id")
        doc_year = a.get("document_year") or doc_info.get("year")

        mcid = a.get("molecule_chembl_id") or ""
        srel = (a.get("standard_relation") or "=").strip()
        sunits = (a.get("standard_units") or "").strip()

        dedup_key = (mcid, stype, srel, round(sval, 6), sunits, tname, desc, str(pmid or ""))
        if dedup_key in seen_keys:
            continue
        seen_keys.add(dedup_key)

        # Normalized nM value for molar endpoints (IC50, Ki, Kd, EC50, or molar MIC in uM/nM);
        # preserve ug.mL-1 for mass-per-volume whole-cell MIC / MIC90 endpoints.
        norm_nm = a.get("normalized_value_nM")
        if norm_nm is None and sunits.lower() in molar_units:
            norm_nm = sval * molar_units[sunits.lower()]

        cname = a.get("molecule_pref_name") or chembl_to_atlas_name.get(mcid) or ""
        pchembl = a.get("pchembl_value")

        rows.append(
            {
                "activity_id": int(a["activity_id"]),
                "molecule_chembl_id": mcid,
                "compound_name": cname,
                "smiles": a.get("canonical_smiles") or "",
                "standard_type": stype,
                "standard_relation": srel,
                "standard_value": sval,
                "standard_units": sunits,
                "normalized_value_nM": round(float(norm_nm), 4) if norm_nm is not None else "",
                "pchembl_value": float(pchembl) if pchembl is not None else "",
                "target_chembl_id": tid,
                "target_name": tname,
                "target_type": ttype,
                "uniprot_acc": uacc,
                "Gene": gene,
                "assay_description": desc,
                "document_year": int(doc_year) if doc_year is not None else "",
                "pubmed_id": int(pmid) if pmid is not None else "",
            }
        )

    df = pd.DataFrame(rows)
    df.sort_values(
        by=["target_type", "Gene", "standard_type", "standard_value", "activity_id"],
        ascending=[False, True, True, True, True],
        inplace=True,
    )
    return df.reset_index(drop=True)


# Ionizable primary aliphatic amine SMARTS (Richter et al., Nature 2017 eNTRY rule):
# sp3 primary amine (-NH2 / -NH3+) bonded to saturated carbon, excluding amides,
# thioamides, ureas, amidines/guanidines, sulfonamides, hydrazines, and hydroxylamines.
PRIMARY_ALIPHATIC_AMINE_SMARTS = Chem.MolFromSmarts(
    "[NX3,NX4+;H2,H3;!$(NC=[O,S,N]);!$(NS(=O)=O);!$(N-N);!$(N-O);!$(Na);!$(N=C);!$(N#C)][CX4]"
)


def _refine_ph74_microstate(parent_smi: str) -> Tuple[str, int, Chem.Mol]:
    """Run standardize_to_ph74 and refine non-basic N-linkages (thioureas, hydrazones,
    phosphoramidates) and polyphosphate diester groups (pKa ~ 1.5-2.0)."""
    ph74_info = standardize_to_ph74(parent_smi)
    mol_ph74 = Chem.MolFromSmiles(ph74_info["SMILES_pH74"])
    if mol_ph74 is None:
        mol_ph74 = Chem.MolFromSmiles(parent_smi)
        return parent_smi, 0, mol_ph74

    rw = Chem.RWMol(mol_ph74)
    # 1. Revert over-protonated non-basic nitrogens: thioureas (NC=S), hydrazones (NN=C), phosphoramidates (NP=O)
    non_basic_pat = Chem.MolFromSmarts("[NX4+;!H0;$(NC=S),$(NN=C),$(NP=O)]")
    if non_basic_pat:
        for (n_idx,) in rw.GetSubstructMatches(non_basic_pat):
            atom = rw.GetAtomWithIdx(n_idx)
            if atom.GetFormalCharge() == 1:
                atom.SetFormalCharge(0)
                if atom.GetNumExplicitHs() > 0:
                    atom.SetNumExplicitHs(atom.GetNumExplicitHs() - 1)

    # 2. Deprotonate internal polyphosphate / imidodiphosphate diester -P(=O)(OH)- groups (pKa ~ 1.5-2.0)
    polyphos_pat = Chem.MolFromSmarts("[PX4](=O)([OX2H1])([OX2,NX3])[OX2,NX3]")
    if polyphos_pat:
        for match in rw.GetSubstructMatches(polyphos_pat):
            o_idx = match[2]
            atom = rw.GetAtomWithIdx(o_idx)
            if atom.GetFormalCharge() == 0:
                atom.SetFormalCharge(-1)
                atom.SetNumExplicitHs(0)

    Chem.SanitizeMol(rw)
    refined = rw.GetMol()
    smi_out = Chem.MolToSmiles(refined, isomericSmiles=True, canonical=True)
    net_chg = sum(a.GetFormalCharge() for a in refined.GetAtoms())
    return smi_out, int(net_chg), refined


def _true_physiological_zwitterion(mol_ph74: Chem.Mol) -> bool:
    """True when pH 7.4 microstate bears both cationic and anionic sites outside dipolar nitro/N-oxide groups."""
    if mol_ph74 is None:
        return False
    dipolar_pos = set()
    dipolar_neg = set()
    for pat_str in ("[N+,n+](=O)[O-]", "[N+,n+][O-]"):
        pat = Chem.MolFromSmarts(pat_str)
        if pat:
            for match in mol_ph74.GetSubstructMatches(pat):
                for idx in match:
                    chg = mol_ph74.GetAtomWithIdx(idx).GetFormalCharge()
                    if chg > 0:
                        dipolar_pos.add(idx)
                    elif chg < 0:
                        dipolar_neg.add(idx)
    pos_sites = sum(
        1
        for a in mol_ph74.GetAtoms()
        if a.GetFormalCharge() > 0 and a.GetIdx() not in dipolar_pos
    )
    neg_sites = sum(
        1
        for a in mol_ph74.GetAtoms()
        if a.GetFormalCharge() < 0 and a.GetIdx() not in dipolar_neg
    )
    return bool(pos_sites > 0 and neg_sites > 0)


def build_medchem_descriptors(drugs_df: pd.DataFrame) -> pd.DataFrame:
    """Assemble Task 3: data/drug_targets/medchem_descriptors.csv."""
    pains_cat = get_filter_catalog(include_pains=True, include_brenk=False, include_nih=False)
    brenk_cat = get_filter_catalog(include_pains=False, include_brenk=True, include_nih=False)

    reg_by_name = {r["compound"]: r for r in COMPOUND_REGISTRY}
    rows: List[Dict[str, Any]] = []

    for _, drow in drugs_df.iterrows():
        comp = drow["compound"]
        reg = reg_by_name[comp]
        if reg["is_mixture"]:
            # Single-molecule physicochemical & porin-entry descriptors apply to covalent species;
            # constituent drugs (Amoxicillin, Clavulanic_acid, Trimethoprim, Sulfamethoxazole) are included individually.
            continue

        smi = drow["canonical_smiles"]
        if not smi:
            continue
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue

        # Strip counterions if any while preserving stereochemistry (avoid tautomer scrambling on tetracyclines)
        frag_parent = rdMolStandardize.FragmentParent(mol)
        Chem.SanitizeMol(frag_parent)
        parent_smi = Chem.MolToSmiles(frag_parent, isomericSmiles=True, canonical=True)

        # Canonical 13 descriptors + CNS_MPO + SA_Score via cheminformatics-core descriptors.py
        desc = compute_standard_descriptors(frag_parent, style="short", include_sa_score=True)
        cns_mpo = calculate_cns_mpo(frag_parent)
        sa_score = round(float(calculate_sa_score(frag_parent)), 2)
        ro5_viols, _ = calculate_rule_of_5(frag_parent)
        veber_pass, _ = calculate_veber_rules(frag_parent)

        # Structural alerts via cheminformatics-core filter_catalogs.py
        p_matches = [m.GetDescription() for m in pains_cat.GetMatches(frag_parent)]
        b_matches = [m.GetDescription() for m in brenk_cat.GetMatches(frag_parent)]
        pains_str = "; ".join(dict.fromkeys(p_matches)) if p_matches else "None"
        brenk_str = "; ".join(dict.fromkeys(b_matches)) if b_matches else "None"

        # Physiological pH 7.4 microstate via standardize_physiological_ionization.py + polyphosphate/thiourea refinement
        ph74_smi, ph74_charge, mol_ph74 = _refine_ph74_microstate(parent_smi)
        is_zwit = _true_physiological_zwitterion(mol_ph74)

        # Gram-negative porin accumulation (eNTRY rule proxy: ionizable primary aliphatic amine or zwitterion + RotB <= 5)
        has_prim_amine = bool(
            frag_parent.HasSubstructMatch(PRIMARY_ALIPHATIC_AMINE_SMARTS)
        )
        rotb = int(desc["RotB"])
        gram_neg_favorable = bool((has_prim_amine or is_zwit) and rotb <= 5)

        rows.append(
            {
                "compound": comp,
                "category": reg["category"],
                "chembl_id": drow["chembl_id"],
                "canonical_smiles": parent_smi,
                "MW": desc["MW"],
                "cLogP": desc["cLogP"],
                "TPSA": desc["TPSA"],
                "HBD": desc["HBD"],
                "HBA": desc["HBA"],
                "RotB": rotb,
                "Fsp3": desc["Fsp3"],
                "HeavyAtoms": desc["HeavyAtoms"],
                "Rings": desc["Rings"],
                "AromaticRings": desc["AromaticRings"],
                "AliphaticRings": desc["AliphaticRings"],
                "QED": desc["QED"],
                "SA_Score": desc.get("SA_Score", sa_score),
                "CNS_MPO": cns_mpo,
                "Lipinski_violations": ro5_viols,
                "Veber_pass": veber_pass,
                "PAINS_alerts": pains_str,
                "Brenk_alerts": brenk_str,
                "pH74_smiles": ph74_smi,
                "pH74_formal_charge": ph74_charge,
                "is_zwitterion": is_zwit,
                "has_primary_amine": has_prim_amine,
                "gram_neg_entry_favorable": gram_neg_favorable,
            }
        )

    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Build ChEMBL drug/warning, B. pseudomallei bioactivity, and RDKit medchem CSV tables."
    )
    parser.add_argument(
        "--refresh-cache",
        action="store_true",
        help="Re-query ChEMBL REST API via chembl_api.py before generating CSVs.",
    )
    args = parser.parse_args()

    if args.refresh_cache or not os.path.exists(CACHE_PATH):
        refresh_cache_via_chembl_api()

    with open(CACHE_PATH, encoding="utf-8") as f:
        cache = json.load(f)

    # Read-only SQLite connection (strictly never modifies database/bps_transcriptome.db)
    con = sqlite3.connect(f"file:{DB_PATH}?mode=ro", uri=True)
    dm_df = pd.read_sql("SELECT drug, smiles FROM drug_molecules", con)
    genes_df = pd.read_sql(
        "SELECT Gene, UniProt FROM genes WHERE UniProt IS NOT NULL AND UniProt != ''",
        con,
    )
    con.close()

    db_smiles = {
        str(r["drug"]): str(r["smiles"])
        for _, r in dm_df.dropna(subset=["smiles"]).iterrows()
    }
    uniprot_to_gene = {
        str(r["UniProt"]).strip(): str(r["Gene"]).strip()
        for _, r in genes_df.iterrows()
    }

    os.makedirs(OUT_DIR, exist_ok=True)

    drugs_df = build_drugs_and_warnings(cache, db_smiles)
    drugs_df.to_csv(OUT_DRUGS, index=False)

    chembl_to_atlas = {}
    for entry in COMPOUND_REGISTRY:
        for rid in ([entry["chembl_id"]] + entry["related_ids"]):
            if rid:
                chembl_to_atlas[rid] = entry["compound"]

    bioact_df = build_bioactivities(cache, uniprot_to_gene, chembl_to_atlas)
    bioact_df.to_csv(OUT_BIOACT, index=False)

    medchem_df = build_medchem_descriptors(drugs_df)
    medchem_df.to_csv(OUT_MEDCHEM, index=False)

    print(f"Wrote {OUT_DRUGS}: {len(drugs_df)} rows x {drugs_df.shape[1]} cols")
    print(f"Wrote {OUT_BIOACT}: {len(bioact_df)} rows x {bioact_df.shape[1]} cols")
    print(f"Wrote {OUT_MEDCHEM}: {len(medchem_df)} rows x {medchem_df.shape[1]} cols")


if __name__ == "__main__":
    main()
