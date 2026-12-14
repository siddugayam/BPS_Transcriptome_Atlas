#!/usr/bin/env python3
"""43_host_targets_and_literature.py — Build the Host-Directed Therapy (HDT),
Host Reactome Pathway Enrichment, and Curated Open-Access Translational Literature
layers for the Burkholderia pseudomallei Transcriptome Atlas.

Reproduces deterministically from cached official skill wrapper outputs in
`data/cache/host_targets_and_literature/` (or refreshes from live APIs via
`/home/beerus/.local/bin/uv run` against `reactome_analysis.py`, `query_opentargets.py`,
`hpa_cli.py`, and `europepmc_api.py` when `--refresh` is passed):
  1. `data/host_response/host_reactome_pathways.csv`
  2. `data/host_response/host_directed_targets.csv`
  3. `data/literature/curated_literature.csv`

Reads `database/bps_transcriptome.db` strictly in read-only mode (`?mode=ro`).
Does NOT modify `database/bps_transcriptome.db`, `webapp/`, or `SHA256SUMS.txt`.
"""
from __future__ import annotations

import argparse
import csv
import html
import json
import os
import re
import sqlite3
import subprocess
import sys
import tempfile

BASE = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DB_PATH = os.path.join(BASE, "database", "bps_transcriptome.db")
CACHE_DIR = os.path.join(BASE, "data", "cache", "host_targets_and_literature")
HDT_RAW_DIR = os.path.join(CACHE_DIR, "hdt_raw")

OUT_HOST_DIR = os.path.join(BASE, "data", "host_response")
OUT_LIT_DIR = os.path.join(BASE, "data", "literature")
OUT_REACTOME_CSV = os.path.join(OUT_HOST_DIR, "host_reactome_pathways.csv")
OUT_HDT_CSV = os.path.join(OUT_HOST_DIR, "host_directed_targets.csv")
OUT_LIT_CSV = os.path.join(OUT_LIT_DIR, "curated_literature.csv")

UV_BIN = "/home/beerus/.local/bin/uv"
REACTOME_CLI = "/home/beerus/.gemini/config/plugins/structural-biology/skills/reactome_database/scripts/reactome_analysis.py"
OT_CLI = "/home/beerus/.gemini/config/plugins/genomics/skills/opentargets_database/scripts/query_opentargets.py"
HPA_CLI = "/home/beerus/.gemini/config/plugins/structural-biology/skills/human_protein_atlas_database/scripts/hpa_cli.py"
EPMC_CLI = "/home/beerus/.gemini/config/plugins/scientific-literature/skills/literature_search_europepmc/scripts/europepmc_api.py"

# 32 biologically curated infected-host innate-immune, nutritional-immunity, and druggable signaling genes
# (mouse symbol -> human symbol, clinical/immunological role in melioidosis, translational HDT safety context)
HDT_PANEL = [
    (
        "S100a9", "S100A9",
        "Calprotectin MRP14 subunit; chelates Zn2+/Mn2+ (nutritional immunity) and acts as an extracellular TLR4/RAGE alarmin driving neutrophil hyperinflammation",
        "Excess blockade may impair extracellular metal starvation; selective extracellular alarmin inhibition preserves phagocytic killing.",
    ),
    (
        "S100a8", "S100A8",
        "Calprotectin MRP8 heterodimer partner with S100A9; dominant myeloid DAMP and antimicrobial divalent-metal chelator in infected spleen and lung",
        "Systemic neutralization requires preserving local mucosal/abscess nutritional immunity against B. pseudomallei.",
    ),
    (
        "B2m", "B2M",
        "Beta-2-microglobulin invariant light chain stabilizing MHC class I and non-classical HLA complexes for CD8+ T-cell recognition of cytosolic bacteria",
        "Essential for CD8+ cytotoxic T-cell surveillance of cytosolic B. pseudomallei; biomarker of systemic immune activation and renal clearance.",
    ),
    (
        "Lyz2", "LYZ",
        "Muramidase (lysozyme) secreted by neutrophils and macrophages; hydrolyzes bacterial peptidoglycan beta-(1,4)-glycosidic linkages",
        "Protective innate antimicrobial effector; not a target for inhibition during active bacterial infection.",
    ),
    (
        "Cd74", "CD74",
        "MHC class II invariant chain chaperone and high-affinity cell-surface receptor for macrophage migration inhibitory factor (MIF)",
        "Blocking MIF-CD74 signaling attenuates lethal Gram-negative septic shock in preclinical models while preserving MHC-II antigen loading.",
    ),
    (
        "Gpx1", "GPX1",
        "Cytosolic selenoenzyme glutathione peroxidase 1; detoxifies hydrogen peroxide generated during intense phagocyte respiratory burst",
        "Host cytoprotective antioxidant limiting bystander tissue necrosis during septic oxidative stress; selenium repletion supports enzymatic activity.",
    ),
    (
        "Ppia", "PPIA",
        "Peptidyl-prolyl cis-trans isomerase A (cyclophilin A); intracellular immunophilin and secreted DAMP engaging CD147 to amplify leukocyte chemotaxis",
        "Calcineurin-immunosuppressive cyclosporine increases intracellular infection risk; non-immunosuppressive cyclophilin inhibitors (e.g. alisporivir) avoid T-cell suppression.",
    ),
    (
        "Plac8", "PLAC8",
        "Onzin phagolysosomal membrane-associated effector; promotes neutrophil and macrophage intracellular bacterial killing",
        "Protective phagolysosomal host-defense protein; loss impairs intracellular pathogen clearance.",
    ),
    (
        "Cd24a", "CD24",
        "GPI-anchored sialoglycoprotein immune checkpoint engaging Siglec-10/G to restrain DAMP-triggered NF-kB tissue immunopathology while sparing PAMP sensing",
        "Agonistic fusion biologics (CD24Fc) selectively dampen tissue-damage DAMP inflammation without ablating pathogen recognition.",
    ),
    (
        "Il1b", "IL1B",
        "Canonical inflammasome-processed pyrogenic cytokine; drives massive pulmonary/splenic neutrophil influx and elastase-mediated tissue necrosis in acute melioidosis",
        "Preclinical melioidosis models show IL-1B blockade (or upstream glyburide/NLRP3 inhibition) reduces lethal lung immunopathology; monitor secondary infection risk.",
    ),
    (
        "Lcn2", "LCN2",
        "Lipocalin-2 (NGAL/siderocalin); sequesters bacterial ferric siderophores to enforce nutritional iron starvation during bacteremia",
        "Protective nutritional-immunity effector and acute kidney injury biomarker; B. pseudomallei malleobactin partially evades siderocalin.",
    ),
    (
        "Prdx2", "PRDX2",
        "2-Cys peroxiredoxin-2; scavenges phagocyte H2O2 intracellularly and acts as a redox-regulated macrophage DAMP when secreted",
        "Intracellular activity protects erythrocytes and leukocytes from oxidative hemolysis during severe bacteremic sepsis.",
    ),
    (
        "Srgn", "SRGN",
        "Serglycin granule proteoglycan scaffold; packages cationic proteases (elastase, cathepsin G) and granzymes in neutrophils, NK cells, and CTLs",
        "Structural scaffold for azurophilic and cytotoxic granules; inhibition could impair granule protease packaging.",
    ),
    (
        "Ctsb", "CTSB",
        "Lysosomal cysteine protease cathepsin B; mediates phagolysosomal antigen processing and triggers NLRP3 inflammasome activation upon phagosomal rupture",
        "Phagosomal escape of B. pseudomallei via T3SS-3 releases cathepsin B into cytosol, amplifying pyroptotic cell death.",
    ),
    (
        "Ctsd", "CTSD",
        "Lysosomal aspartyl endopeptidase cathepsin D; degrades phagocytosed bacterial proteins and regulates macrophage apoptosis during intracellular infection",
        "Open Targets flags retinal photoreceptor toxicity for systemic CTSD inhibitors; host-protective role in lysosomal proteolysis.",
    ),
    (
        "Stat1", "STAT1",
        "Master transcription factor of IFN-gamma and type I IFN signaling; induces macrophage iNOS, guanylate-binding proteins (GBPs), and phagosomal microbicidal programs",
        "Indispensable for survival in melioidosis (IFN-gamma/STAT1 loss causes fulminant bacteremia); HDT must preserve or augment, never inhibit, STAT1 in acute phase.",
    ),
    (
        "Nfkbia", "NFKBIA",
        "IkappaB-alpha negative-feedback inhibitor sequestering NF-kB dimers in the cytosol; rapidly resynthesized during sustained TLR/cytokine signaling",
        "Open Targets notes hepatotoxicity and gastrointestinal toxicity liabilities in pathway modulators; core homeostatic brake on cytokine storm.",
    ),
    (
        "Cxcl2", "CXCL2",
        "Macrophage inflammatory protein-2 alpha (MIP-2a); potent CXCR2 chemokine recruiting neutrophils into infected spleen and pulmonary alveoli",
        "Excessive CXCR2-axis neutrophil influx drives necrotizing pneumonia and abscess formation in melioidosis, though baseline recruitment is needed early.",
    ),
    (
        "Sod2", "SOD2",
        "Mitochondrial manganese superoxide dismutase; protects host macrophages and parenchymal mitochondria from superoxide-induced bioenergetic collapse",
        "Essential cytoprotective enzyme (Open Targets notes hepatotoxicity/neuropathy associations upon disruption); preserves organ function in sepsis.",
    ),
    (
        "Icam1", "ICAM1",
        "Endothelial and leukocyte intercellular adhesion molecule-1 (CD54); mediates firm beta2-integrin leukocyte arrest and transendothelial migration",
        "Prior clinical anti-ICAM1 mAb (enlimomab) showed adverse complement/fever reactions; cautious modulation required in bacteremic sepsis.",
    ),
    (
        "Nos2", "NOS2",
        "Inducible nitric oxide synthase (iNOS); generates reactive nitrogen species (NO/peroxynitrite) upon IFN-gamma/TNF macrophage activation",
        "Non-selective NOS inhibition (tilarginine) failed in septic shock trials, and NO contributes to macrophage bacteriostasis against B. pseudomallei.",
    ),
    (
        "Mmp8", "MMP8",
        "Neutrophil collagenase-2; degrades fibrillar type I-III collagen during abscess cavitation and correlates with human sepsis mortality",
        "Sub-antimicrobial/eradication-phase doxycycline directly inhibits host MMP8 alongside bacterial 30S ribosomes — dual host-pathogen benefit.",
    ),
    (
        "Jak2", "JAK2",
        "Non-receptor tyrosine kinase transducing IFN-gamma, IL-6, IL-12, and GM-CSF receptor signaling across myeloid and lymphoid compartments",
        "FDA boxed warning for serious bacterial/opportunistic infections and thrombosis; JAK2 blockade risks ablating protective IFN-gamma macrophage immunity in melioidosis.",
    ),
    (
        "Casp1", "CASP1",
        "Canonical inflammasome cysteine protease; cleaves gasdermin D (pyroptosis) and matures pro-IL-1B and pro-IL-18",
        "Dual role in melioidosis: Caspase-1/IL-18/pyroptosis eliminates intracellular replicative niches, whereas excess IL-1B drives neutrophil lung injury.",
    ),
    (
        "Tlr4", "TLR4",
        "Innate pattern-recognition receptor for Gram-negative lipid A / LPS; initiates MyD88 and TRIF pro-inflammatory cascades",
        "Phase 3 TLR4 antagonists (eritoran, resatorvid) were neutral in all-cause sepsis RCTs; B. pseudomallei lipid A is less endotoxic than E. coli LPS.",
    ),
    (
        "Mmp9", "MMP9",
        "Gelatinase B secreted from tertiary neutrophil granules; degrades basement membrane collagen IV, promoting vascular leak and necrotizing tissue damage",
        "Selective MMP9 mAb (andecaliximab) and doxycycline show favorable tolerability; attractive adjunctive HDT to limit pulmonary/splenic necrosis.",
    ),
    (
        "Nlrp3", "NLRP3",
        "Cytosolic sensor of K+ efflux, ROS, and lysosomal damage assembling the canonical inflammasome in B. pseudomallei-infected macrophages",
        "Pharmacologic NLRP3 inhibition (MCC950; diabetic sulfonylurea glyburide in Thai cohorts) reduces hyperinflammatory mortality while NLRC4 still clears intracellular bacteria.",
    ),
    (
        "Ptgs2", "PTGS2",
        "Inducible cyclooxygenase-2 (COX-2); synthesizes prostaglandin E2 (PGE2), which suppresses macrophage bactericidal reactive oxygen/nitrogen killing of B. pseudomallei",
        "COX-2 inhibition (celecoxib/NSAIDs) restores macrophage killing and improves murine melioidosis survival; clinical caution for renal perfusion & GI/CV risk in sepsis.",
    ),
    (
        "Tlr2", "TLR2",
        "Cell-surface innate receptor recognizing bacterial lipopeptides and B. pseudomallei LPS/PAMPs; paradoxically drives deleterious hyperinflammation in murine melioidosis",
        "Landmark Wiersinga et al. studies showed Tlr2-/- mice are protected from lethal B. pseudomallei pneumonia/sepsis, making TLR2 antagonism (tomaralimab) a prime HDT concept.",
    ),
    (
        "Ccl2", "CCL2",
        "Monocyte chemoattractant protein-1 (MCP-1); recruits CCR2+ Ly6Chi inflammatory monocytes to sites of bacterial replication",
        "Inflammatory monocytes supply essential iNOS/TNF defense early but fuel chronic granulomatous tissue pathology if unrestrained.",
    ),
    (
        "Tnf", "TNF",
        "Tumor necrosis factor-alpha; orchestrates macrophage bactericidal activation and granuloma integrity, yet mediates refractory septic shock at supraphysiologic levels",
        "FDA boxed warning for severe intracellular infections (TB, invasive fungi, Burkholderia); anti-TNF neutralization markedly worsens experimental melioidosis mortality.",
    ),
    (
        "Il6", "IL6",
        "Pleiotropic acute-phase cytokine driving hepatic CRP/saa/hepcidin synthesis, fever, and sepsis severity stratification in melioidosis",
        "Elevated plasma IL-6 strongly predicts mortality in human melioidosis, but systemic anti-IL-6 mAbs carry secondary bacterial infection risk without secure antibiotic cover.",
    ),
]

# Preferred clinically recognizable host-directed drugs when a target has dozens of entries (e.g. PTGS2, JAK2, TNF)
PREFERRED_DRUGS = {
    "PTGS2": ["CELECOXIB", "ETORICOXIB", "PARECOXIB", "MELOXICAM", "DICLOFENAC", "IBUPROFEN", "NAPROXEN"],
    "JAK2": ["BARICITINIB", "RUXOLITINIB", "TOFACITINIB", "UPADACITINIB HEMIHYDRATE", "FEDRATINIB", "PACRITINIB", "MOMELOTINIB"],
    "TNF": ["INFLIXIMAB", "ADALIMUMAB", "ETANERCEPT", "CERTOLIZUMAB PEGOL", "GOLIMUMAB", "AFELIMOMAB"],
    "IL1B": ["CANAKINUMAB", "RILONACEPT", "GEVOKIZUMAB", "LUTIKIZUMAB", "CDP-484"],
    "IL6": ["SILTUXIMAB", "OLOKIZUMAB", "ZILTIVEKIMAB", "CLAZAKIZUMAB", "SIRUKUMAB"],
    "MMP8": ["DOXYCYCLINE", "REBIMASTAT", "CTS-1027"],
    "MMP9": ["ANDECALIXIMAB", "MARIMASTAT", "REBIMASTAT", "AZD-1236", "CTS-1027"],
    "TLR4": ["ERITORAN", "RESATORVID"],
    "NOS2": ["TILARGININE", "GW-274150", "KD7040"],
}

STAGE_RANK = {
    "APPROVAL": 6,
    "PHASE_4": 6,
    "PHASE_3": 5,
    "PHASE_2_3": 4,
    "PHASE_2": 3,
    "PHASE_1_2": 2,
    "PHASE_1": 1,
    "IND": 1,
    "PHASE_0": 0,
    "UNKNOWN": -1,
    "WITHDRAWAL": -2,
}

STAGE_LABEL = {
    6: "Approved",
    5: "Phase 3",
    4: "Phase 2/3",
    3: "Phase 2",
    2: "Phase 1/2",
    1: "Phase 1",
    0: "Phase 0",
}


def get_readonly_db() -> sqlite3.Connection:
    return sqlite3.connect(f"file:{DB_PATH}?mode=ro", uri=True)


def fetch_top_mouse_genes(con: sqlite3.Connection, top_n: int = 200) -> list[tuple[str, str, float]]:
    cur = con.cursor()
    cur.execute(
        """
        SELECT Gene_ENS, Symbol,
               (ERR7428441 + ERR7428442 + ERR7428443 + ERR7428444) / 4.0 AS mean_tpm
        FROM host_mouse_expression
        WHERE Symbol IS NOT NULL AND Symbol != ''
          AND Symbol NOT GLOB 'mt-*'
          AND Symbol NOT GLOB 'Rpl*'
          AND Symbol NOT GLOB 'Rps*'
          AND Symbol NOT GLOB 'Gm*'
          AND Symbol NOT LIKE 'mt-%'
          AND Symbol NOT LIKE 'Rpl%'
          AND Symbol NOT LIKE 'Rps%'
          AND Symbol NOT LIKE 'Gm%'
        ORDER BY mean_tpm DESC
        LIMIT ?
        """,
        (top_n,),
    )
    return [(r[0], r[1], float(r[2])) for r in cur.fetchall()]


def refresh_caches(con: sqlite3.Connection) -> None:
    """Refresh all cached API JSONs exclusively using the 4 official skill CLI wrappers via uv."""
    os.makedirs(HDT_RAW_DIR, exist_ok=True)
    top200 = fetch_top_mouse_genes(con, 200)
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as tf:
        tf.write("\n".join(sym for _, sym, _ in top200) + "\n")
        genes_file = tf.name
    try:
        subprocess.run(
            [
                UV_BIN, "run", REACTOME_CLI, "analyze-projection",
                "--file", genes_file, "--fdr", "0.05", "--page-size", "500",
                "--output", os.path.join(CACHE_DIR, "reactome_projection.json"),
            ],
            check=True,
        )
    finally:
        if os.path.exists(genes_file):
            os.remove(genes_file)

    with open(os.path.join(CACHE_DIR, "reactome_projection.json")) as f:
        token = json.load(f).get("summary", {}).get("token")
    if token:
        subprocess.run(
            [
                UV_BIN, "run", REACTOME_CLI, "download-found",
                "--token", token,
                "--output", os.path.join(CACHE_DIR, "reactome_found_entities.csv"),
            ],
            check=True,
        )

    for slug, q in [
        ("melioidosis", "melioidosis"),
        ("sepsis", "sepsis"),
        ("pneumonia", "bacterial pneumonia"),
        ("burkholderia", "Burkholderia"),
    ]:
        subprocess.run(
            [
                UV_BIN, "run", OT_CLI,
                "--output", os.path.join(CACHE_DIR, f"ot_search_{slug}.json"),
                "search-disease", q,
            ],
            check=True,
        )

    resolved = {}
    for m_sym, h_sym, _, _ in HDT_PANEL:
        res_path = os.path.join(HDT_RAW_DIR, f"hpa_resolve_{h_sym}.json")
        subprocess.run([UV_BIN, "run", HPA_CLI, "resolve-ensembl-id", h_sym, "--output", res_path], check=True)
        with open(res_path) as f:
            ensg = json.load(f)["ensembl_id"]
        resolved[h_sym] = {"mouse_symbol": m_sym, "human_symbol": h_sym, "ensembl_id": ensg}
        subprocess.run(
            [UV_BIN, "run", HPA_CLI, "get-atlas-entry", ensg, "--output", os.path.join(HDT_RAW_DIR, f"hpa_entry_{ensg}.json")],
            check=True,
        )
        subprocess.run(
            [
                UV_BIN, "run", HPA_CLI, "get-tissue-expression", ensg,
                "--tissues", "lung,spleen,bone marrow,lymph node",
                "--output", os.path.join(HDT_RAW_DIR, f"hpa_tissue_{ensg}.json"),
            ],
            check=True,
        )
        subprocess.run(
            [
                UV_BIN, "run", OT_CLI, "--limit", "100",
                "--output", os.path.join(HDT_RAW_DIR, f"ot_druggability_{ensg}.json"),
                "get-target-druggability", ensg,
            ],
            check=True,
        )
    with open(os.path.join(HDT_RAW_DIR, "resolved_index.json"), "w") as f:
        json.dump(resolved, f, indent=2)

    all_ensgs = [v["ensembl_id"] for v in resolved.values()]
    q_drugs = """
    query getDrugs($ids: [String!]!) {
      targets(ensemblIds: $ids) {
        id approvedSymbol approvedName
        drugAndClinicalCandidates {
          count
          rows {
            maxClinicalStage
            drug {
              id name drugType maximumClinicalStage
              mechanismsOfAction { rows { mechanismOfAction actionType } }
              drugWarnings { warningType toxicityClass }
            }
          }
        }
      }
    }
    """
    for idx in range(0, len(all_ensgs), 8):
        chunk = all_ensgs[idx:idx + 8]
        subprocess.run(
            [
                UV_BIN, "run", OT_CLI, "--limit", "250",
                "--output", os.path.join(HDT_RAW_DIR, f"ot_known_drugs_batch_{idx // 8}.json"),
                "custom-query", q_drugs, "--variables", json.dumps({"ids": chunk}),
            ],
            check=True,
        )

    q_probes = """
    query getProbes($ids: [String!]!) {
      targets(ensemblIds: $ids) {
        id approvedSymbol
        chemicalProbes { id drugId isHighQuality mechanismOfAction origin }
      }
    }
    """
    subprocess.run(
        [
            UV_BIN, "run", OT_CLI, "--limit", "100",
            "--output", os.path.join(HDT_RAW_DIR, "ot_chemical_probes.json"),
            "custom-query", q_probes, "--variables", json.dumps({"ids": all_ensgs}),
        ],
        check=True,
    )

    epmc_queries = [
        ("epmc_ta_q1_clinical.json", 'TITLE_ABS:"melioidosis" AND ("clinical trial" OR "randomized" OR "ceftazidime" OR "meropenem" OR "co-trimoxazole")', "CITED desc"),
        ("epmc_ta_q2_transcriptome.json", 'TITLE_ABS:"Burkholderia pseudomallei" AND ("transcriptome" OR "RNA-seq" OR "gene expression")', "CITED desc"),
        ("epmc_ta_q3_targets.json", 'TITLE_ABS:"Burkholderia pseudomallei" AND ("drug target" OR "inhibitor" OR "beta-lactamase" OR "secretion system")', "CITED desc"),
        ("epmc_ta_q4_host.json", 'TITLE_ABS:"melioidosis" AND ("host response" OR "innate immunity" OR "biomarker" OR "vaccine")', "P_PDATE_D desc"),
    ]
    for fname, q_str, sort_by in epmc_queries:
        subprocess.run(
            [UV_BIN, "run", EPMC_CLI, "search", q_str, "--max_results", "30", "--sort", sort_by, "--output", os.path.join(CACHE_DIR, fname)],
            check=True,
        )
    subprocess.run(
        [
            UV_BIN, "run", EPMC_CLI, "search",
            "(EXT_ID:36856434 OR EXT_ID:34078900 OR EXT_ID:37018040) AND SRC:MED",
            "--max_results", "10", "--output", os.path.join(CACHE_DIR, "epmc_atlas_studies.json"),
        ],
        check=True,
    )


def build_reactome_csv() -> list[dict]:
    proj_path = os.path.join(CACHE_DIR, "reactome_projection.json")
    with open(proj_path, encoding="utf-8") as f:
        data = json.load(f)

    rows = []
    for p in data.get("pathways", []):
        ent = p.get("entities", {})
        rxn = p.get("reactions", {})
        fdr = float(ent.get("fdr", 1.0))
        if fdr > 0.05:
            continue
        st_id = str(p.get("stId", "")).strip()
        rows.append({
            "stId": st_id,
            "pathway_name": str(p.get("name", "")).strip(),
            "entities_found": int(ent.get("found", 0)),
            "entities_total": int(ent.get("total", 0)),
            "entities_ratio": round(float(ent.get("ratio", 0.0)), 6),
            "p_value": float(ent.get("pValue", 1.0)),
            "fdr": fdr,
            "reactions_found": int(rxn.get("found", 0)),
            "reactions_total": int(rxn.get("total", 0)),
            "reactome_url": f"https://reactome.org/PathwayBrowser/#/{st_id}",
        })

    # Sort by FDR asc, p_value asc, entities_found desc so major immune pathways lead tied epsilon tiers
    rows.sort(key=lambda r: (r["fdr"], r["p_value"], -r["entities_found"], r["stId"]))

    os.makedirs(OUT_HOST_DIR, exist_ok=True)
    fieldnames = [
        "stId", "pathway_name", "entities_found", "entities_total",
        "entities_ratio", "p_value", "fdr", "reactions_found",
        "reactions_total", "reactome_url",
    ]
    with open(OUT_REACTOME_CSV, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    return rows


def _title_case_drug(name: str) -> str:
    if re.match(r"^[A-Z0-9]+-\d+", name) or name in {"SCY 635", "VB-201", "BI-505", "KD7040", "MCC950", "NT-0796"}:
        return name.replace("SCY 635", "SCY-635")
    if name == "UPADACITINIB HEMIHYDRATE":
        return "Upadacitinib"
    return name.capitalize() if " " not in name else " ".join(w.capitalize() for w in name.split())


def _summarize_tractability(tract_list: list[dict], modality: str, probes: list[dict] | None = None) -> str:
    hits = [t["label"] for t in tract_list if t.get("modality") == modality and t.get("value") is True]
    if not hits:
        if modality == "SM" and probes:
            hq = [p["id"] for p in probes if p.get("isHighQuality")]
            if hq:
                return f"Yes (Validated Chemical Probes: {', '.join(hq[:2])})"
        return "No"
    priority = [
        "Approved Drug", "Advanced Clinical", "Phase 1 Clinical",
        "High-Quality Ligand", "High-Quality Pocket", "Structure with Ligand",
        "Med-Quality Pocket", "Druggable Family",
        "Human Protein Atlas loc", "UniProt loc high conf", "GO CC high conf",
        "UniProt SigP or TMHMM", "UniProt loc med conf", "GO CC med conf",
    ]
    ordered = [lbl for lbl in priority if lbl in hits] + [lbl for lbl in hits if lbl not in priority]
    return f"Yes ({'; '.join(ordered[:2])})"


def build_hdt_csv(con: sqlite3.Connection) -> list[dict]:
    cur = con.cursor()
    mouse_syms = [m for m, _, _, _ in HDT_PANEL]
    placeholders = ",".join("?" for _ in mouse_syms)
    cur.execute(
        f"""
        SELECT Symbol, Gene_ENS,
               (ERR7428441 + ERR7428442 + ERR7428443 + ERR7428444) / 4.0 AS mean_tpm
        FROM host_mouse_expression
        WHERE Symbol IN ({placeholders})
        """,
        mouse_syms,
    )
    mouse_lookup = {r[0]: (r[1], round(float(r[2]), 2)) for r in cur.fetchall()}

    with open(os.path.join(HDT_RAW_DIR, "resolved_index.json"), encoding="utf-8") as f:
        resolved = json.load(f)

    drugs_by_ensg: dict[str, dict] = {}
    for b in range(4):
        bp = os.path.join(HDT_RAW_DIR, f"ot_known_drugs_batch_{b}.json")
        if os.path.exists(bp):
            with open(bp, encoding="utf-8") as f:
                for t in json.load(f).get("targets") or []:
                    if t and t.get("id"):
                        drugs_by_ensg[t["id"]] = t

    probes_by_ensg: dict[str, list[dict]] = {}
    probes_path = os.path.join(HDT_RAW_DIR, "ot_chemical_probes.json")
    if os.path.exists(probes_path):
        with open(probes_path, encoding="utf-8") as f:
            for t in json.load(f).get("targets") or []:
                if t and t.get("id"):
                    probes_by_ensg[t["id"]] = t.get("chemicalProbes") or []

    rows = []
    for m_sym, h_sym, func_role, hdt_safety in HDT_PANEL:
        m_ens, m_tpm = mouse_lookup[m_sym]
        ensg = resolved[h_sym]["ensembl_id"]

        with open(os.path.join(HDT_RAW_DIR, f"hpa_entry_{ensg}.json"), encoding="utf-8") as f:
            hpa = json.load(f)
        with open(os.path.join(HDT_RAW_DIR, f"hpa_tissue_{ensg}.json"), encoding="utf-8") as f:
            hpa_tissues = json.load(f)
        with open(os.path.join(HDT_RAW_DIR, f"ot_druggability_{ensg}.json"), encoding="utf-8") as f:
            ot_drug = json.load(f).get("target") or {}

        # Subcellular location from HPA (with Protein class localization fallback when IF assay not stained)
        sub_locs = hpa.get("Subcellular location") or []
        p_classes = hpa.get("Protein class") or []
        if sub_locs:
            subcell_str = "; ".join(sub_locs)
            if "Predicted secreted proteins" in p_classes and "Secreted" not in subcell_str:
                subcell_str += "; Secreted (extracellular)"
        else:
            loc_tags = [
                c.replace("Predicted ", "").rstrip("s")
                for c in p_classes
                if c in {"Predicted secreted proteins", "Predicted membrane proteins", "Predicted intracellular proteins"}
            ]
            subcell_str = "; ".join(loc_tags) if loc_tags else "Intracellular / secreted"

        # Tissue & immune expression summary from HPA
        rna_spec = hpa.get("RNA tissue specificity") or "Detected"
        cluster = hpa.get("Tissue expression cluster") or ""
        cluster_short = re.sub(r"^Cluster \d+:\s*", "", cluster).strip()
        ihc_parts = [f"{t['tissue']}={t['level']}" for t in hpa_tissues if t.get("level") and t.get("level") != "not detected"]
        ihc_str = ", ".join(ihc_parts) if ihc_parts else ("secreted cytokine (low steady-state tissue retention)" if "Predicted secreted proteins" in p_classes else "baseline low/inducible")
        key_classes = [c for c in p_classes if c in {"FDA approved drug targets", "Potential drug targets", "Plasma proteins", "CD markers", "Biomarker genes"}]
        summary_bits = [f"RNA: {rna_spec}"]
        if cluster_short:
            summary_bits.append(f"HPA cluster: {cluster_short}")
        summary_bits.append(f"IHC: {ihc_str}")
        if key_classes:
            summary_bits.append(f"Class: {', '.join(key_classes[:2])}")
        hpa_summary = " | ".join(summary_bits)

        probes = probes_by_ensg.get(ensg, [])
        tract = ot_drug.get("tractability") or []
        sm_str = _summarize_tractability(tract, "SM", probes)
        ab_str = _summarize_tractability(tract, "AB")

        # Known clinical drugs & chemical probes from Open Targets
        cand_rows = (drugs_by_ensg.get(ensg, {}).get("drugAndClinicalCandidates") or {}).get("rows") or []
        by_drug: dict[str, tuple[int, str, str]] = {}
        drug_warnings_set: list[str] = []
        for r in cand_rows:
            if not isinstance(r, dict) or "drug" not in r:
                continue
            dr = r["drug"]
            raw_name = (dr.get("name") or "").strip()
            if not raw_name:
                continue
            ind_stage = r.get("maxClinicalStage") or "UNKNOWN"
            glob_stage = dr.get("maximumClinicalStage") or ind_stage
            if glob_stage == "WITHDRAWAL":
                continue
            rank = STAGE_RANK.get(glob_stage, STAGE_RANK.get(ind_stage, -1))
            moas = [
                m.get("actionType")
                for m in (dr.get("mechanismsOfAction") or {}).get("rows", [])
                if isinstance(m, dict) and m.get("actionType")
            ]
            moa_str = moas[0].lower() if moas else "modulator"
            for w in dr.get("drugWarnings") or []:
                if isinstance(w, dict):
                    wt = w.get("toxicityClass") or w.get("warningType")
                    if wt and wt not in drug_warnings_set:
                        drug_warnings_set.append(wt)
            prev = by_drug.get(raw_name)
            if prev is None or rank > prev[0]:
                by_drug[raw_name] = (rank, STAGE_LABEL.get(rank, glob_stage.title()), moa_str)

        max_rank = max((v[0] for v in by_drug.values()), default=-1)
        if by_drug:
            pref = PREFERRED_DRUGS.get(h_sym)
            if pref:
                chosen = [nm for nm in pref if nm in by_drug]
                for nm, _ in sorted(by_drug.items(), key=lambda kv: (-kv[1][0], kv[0])):
                    if nm not in chosen:
                        chosen.append(nm)
            else:
                chosen = [nm for nm, _ in sorted(by_drug.items(), key=lambda kv: (-kv[1][0], kv[0]))]

            # Deduplicate salt variants (e.g. DOXYCYCLINE HYCLATE when DOXYCYCLINE already listed)
            dedup_formatted = []
            seen_roots = set()
            for nm in chosen:
                root = nm.split()[0]
                if root in seen_roots and root not in {"SCY", "BI", "CTS"}:
                    continue
                seen_roots.add(root)
                rk, st_lbl, moa_lbl = by_drug[nm]
                dedup_formatted.append(f"{_title_case_drug(nm)} ({st_lbl}, {moa_lbl})")
                if len(dedup_formatted) >= 5:
                    break
            known_drugs_str = "; ".join(dedup_formatted)
            if h_sym == "IL1B":
                known_drugs_str += "; [IL1R1 pathway: Anakinra]"
            elif h_sym == "IL6":
                known_drugs_str += "; [IL6R pathway: Tocilizumab]"
            max_phase_str = STAGE_LABEL.get(max_rank, "Clinical")
        else:
            hq_probes = [p["id"] for p in probes if p.get("isHighQuality")]
            if hq_probes:
                known_drugs_str = "; ".join(f"{p} (High-quality chemical probe)" for p in hq_probes[:3])
                if h_sym == "NLRP3":
                    known_drugs_str += "; [Pathway sulfonylurea: Glyburide]"
                max_phase_str = "Preclinical (Chemical Probe)"
            elif h_sym == "S100A9":
                known_drugs_str = "None in Open Targets [Literature Quinoline-3-carboxamides: Paquinimod, Tasquinimod]"
                max_phase_str = "Preclinical / Biomarker"
            elif h_sym == "CD24":
                known_drugs_str = "None in Open Targets [Clinical fusion biologic: CD24Fc / Efprezimod]"
                max_phase_str = "Preclinical / Investigational"
            else:
                known_drugs_str = "None (host defense / biomarker)"
                max_phase_str = "Preclinical / Undrugged"

        # Combine Open Targets safetyLiabilities + drugWarnings + melioidosis clinical context
        noisy_saf = (
            "regulation of", "Decrease, Population", "N/A,", "Reduced,",
            "anti-inflammatory", "antiinflammatory", "anti-mitogenic",
            "decreased inflammation", "decreased mitosis", "decreased pain",
            "inhibits some mitogenic", "heroin dependence", "drug toxicit",
            "adverse drug events", "chance of severe hypersensitivity to carbamazepine",
            "insufficient data",
        )
        ot_saf_events = []
        for s in ot_drug.get("safetyLiabilities") or []:
            ev = (s.get("event") or "").strip()
            if ev and not ev.startswith(noisy_saf) and ev not in ot_saf_events:
                ot_saf_events.append(ev)
        ot_flags = []
        if ot_saf_events:
            ot_flags.append(f"OT safety: {', '.join(ot_saf_events[:3])}")
        if drug_warnings_set:
            ot_flags.append(f"OT drug warnings: {', '.join(drug_warnings_set[:3])}")
        safety_str = ("; ".join(ot_flags) + ". " if ot_flags else "") + hdt_safety

        rows.append({
            "mouse_symbol": m_sym,
            "mouse_gene_ens": m_ens,
            "mouse_mean_tpm": m_tpm,
            "human_symbol": h_sym,
            "human_ensembl_id": ensg,
            "functional_role": func_role,
            "hpa_subcellular_location": subcell_str,
            "hpa_tissue_immune_summary": hpa_summary,
            "sm_tractable": sm_str,
            "ab_tractable": ab_str,
            "known_hdt_drugs": known_drugs_str,
            "max_clinical_phase": max_phase_str,
            "safety_notes": safety_str,
            "opentargets_url": f"https://platform.opentargets.org/target/{ensg}",
            "hpa_url": f"https://www.proteinatlas.org/{ensg}-{h_sym}",
        })

    # Order by infected-spleen expression (mouse_mean_tpm descending)
    rows.sort(key=lambda r: (-r["mouse_mean_tpm"], r["mouse_symbol"]))

    os.makedirs(OUT_HOST_DIR, exist_ok=True)
    fieldnames = [
        "mouse_symbol", "mouse_gene_ens", "mouse_mean_tpm",
        "human_symbol", "human_ensembl_id", "functional_role",
        "hpa_subcellular_location", "hpa_tissue_immune_summary",
        "sm_tractable", "ab_tractable", "known_hdt_drugs",
        "max_clinical_phase", "safety_notes", "opentargets_url", "hpa_url",
    ]
    with open(OUT_HDT_CSV, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    return rows


def _clean_text(s: str) -> str:
    if not s:
        return ""
    s = html.unescape(s)
    s = re.sub(r"<[^>]+>", "", s)
    return re.sub(r"\s+", " ", s).strip()


def _classify_topic(title: str, abstract: str, source_cat: str) -> str:
    txt = (title + " " + abstract).lower()
    t_low = title.lower()
    if any(k in t_low for k in [
        "transcriptom", "rna-seq", "dual rna", "gene expression", "saturation mutagenesis",
        "genomic survey", "within-host evolution", "core and accessory genome", "genomic island",
        "genome-reductive", "genomic clades", "sequencing identifies", "pathogenex",
    ]):
        return "Transcriptomics & Systems Biology"
    if any(k in t_low for k in [
        "resistance", "pena", "beta-lactamase", "β-lactam", "folate pathway", "inhibitor",
        "repurposed drug", "hicA", "persister", "nonribosomal", "efflux", "secretion system",
        "type iii secretion", "type vi secretion", "hcp1 is critical", "iron acquisition",
    ]):
        return "Drug Discovery & Resistance"
    if any(k in t_low for k in [
        "vaccine", "vaccination", "immunogenic", "immunogenicity", "biomarker", "diagnostic",
        "diagnosis", "lateral flow", "seroreactivity", "procalcitonin", "t-cell", "mait",
        "toll-like", "inflammasome", "neutrophil elastase", "glyburide", "host response",
        "interferon", "cell fusion", "cgas-sting", "outer membrane engineering",
    ]):
        return "Host Immunity & Diagnostics"
    if any(k in t_low for k in [
        "treatment", "prophylaxis", "trimethoprim-sulfamethoxazole", "intravenous therapy",
        "guideline", "darwin", "clinical spectrum", "outcomes", "epidemiology", "incidence",
        "case series",
    ]):
        return "Clinical Trials & Regimens"
    if "transcriptom" in txt or "rna-seq" in txt:
        return "Transcriptomics & Systems Biology"
    return source_cat


def _build_entity_patterns() -> list[tuple[str, re.Pattern]]:
    entities = [
        ("Ceftazidime", r"\bceftazidime\b"),
        ("Meropenem", r"\bmeropenem\b"),
        ("Co-trimoxazole (TMP-SMX)", r"\b(?:co-trimoxazole|cotrimoxazole|trimethoprim-sulfamethoxazole|tmp-smx)\b"),
        ("Trimethoprim", r"\btrimethoprim\b"),
        ("Sulfamethoxazole", r"\bsulfamethoxazole\b"),
        ("Amoxicillin-clavulanate", r"\b(?:amoxicillin-clavulanate|co-amoxiclav|augmentin)\b"),
        ("Doxycycline", r"\bdoxycycline\b"),
        ("Imipenem", r"\bimipenem\b"),
        ("Chloramphenicol", r"\bchloramphenicol\b"),
        ("Ciprofloxacin", r"\bciprofloxacin\b"),
        ("Gentamicin", r"\bgentamicin\b"),
        ("Glyburide", r"\b(?:glyburide|glibenclamide)\b"),
        ("penA", r"\bpenA\b"),
        ("ftsI (PBP3)", r"\b(?:ftsI|PBP3|penicillin-binding protein 3)\b"),
        ("BpeEF-OprC", r"\bbpeEF-oprC\b"),
        ("bpeT", r"\bbpeT\b"),
        ("bpeS", r"\bbpeS\b"),
        ("AmrAB-OprA", r"\bamrAB-oprA\b"),
        ("BpeAB-OprB", r"\bbpeAB-oprB\b"),
        ("folA (DHFR)", r"\b(?:folA|dihydrofolate reductase)\b"),
        ("folP (DHPS)", r"\b(?:folP|dihydropteroate synthase)\b"),
        ("ptr1", r"\bptr1\b"),
        ("T3SS-3 (bsa/bopA)", r"\b(?:type III secretion|T3SS|bopA|bsa[A-Z]?|bipD)\b"),
        ("T6SS-5 (hcp1/vgrG)", r"\b(?:type VI secretion|T6SS|hcp1|vgrG)\b"),
        ("bimA", r"\bbimA\b"),
        ("hicA", r"\bhicA\b"),
        ("Capsular polysaccharide (CPS/wcb)", r"\b(?:capsular polysaccharide|wcb[A-Z]?|CPS)\b"),
        ("LPS / Lipid A", r"\b(?:lipopolysaccharide|lipid A)\b"),
        ("TLR2", r"\b(?:TLR2|Toll-like receptor 2)\b"),
        ("TLR4", r"\b(?:TLR4|Toll-like receptor 4)\b"),
        ("NLRP3", r"\bNLRP3\b"),
        ("IL1B (IL-1beta)", r"\b(?:IL-1β|IL-1beta|IL1B|interleukin-1β|interleukin-1 beta)\b"),
        ("CASP1 (Caspase-1)", r"\b(?:caspase-1|CASP1)\b"),
        ("IFNG (IFN-gamma)", r"\b(?:IFN-γ|IFN-gamma|interferon-γ|interferon-gamma)\b"),
        ("TNF (TNF-alpha)", r"\b(?:TNF-α|TNF-alpha|tumor necrosis factor)\b"),
        ("IL6", r"\b(?:IL-6|interleukin-6)\b"),
        ("ELANE (Neutrophil elastase)", r"\b(?:neutrophil elastase|ELANE)\b"),
        ("S100A8/S100A9 (Calprotectin)", r"\b(?:S100A8|S100A9|calprotectin)\b"),
        ("STAT1", r"\bSTAT1\b"),
        ("cGAS-STING", r"\b(?:cGAS|STING)\b"),
    ]
    return [(label, re.compile(pat, re.IGNORECASE)) for label, pat in entities]


def build_literature_csv() -> list[dict]:
    sources = [
        ("Transcriptomics & Systems Biology", os.path.join(CACHE_DIR, "epmc_atlas_studies.json")),
        ("Clinical Trials & Regimens", os.path.join(CACHE_DIR, "epmc_ta_q1_clinical.json")),
        ("Transcriptomics & Systems Biology", os.path.join(CACHE_DIR, "epmc_ta_q2_transcriptome.json")),
        ("Drug Discovery & Resistance", os.path.join(CACHE_DIR, "epmc_ta_q3_targets.json")),
        ("Host Immunity & Diagnostics", os.path.join(CACHE_DIR, "epmc_ta_q4_host.json")),
    ]

    patterns = _build_entity_patterns()
    locus_re = re.compile(r"\bBPS[LS]\d{4}[a-z]?\b")

    seen_ids: set[str] = set()
    rows: list[dict] = []

    for default_cat, path in sources:
        if not os.path.exists(path):
            continue
        with open(path, encoding="utf-8") as f:
            results = json.load(f).get("results") or []

        for r in results:
            pmid = str(r.get("pmid") or "").strip()
            pmcid = str(r.get("pmcid") or "").strip()
            if not pmid or not pmcid:
                continue
            dedup_key = pmid
            if dedup_key in seen_ids:
                continue

            title = _clean_text(r.get("title") or "")
            abstract = _clean_text(r.get("abstractText") or "")
            combined = f"{title} {abstract}"
            comb_low = combined.lower()

            # Keep strictly melioidosis / B. pseudomallei papers (plus flagship PATHOgenex atlas PMID:34078900)
            if pmid != "34078900":
                if not any(k in comb_low for k in ["melioidosis", "burkholderia pseudomallei", "b. pseudomallei"]):
                    continue
                off_titles = [
                    "pseudomonas aeruginosa",
                    "burkholderia cepacia",
                    "community-acquired bacterial pneumonia in adults",
                    "pneumonic plague",
                    "extracorporeal membrane oxygenation",
                    "zoonotic neglected tropical diseases",
                    "class 2 old family nucleases",
                    "next generation antimicrobial glycoconjugate vaccines",
                    "refined humane endpoints",
                ]
                if any(off in title.lower() for off in off_titles):
                    continue

            seen_ids.add(dedup_key)

            authors = (r.get("authorList") or {}).get("author") or []
            if authors and isinstance(authors[0], dict) and authors[0].get("fullName"):
                first_author = authors[0]["fullName"]
            else:
                first_author = (r.get("authorString") or "").split(",")[0].strip()

            journal = (
                ((r.get("journalInfo") or {}).get("journal") or {}).get("title")
                or r.get("journalTitle")
                or ""
            ).strip()
            pub_year = int(r.get("pubYear") or 0)
            cited = int(r.get("citedByCount") or 0)
            doi = str(r.get("doi") or "").strip()

            matched = [lbl for lbl, rx in patterns if rx.search(combined)]
            for loc in locus_re.findall(combined):
                if loc not in matched:
                    matched.append(loc)
            # Redundant component cleanup if Co-trimoxazole matched
            if "Co-trimoxazole (TMP-SMX)" in matched:
                matched = [m for m in matched if m not in {"Trimethoprim", "Sulfamethoxazole"}]

            topic = _classify_topic(title, abstract, default_cat)
            epmc_url = (
                f"https://europepmc.org/article/MED/{pmid}"
                if pmid
                else f"https://europepmc.org/article/PMC/{pmcid}"
            )

            rows.append({
                "pmid": pmid,
                "pmcid": pmcid,
                "doi": doi,
                "title": title,
                "first_author": first_author,
                "journal": journal,
                "pub_year": pub_year,
                "cited_by_count": cited,
                "topic_category": topic,
                "matched_entities": "; ".join(matched) if matched else "Burkholderia pseudomallei",
                "europepmc_url": epmc_url,
            })

    rows.sort(key=lambda r: (-r["cited_by_count"], -r["pub_year"], r["pmid"]))

    os.makedirs(OUT_LIT_DIR, exist_ok=True)
    fieldnames = [
        "pmid", "pmcid", "doi", "title", "first_author", "journal",
        "pub_year", "cited_by_count", "topic_category", "matched_entities",
        "europepmc_url",
    ]
    with open(OUT_LIT_CSV, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description="Build HDT, Reactome host pathway, and Europe PMC literature CSVs.")
    parser.add_argument("--refresh", action="store_true", help="Re-query Reactome, Open Targets, HPA, and Europe PMC via official skill CLIs.")
    args = parser.parse_args()

    con = get_readonly_db()
    try:
        if args.refresh:
            refresh_caches(con)
        reactome_rows = build_reactome_csv()
        hdt_rows = build_hdt_csv(con)
        lit_rows = build_literature_csv()
    finally:
        con.close()

    print(f"Built {OUT_REACTOME_CSV}: {len(reactome_rows)} enriched pathways (FDR <= 0.05)")
    print(f"Built {OUT_HDT_CSV}: {len(hdt_rows)} host-directed therapy targets")
    print(f"Built {OUT_LIT_CSV}: {len(lit_rows)} curated open-access translational papers")


if __name__ == "__main__":
    main()
