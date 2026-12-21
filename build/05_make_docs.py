#!/usr/bin/env python3
"""05_make_docs.py — auto-generate docs/DATABASE_SCHEMA.md and
docs/DATA_DICTIONARY.md directly from the built SQLite database, so the docs
can never drift from the actual tables/columns."""
import os, sqlite3, json
import pandas as pd

PKG = os.getcwd() if os.path.exists("database/bps_transcriptome.db") else os.path.join(os.getcwd(), "BPS_Transcriptome_Atlas")
DB = os.path.join(PKG, "database", "bps_transcriptome.db")
DOCS = os.path.join(PKG, "docs")
con = sqlite3.connect(DB)

reg = pd.read_sql("SELECT * FROM _tables", con).set_index("table_name")
tables = pd.read_sql("SELECT name,type FROM sqlite_master WHERE type IN ('table','view') ORDER BY type,name", con)

lines = ["# Database Schema — `bps_transcriptome.db`", "",
         "Auto-generated from the live SQLite database. "
         f"{(tables.type=='table').sum()} tables + {(tables.type=='view').sum()} views.", ""]
for _, row in tables.iterrows():
    name, typ = row["name"], row["type"]
    if name.startswith("sqlite_"):
        continue
    desc = reg.loc[name, "description"] if name in reg.index else ("convenience view" if typ == "view" else "")
    nrows = reg.loc[name, "n_rows"] if name in reg.index else pd.read_sql(f'SELECT COUNT(*) n FROM "{name}"', con).n[0]
    lines.append(f"### `{name}` {'(view)' if typ=='view' else ''}")
    if desc:
        lines.append(f"_{desc}_  ")
    lines.append(f"Rows: **{int(nrows):,}**")
    cols = pd.read_sql(f'PRAGMA table_info("{name}")', con)
    idx = pd.read_sql(f'PRAGMA index_list("{name}")', con)
    lines.append("")
    lines.append("| column | type |")
    lines.append("|--------|------|")
    for _, c in cols.iterrows():
        lines.append(f"| `{c['name']}` | {c['type'] or 'NUM'} |")
    if len(idx):
        lines.append("")
        lines.append(f"Indexed: {len(idx)} index(es).")
    lines.append("")
with open(os.path.join(DOCS, "DATABASE_SCHEMA.md"), "w") as f:
    f.write("\n".join(lines))
print("Wrote DATABASE_SCHEMA.md")

# data dictionary from manifest
man = json.load(open(os.path.join(PKG, "data", "MANIFEST.json")))
dd = ["# Data Dictionary — `data/` flat files", "",
      "Every analysis table is shipped as CSV (large matrices also as Parquet). "
      "Grouped by theme; the same content is queryable in the SQLite DB.", ""]
TITLES = {"expression": "Expression matrices (genes × samples)",
          "samples": "Sample metadata & QC", "genes": "Gene catalogue",
          "differential_expression": "Differential expression (DESeq2)",
          "networks": "Co-expression & regulatory networks", "modules": "Functional modules",
          "adaptive_states": "Adaptive-state scores", "drug_targets": "Drug-target prioritisation, ChEMBL & RDKit medchem",
          "structures": "Experimental PDB, AlphaFold PAE, InterPro, Foldseek & Schrödinger",
          "annotation": "AMR, virulence & ortholog annotation", "atlas": "UMAP sample & gene atlases",
          "clinical": "ClinicalTrials.gov & FDA/PubChem pharmacology",
          "host_response": "Host dual-RNA-seq Reactome & OpenTargets/HPA host-directed therapy",
          "literature": "Europe PMC open-access translational literature",
          "figures": "Figures (PNG)"}
for cat, items in man.items():
    if not isinstance(items, list):
        continue
    dd.append(f"## {TITLES.get(cat, cat)}  — `data/{cat}/`")
    if cat == "figures":
        dd.append(", ".join(f"`{x}`" for x in items)); dd.append(""); continue
    dd.append("| file | rows | cols |")
    dd.append("|------|------|------|")
    for it in items:
        rows = it.get("rows", "—"); cols = it.get("cols", it.get("note", "—"))
        dd.append(f"| `{it['file']}` | {rows} | {cols} |")
    dd.append("")
with open(os.path.join(DOCS, "DATA_DICTIONARY.md"), "w") as f:
    f.write("\n".join(dd))
print("Wrote DATA_DICTIONARY.md")
con.close()
