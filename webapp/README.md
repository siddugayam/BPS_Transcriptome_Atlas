# BPS Transcriptome Atlas — Web Explorer

Interactive [Streamlit](https://streamlit.io) app over the bundled SQLite database.
No external data needed: it reads `../database/bps_transcriptome.db`.

## Run locally

```bash
cd BPS_Transcriptome_Atlas
pip install -r webapp/requirements.txt
streamlit run webapp/app.py
```

Then open http://localhost:8501

## Pages (18 interactive views)

Includes **Home**, **Gene Explorer** (tabbed target report with 3D AlphaFold structures, binding sites, operons, drugs, AMR & live PubMed), **Bulk Lookup**, **Compare Genes**, **Sample Atlas**, **Gene Atlas**, **Differential Expression**, **Host & Infection**, **Host Response** (dual RNA-seq), **Target Scorecard**, **Drug Targets**, **Drugs**, **Resistance (AMR)**, **Network Explorer**, **Pathway Enrichment** (GSEA / ssGSEA / ORA), **Downloads**, **About**, and **SQL Console**.

## Deploy

- **Streamlit Community Cloud** — push `BPS_Transcriptome_Atlas/` to a public GitHub repo (using **Git LFS** for the ~185 MB SQLite DB, or download on startup via `BPS_DB_URL`) and point Streamlit Cloud at `webapp/app.py`.
- **Any VM / container** — `pip install -r webapp/requirements.txt && streamlit run webapp/app.py --server.port 80`.
- See `../docs/DEPLOYMENT.md` for a Dockerfile and reverse-proxy notes.
