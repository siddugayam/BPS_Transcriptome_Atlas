# Standalone copy — BPS Transcriptome Atlas (v1.2.0)

This is a self-contained **copy** of the BPS Transcriptome Atlas, made on 2026-07-13, extracted from the
project's working tree at `/media/beerus/DATA Dump/BPS_Dynamics/BPS_Transcriptome_Atlas/`.

## Fully self-contained for serving / querying / sharing
Everything needed to run and explore the atlas is in this folder — the SQLite database
(`database/bps_transcriptome.db`, 70 tables, 212 samples), all flat data files, the web app, docs,
figures, notebooks, Docker files and release metadata. **No rebuild is required to use it.** Run it from
*this* folder:

```bash
streamlit run webapp/app.py          # web app (port 8501)
# or
docker compose up                    # app + REST API in a container
```

## Rebuilding from raw data still needs the original working tree
`build/run_rebuild.sh` performs a full re-quantification → DESeq2 → analysis → repackage, and it reads the
raw sequencing data, aligned BAMs, and upstream pipeline scripts that live in the original
`/media/beerus/DATA Dump/BPS_Dynamics/` directory (hundreds of GB — deliberately **not** copied here).
Run any from-scratch rebuild from that original location; **this copy is for serving, sharing and
distribution.**
