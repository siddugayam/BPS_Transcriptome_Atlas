# Deployment — launching the public web resource

The atlas is self-contained (one SQLite file + a Streamlit app), so it deploys almost anywhere.

## Option 1 — Streamlit Community Cloud (easiest, free)
1. Push `BPS_Transcriptome_Atlas/` to a public GitHub repo.
2. On https://share.streamlit.io point at `webapp/app.py`.
3. The ~185 MB DB is under Streamlit Cloud's 1 GB app limit, **but exceeds GitHub's standard 100 MB single-file push limit** — track `database/bps_transcriptome.db` with **Git LFS** (`git lfs track "database/*.db"`), or host the `.db` on a GitHub Release / Zenodo / object store and download it on first run (see snippet below).

```python
# add near the top of webapp/app.py to fetch the DB if missing
import urllib.request, os
if not os.path.exists("database/bps_transcriptome.db"):
    os.makedirs("database", exist_ok=True)
    urllib.request.urlretrieve(os.environ["BPS_DB_URL"], "database/bps_transcriptome.db")
```

## Option 2 — Docker (any VM / cloud)
```dockerfile
# Dockerfile (place in BPS_Transcriptome_Atlas/)
FROM python:3.12-slim
WORKDIR /app
COPY webapp/requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt
COPY database/ database/
COPY webapp/ webapp/
EXPOSE 8501
HEALTHCHECK CMD curl -f http://localhost:8501/_stcore/health || exit 1
ENTRYPOINT ["streamlit","run","webapp/app.py","--server.port=8501","--server.address=0.0.0.0"]
```
```bash
docker build -t bps-atlas .
docker run -p 8501:8501 bps-atlas
```

## Option 3 — bare VM
```bash
pip install -r webapp/requirements.txt
streamlit run webapp/app.py --server.port 80 --server.address 0.0.0.0 --server.headless true
```
Put nginx/Caddy in front for TLS and a domain. Streamlit needs WebSocket pass-through:
```nginx
location / {
    proxy_pass http://127.0.0.1:8501;
    proxy_http_version 1.1;
    proxy_set_header Upgrade $http_upgrade;
    proxy_set_header Connection "upgrade";
    proxy_set_header Host $host;
}
```

## Scaling notes
- The app is **read-only**; the SQLite DB handles many concurrent readers fine. For heavy traffic,
  run several app replicas behind a load balancer (each mounts the same `.db`).
- For a programmatic API, wrap the same DB in FastAPI (a thin `SELECT` layer); the schema in
  `docs/DATABASE_SCHEMA.md` is the contract.
- GPU is **not** needed to serve the app — it was only used at build time for the atlas.

## Data hosting / FAIR
- Deposit the package (DB + `data/` + docs) on **Zenodo** for a citable DOI.
- Keep `data/MANIFEST.json` and the `studies` table with the deposit so users can trace every
  sample back to its original BioProject.
