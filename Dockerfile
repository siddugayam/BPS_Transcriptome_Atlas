# BPS Transcriptome Atlas — web app container
FROM python:3.12-slim
WORKDIR /app

RUN pip install --no-cache-dir "streamlit>=1.30" "pandas>=2.0" "numpy>=1.24" \
    "plotly>=5.18" "pyarrow>=12" "requests>=2.28" "pyvis>=0.3" "networkx>=3.0" \
    "fastapi>=0.110" "uvicorn[standard]>=0.27"

COPY database/ database/
COPY webapp/ webapp/
COPY .streamlit/ .streamlit/

EXPOSE 8501
HEALTHCHECK --interval=30s --timeout=5s CMD python -c "import urllib.request;urllib.request.urlopen('http://localhost:8501/_stcore/health')" || exit 1
ENTRYPOINT ["streamlit", "run", "webapp/app.py", \
            "--server.port=8501", "--server.address=0.0.0.0", "--server.headless=true"]
