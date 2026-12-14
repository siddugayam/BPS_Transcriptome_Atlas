#!/usr/bin/env python3
"""Minimal zero-dependency Python client for BPS Transcriptome Atlas static JSON endpoints."""
import json
import sys
import urllib.request

BASE = sys.argv[1] if len(sys.argv) > 1 else "https://siddugayam.github.io/BPS_Transcriptome_Atlas/api/v1"

def fetch(endpoint: str):
    url = f"{BASE.rstrip('/')}/{endpoint.lstrip('/')}"
    with urllib.request.urlopen(url, timeout=20) as resp:
        return json.loads(resp.read().decode("utf-8"))

if __name__ == "__main__":
    idx = fetch("index.json")
    print("Atlas version:", idx["meta"]["version"], "| Genes:", idx["meta"]["genes"])
    g = fetch("genes_compact.json")
    cols = g["cols"]
    top = [dict(zip(cols, r)) for r in g["rows"][:5]]
    for row in top:
        print(f"  {row['Gene']} ({row['Symbol']}): Priority={row['Target_Priority']} | Tier={row['Target_Tier']}")
