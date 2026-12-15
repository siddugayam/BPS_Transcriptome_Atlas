#!/usr/bin/env python3
"""Zero-dependency Python REST client for BPS Transcriptome Atlas (v1.4.0) static JSON API."""
import json
import sys
import urllib.request

DEFAULT_BASE = "https://siddugayam.github.io/BPS_Transcriptome_Atlas/api/v1"


def fetch(endpoint: str, base: str = DEFAULT_BASE):
    url = f"{base.rstrip('/')}/{endpoint.lstrip('/')}"
    with urllib.request.urlopen(url, timeout=25) as resp:
        return json.loads(resp.read().decode("utf-8"))


if __name__ == "__main__":
    base_url = sys.argv[1] if len(sys.argv) > 1 and sys.argv[1].startswith("http") else DEFAULT_BASE
    gene_arg = sys.argv[2] if len(sys.argv) > 2 else (sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith("http") else "BPS_RS26365")

    idx = fetch("index.json", base_url)
    m = idx["meta"]
    print(f"BPS Transcriptome Atlas v{m['version']} | {m['samples']} samples | {m['genes']} genes | {m['tables']} tables")

    g = fetch(f"genes/{gene_arg}.json", base_url)
    print(f"Locus {g['Gene']} ({g.get('Symbol') or 'unnamed'}): Priority={g.get('Target_Priority')} ({g.get('Target_Tier')}) | Essential={g.get('essential')} | Host log2FC={g.get('host_log2FC')}")
    print("  Mean TPM by condition:", g.get("tpm_by_condition"))
