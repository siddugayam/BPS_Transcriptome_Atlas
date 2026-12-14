#!/usr/bin/env python3
"""42_pdb_interpro_string.py — Harvest & build RCSB PDB structures, InterPro domain
architectures (with InterPro-N deep-learning fallback), and STRING v12 PPI networks
for Burkholderia pseudomallei K96243 (NCBI Taxon ID 272560).

Reproduces from cached official skill wrapper outputs in `data/cache/pdb_interpro_string/`
(or fetches fresh via `uv run` against the official `pdb-database`, `interpro-database`,
and `string-database` wrapper scripts when `--refresh` is passed):
  1. `data/structures/experimental_pdb_structures.csv`
  2. `data/structures/interpro_target_domains.csv`
  3. `data/networks/string_ppi_edges.csv`

Does NOT modify `database/bps_transcriptome.db`, `webapp/`, or `SHA256SUMS.txt`.

Exact API queries executed via official skill wrappers:
  - RCSB Search API v2 (`search_pdb.py`):
      query = {
        "type": "group", "logical_operator": "and",
        "nodes": [
          {"type": "terminal", "service": "text",
           "parameters": {"attribute": "rcsb_entry_info.structure_determination_methodology",
                          "operator": "exact_match", "value": "experimental"}},
          {"type": "group", "logical_operator": "or",
           "nodes": [
             {"type": "terminal", "service": "text",
              "parameters": {"attribute": "rcsb_entity_source_organism.taxonomy_lineage.name",
                             "operator": "exact_match", "value": "Burkholderia pseudomallei"}},
             {"type": "terminal", "service": "text",
              "parameters": {"attribute": "rcsb_entity_source_organism.ncbi_scientific_name",
                             "operator": "contains_phrase", "value": "Burkholderia pseudomallei"}}
           ]}
        ]
      }
      return_type = "entry", sort_by = "rcsb_accession_info.initial_release_date" (desc)
  - RCSB Data GraphQL API (`fetch_pdb_metadata.py`):
      entries(entry_ids: [...]) {
        rcsb_id struct { title } exptl { method }
        rcsb_entry_info { resolution_combined nonpolymer_bound_components }
        rcsb_accession_info { initial_release_date }
        rcsb_primary_citation { pdbx_database_id_PubMed title year }
        polymer_entities {
          rcsb_id rcsb_polymer_entity { pdbx_description }
          rcsb_entity_source_organism {
            ncbi_taxonomy_id ncbi_scientific_name scientific_name rcsb_gene_name { value }
          }
          rcsb_polymer_entity_container_identifiers {
            reference_sequence_identifiers { database_accession database_name }
          }
          entity_poly { pdbx_seq_one_letter_code_can }
        }
        nonpolymer_entities {
          pdbx_entity_nonpoly { comp_id name }
          rcsb_nonpolymer_entity_annotation { comp_id type }
        }
      }
  - InterPro REST API (`interpro_client.py` / `fetch_interpro_data`):
      Standard: `/entry/interpro/protein/uniprot/{uniprot_acc}`
      Fallback (when 0 standard InterPro entries): `/protein/uniprot/{uniprot_acc}?interpro_n`
  - STRING v12.0 REST API (`string_cli.py network`):
      `--species 272560 --add_nodes 50 --required_score 400` on top 200 prioritized targets.
"""
from __future__ import annotations

import argparse
from difflib import SequenceMatcher
import json
import os
import re
import sqlite3
import subprocess
import sys

import pandas as pd

BASE = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DB_PATH = os.path.join(BASE, "database", "bps_transcriptome.db")
UNIPROT_RAW = os.path.join(BASE, "data", "genes", "uniprot_raw.tsv")
FAA_PATH = os.path.join(BASE, "data", "genes", "proteins.faa")
CACHE_DIR = os.path.join(BASE, "data", "cache", "pdb_interpro_string")

OUT_PDB = os.path.join(BASE, "data", "structures", "experimental_pdb_structures.csv")
OUT_INTERPRO = os.path.join(BASE, "data", "structures", "interpro_target_domains.csv")
OUT_STRING = os.path.join(BASE, "data", "networks", "string_ppi_edges.csv")

UV_BIN = "/home/beerus/.local/bin/uv"
PDB_SCRIPTS = "/home/beerus/.gemini/config/plugins/structural-biology/skills/pdb_database/scripts"
INTERPRO_SCRIPTS = "/home/beerus/.gemini/config/plugins/structural-biology/skills/interpro_database/scripts"
STRING_CLI = "/home/beerus/.gemini/config/plugins/structural-biology/skills/string_database/scripts/string_cli.py"

# Common crystallographic cryoprotectants, buffer molecules, detergents, and monovalent counter-ions
# excluded from bound_ligands so biologically relevant drugs, inhibitors, substrates, cofactors,
# and catalytic/structural divalent metals remain clear.
CRYSTAL_ADDITIVES = {
    "GOL", "EDO", "PEG", "PGE", "PG4", "P6G", "1PE", "PE4", "C8E", "DMS",
    "MPD", "TRS", "EPE", "MES", "NHE", "ACT", "FMT", "SO4", "NO3", "CL",
    "NA", "K", "BR", "IOD", "UNX", "UNL", "HOH", "DOD", "MLI", "CAC",
    "CIT", "TAR", "BCT", "SCN", "AZI",
}

PDB_SEARCH_QUERY = {
    "type": "group",
    "logical_operator": "and",
    "nodes": [
        {
            "type": "terminal",
            "service": "text",
            "parameters": {
                "attribute": "rcsb_entry_info.structure_determination_methodology",
                "operator": "exact_match",
                "value": "experimental",
            },
        },
        {
            "type": "group",
            "logical_operator": "or",
            "nodes": [
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_entity_source_organism.taxonomy_lineage.name",
                        "operator": "exact_match",
                        "value": "Burkholderia pseudomallei",
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_entity_source_organism.ncbi_scientific_name",
                        "operator": "contains_phrase",
                        "value": "Burkholderia pseudomallei",
                    },
                },
            ],
        },
    ],
}


def load_readonly_db():
    con = sqlite3.connect(f"file:{DB_PATH}?mode=ro", uri=True)
    genes_df = pd.read_sql(
        "SELECT Gene, Gene_Name, Gene_Name_Final, Product_Final, Protein_ID, "
        "UniProt, KEGG, STRING, PDB, Chr, Gene_order, Operon_ID FROM genes",
        con,
    )
    sc_df = pd.read_sql(
        "SELECT Gene, Symbol, Target_Priority, Tier, UniProt, PDB FROM target_scorecard",
        con,
    )
    coex_df = pd.read_sql("SELECT source, target, weight FROM coexpression_edges", con)
    operons_df = pd.read_sql("SELECT Operon_ID, n_genes, gene_ids FROM operons", con)
    con.close()
    return genes_df, sc_df, coex_df, operons_df


def build_identifier_maps(genes_df: pd.DataFrame):
    uniprot_to_gene: dict[str, list[str]] = {}
    wp_to_genes: dict[str, list[str]] = {}
    old_locus_to_gene: dict[str, str] = {}
    pdb_db_to_genes: dict[str, list[str]] = {}

    for _, r in genes_df.iterrows():
        g = r["Gene"]
        u = str(r["UniProt"] or "").strip()
        if u and u != "nan":
            for tok in u.replace(",", ";").split(";"):
                tok = tok.strip()
                if tok:
                    uniprot_to_gene.setdefault(tok, []).append(g)

        wp = str(r["Protein_ID"] or "").strip()
        if wp and wp != "nan":
            wp_to_genes.setdefault(wp, []).append(g)
            wp_to_genes.setdefault(wp.split(".")[0], []).append(g)

        for col in ["KEGG", "STRING"]:
            val = str(r[col] or "")
            for m in re.findall(r"(BPS[LS]\d{4}[a-zA-Z]?)", val, flags=re.I):
                old_locus_to_gene[m.upper()] = g

        pdb_val = str(r["PDB"] or "")
        for tok in pdb_val.replace(",", ";").split(";"):
            tok = tok.strip().upper()
            if tok:
                pdb_db_to_genes.setdefault(tok, []).append(g)

    if os.path.exists(UNIPROT_RAW):
        ur = pd.read_csv(UNIPROT_RAW, sep="\t", usecols=["From", "Entry", "Gene Names"])
        for _, r in ur.iterrows():
            wp = str(r["From"] or "").strip()
            entry = str(r["Entry"] or "").strip()
            if wp in wp_to_genes:
                for g in wp_to_genes[wp]:
                    if entry and g not in uniprot_to_gene.get(entry, []):
                        uniprot_to_gene.setdefault(entry, []).append(g)
                    for m in re.findall(
                        r"\b(BPS[LS]\d{4}[a-zA-Z]?)\b", str(r["Gene Names"] or ""), flags=re.I
                    ):
                        old_locus_to_gene.setdefault(m.upper(), g)

    # Exact syntenic sandwich resolution on the same chromosome for old K96243 locus tags
    chr_order_to_gene = {
        (str(r["Chr"]), int(r["Gene_order"])): r["Gene"]
        for _, r in genes_df.dropna(subset=["Chr", "Gene_order"]).iterrows()
    }
    gene_to_chr_order = {
        r["Gene"]: (str(r["Chr"]), int(r["Gene_order"]))
        for _, r in genes_df.dropna(subset=["Chr", "Gene_order"]).iterrows()
    }

    def resolve_old_locus(loc_upper: str) -> str | None:
        if loc_upper in old_locus_to_gene:
            return old_locus_to_gene[loc_upper]
        m = re.match(r"^(BPS[LS])(\d{4})$", loc_upper)
        if not m:
            return None
        pref, num = m.group(1), int(m.group(2))
        g_prev = old_locus_to_gene.get(f"{pref}{num-1:04d}")
        g_next = old_locus_to_gene.get(f"{pref}{num+1:04d}")
        if g_prev in gene_to_chr_order and g_next in gene_to_chr_order:
            c1, o1 = gene_to_chr_order[g_prev]
            c2, o2 = gene_to_chr_order[g_next]
            if c1 == c2 and o2 - o1 == 2:
                return chr_order_to_gene.get((c1, o1 + 1))
        return None

    return uniprot_to_gene, wp_to_genes, old_locus_to_gene, resolve_old_locus, pdb_db_to_genes


def build_sequence_matcher():
    faa_seqs: dict[str, str] = {}
    if not os.path.exists(FAA_PATH):
        return lambda _s: []
    cur_g = None
    cur_s: list[str] = []
    with open(FAA_PATH) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if cur_g:
                    faa_seqs[cur_g] = "".join(cur_s)
                cur_g = line[1:].split()[0]
                cur_s = []
            else:
                cur_s.append(line)
        if cur_g:
            faa_seqs[cur_g] = "".join(cur_s)

    kmer_idx: dict[str, list[str]] = {}
    for g, s in faa_seqs.items():
        seen = set()
        for i in range(0, len(s) - 7, 3):
            km = s[i : i + 8]
            if km not in seen:
                seen.add(km)
                kmer_idx.setdefault(km, []).append(g)

    def strip_tags(seq: str) -> str:
        seq = re.sub(
            r"^M?A?H{5,10}(MGTLEAQTQGPGS|SSGVDLGTENLYFQS|ENLYFQ[GS]|G{1,4}S?)*", "", seq
        )
        seq = re.sub(r"(LE)?H{5,10}$", "", seq)
        return seq

    def match_seq_to_gene(seq: str) -> list[str]:
        s = strip_tags(seq or "")
        if len(s) < 25:
            return []
        exact = [g for g, ref in faa_seqs.items() if s in ref or ref in s]
        if exact:
            return sorted(exact)
        counts: dict[str, int] = {}
        for i in range(0, len(s) - 7):
            for g in kmer_idx.get(s[i : i + 8], ()):
                counts[g] = counts.get(g, 0) + 1
        if not counts:
            return []
        candidates = sorted(counts.items(), key=lambda x: -x[1])[:5]
        best_matches: list[str] = []
        best_ident = 0.0
        for g, _ in candidates:
            ref = faa_seqs[g]
            sm = SequenceMatcher(None, s, ref, autojunk=False)
            matching = sum(b.size for b in sm.get_matching_blocks())
            ident = matching / min(len(s), len(ref))
            if ident >= 0.85:
                if ident > best_ident + 0.02:
                    best_ident = ident
                    best_matches = [g]
                elif abs(ident - best_ident) <= 0.02:
                    best_matches.append(g)
        return sorted(set(best_matches))

    return match_seq_to_gene


def build_pdb_catalogue(genes_df: pd.DataFrame, sc_df: pd.DataFrame) -> pd.DataFrame:
    search_json = os.path.join(CACHE_DIR, "pdb_search_results.json")
    meta_files = [
        os.path.join(CACHE_DIR, "pdb_meta_1.json"),
        os.path.join(CACHE_DIR, "pdb_meta_2.json"),
    ]
    lig_files = [
        os.path.join(CACHE_DIR, "pdb_ligs_1.json"),
        os.path.join(CACHE_DIR, "pdb_ligs_2.json"),
    ]

    valid_ids = {
        x["identifier"].upper()
        for x in json.load(open(search_json)).get("result_set", [])
    }

    entries_by_id = {}
    for fn in meta_files:
        for e in json.load(open(fn))["data"]["entries"]:
            if e["rcsb_id"].upper() in valid_ids:
                entries_by_id[e["rcsb_id"].upper()] = e

    ligs_by_id: dict[str, list[str]] = {}
    for fn in lig_files:
        for e in json.load(open(fn))["data"]["entries"]:
            pid = e["rcsb_id"].upper()
            loi, other = [], []
            for x in e.get("nonpolymer_entities") or []:
                cid = ((x.get("pdbx_entity_nonpoly") or {}).get("comp_id") or "").strip().upper()
                if not cid or cid in CRYSTAL_ADDITIVES:
                    continue
                ann = x.get("rcsb_nonpolymer_entity_annotation") or []
                is_loi = any(a.get("type") == "SUBJECT_OF_INVESTIGATION" for a in ann)
                if is_loi:
                    if cid not in loi:
                        loi.append(cid)
                else:
                    if cid not in other and cid not in loi:
                        other.append(cid)
            ligs_by_id[pid] = loi + other

    (
        uniprot_to_gene,
        wp_to_genes,
        _old_map,
        resolve_old_locus,
        pdb_db_to_genes,
    ) = build_identifier_maps(genes_df)
    match_seq_to_gene = build_sequence_matcher()

    sc_map = sc_df.set_index("Gene").to_dict("index")
    gene_sym = genes_df.set_index("Gene")["Gene_Name_Final"].to_dict()
    gene_uni = genes_df.set_index("Gene")["UniProt"].to_dict()

    rows = []
    for pdb_id, e in entries_by_id.items():
        title = ((e.get("struct") or {}).get("title") or "").strip()
        methods = ";".join(
            x.get("method", "") for x in (e.get("exptl") or []) if x.get("method")
        )
        einfo = e.get("rcsb_entry_info") or {}
        res_list = einfo.get("resolution_combined") or []
        res_a = round(float(res_list[0]), 2) if res_list and res_list[0] is not None else None

        # Combine nonpolymer_entities with nonpolymer_bound_components (excluding additives)
        lig_list = list(ligs_by_id.get(pdb_id, []))
        for c in einfo.get("nonpolymer_bound_components") or []:
            cu = str(c).strip().upper()
            if cu and cu not in CRYSTAL_ADDITIVES and cu not in lig_list:
                lig_list.append(cu)
        bound_ligands = ";".join(lig_list)

        release_date = ((e.get("rcsb_accession_info") or {}).get("initial_release_date") or "")[:10]
        cit = e.get("rcsb_primary_citation") or {}
        pmid_raw = cit.get("pdbx_database_id_PubMed")
        pubmed_id = str(int(pmid_raw)) if pmid_raw is not None else ""

        ent_candidates: list[tuple[str, str]] = []
        bps_uniprots: list[str] = []

        for pe in e.get("polymer_entities") or []:
            orgs = pe.get("rcsb_entity_source_organism") or []
            is_bps = any(
                "burkholderia pseudomallei" in str(o.get("ncbi_scientific_name") or "").lower()
                or "burkholderia pseudomallei" in str(o.get("scientific_name") or "").lower()
                for o in orgs
            )
            if not is_bps:
                continue

            refs = (
                (pe.get("rcsb_polymer_entity_container_identifiers") or {}).get(
                    "reference_sequence_identifiers"
                )
                or []
            )
            pe_genes: list[str] = []
            pe_unis: list[str] = []

            for ref in refs:
                dbn = ref.get("database_name")
                acc = (ref.get("database_accession") or "").strip()
                if dbn == "UniProt" and acc:
                    pe_unis.append(acc)
                    if acc not in bps_uniprots:
                        bps_uniprots.append(acc)
                    if acc in uniprot_to_gene:
                        pe_genes.extend(uniprot_to_gene[acc])
                elif dbn == "RefSeq" and acc:
                    acc_nv = acc.split(".")[0]
                    if acc in wp_to_genes or acc_nv in wp_to_genes:
                        pe_genes.extend(wp_to_genes.get(acc, wp_to_genes.get(acc_nv, [])))

            if not pe_genes:
                texts = [title, (pe.get("rcsb_polymer_entity") or {}).get("pdbx_description") or ""]
                for o in orgs:
                    for gn in o.get("rcsb_gene_name") or []:
                        if gn.get("value"):
                            texts.append(gn["value"])
                joined = " ".join(texts)
                for m in re.findall(r"\b(BPS_RS\d{5})\b", joined, flags=re.I):
                    pe_genes.append(m.upper())
                for m in re.findall(r"\b(BPS[LS]\d{4}[a-zA-Z]?)\b", joined, flags=re.I):
                    rg = resolve_old_locus(m.upper())
                    if rg:
                        pe_genes.append(rg)

            if not pe_genes:
                seq = ((pe.get("entity_poly") or {}).get("pdbx_seq_one_letter_code_can")) or ""
                pe_genes.extend(match_seq_to_gene(seq))

            for g in pe_genes:
                if g not in [x[0] for x in ent_candidates]:
                    ent_candidates.append((g, pe_unis[0] if pe_unis else ""))

        if not ent_candidates and pdb_id in pdb_db_to_genes:
            for g in pdb_db_to_genes[pdb_id]:
                ent_candidates.append((g, ""))

        if ent_candidates:
            ent_candidates.sort(
                key=lambda x: sc_map.get(x[0], {}).get("Target_Priority") or -1.0,
                reverse=True,
            )
            best_g, pdb_u = ent_candidates[0]
            k96_u = str(gene_uni.get(best_g) or "").strip().rstrip(";")
            u_final = k96_u.split(";")[0] if k96_u and k96_u != "nan" else pdb_u
            sc = sc_map.get(best_g, {})
            sym_raw = str(sc.get("Symbol") or gene_sym.get(best_g) or "").strip()
            sym = sym_raw if sym_raw and sym_raw != "nan" else best_g
            prio = sc.get("Target_Priority")
            tier = sc.get("Tier") or ""
        else:
            best_g = ""
            sym = ""
            u_final = ";".join(bps_uniprots)
            prio = None
            tier = ""

        rows.append(
            {
                "pdb_id": pdb_id,
                "Gene": best_g,
                "Symbol": sym,
                "uniprot_acc": u_final,
                "Target_Priority": prio,
                "Target_Tier": tier,
                "title": title,
                "method": methods,
                "resolution_A": res_a,
                "bound_ligands": bound_ligands,
                "release_date": release_date,
                "pubmed_id": pubmed_id,
                "rcsb_url": f"https://www.rcsb.org/structure/{pdb_id}",
            }
        )

    df = pd.DataFrame(rows)
    df = df.sort_values(
        by=["Target_Priority", "resolution_A", "pdb_id"],
        ascending=[False, True, True],
        na_position="last",
    ).reset_index(drop=True)
    os.makedirs(os.path.dirname(OUT_PDB), exist_ok=True)
    df.to_csv(OUT_PDB, index=False)
    return df


def build_interpro_domains() -> pd.DataFrame:
    raw_path = os.path.join(CACHE_DIR, "interpro_top40_raw.json")
    cache = json.load(open(raw_path))

    rows = []
    for gene, rec in cache.items():
        sym = rec["Symbol"]
        u_acc = rec["uniprot_acc"]
        std_entries = rec.get("standard_entries") or []
        iprn_entries = rec.get("interpro_n_entries") or []

        if std_entries:
            for item in std_entries:
                meta = item.get("metadata") or {}
                acc = meta.get("accession") or ""
                sdb = meta.get("source_database") or "interpro"
                ename = meta.get("name") or ""
                etype = meta.get("type") or ""
                for prot in item.get("proteins") or []:
                    if str(prot.get("accession") or "").upper() != u_acc.upper():
                        continue
                    for loc in prot.get("entry_protein_locations") or []:
                        for frag in loc.get("fragments") or []:
                            rows.append(
                                {
                                    "Gene": gene,
                                    "Symbol": sym,
                                    "uniprot_acc": u_acc,
                                    "accession": acc,
                                    "source_db": sdb,
                                    "entry_name": ename,
                                    "entry_type": etype,
                                    "start_pos": int(frag["start"]),
                                    "end_pos": int(frag["end"]),
                                    "is_interpro_n": 0,
                                }
                            )
        elif iprn_entries:
            for iprn_dict in iprn_entries:
                if not isinstance(iprn_dict, dict):
                    continue
                for sig_key, val in iprn_dict.items():
                    if not isinstance(val, dict):
                        continue
                    acc = val.get("accession") or sig_key
                    sdb = val.get("source_database") or ""
                    ename = val.get("name") or ""
                    etype = val.get("type") or ""
                    integ = val.get("integrated")
                    for loc in val.get("entry_protein_locations") or []:
                        for frag in loc.get("fragments") or []:
                            rows.append(
                                {
                                    "Gene": gene,
                                    "Symbol": sym,
                                    "uniprot_acc": u_acc,
                                    "accession": acc,
                                    "source_db": sdb,
                                    "entry_name": ename,
                                    "entry_type": etype,
                                    "start_pos": int(frag["start"]),
                                    "end_pos": int(frag["end"]),
                                    "is_interpro_n": 1,
                                }
                            )
                            if isinstance(integ, dict) and integ.get("accession"):
                                rows.append(
                                    {
                                        "Gene": gene,
                                        "Symbol": sym,
                                        "uniprot_acc": u_acc,
                                        "accession": integ["accession"],
                                        "source_db": integ.get("source_database") or "interpro",
                                        "entry_name": integ.get("name") or ename,
                                        "entry_type": integ.get("type") or etype,
                                        "start_pos": int(frag["start"]),
                                        "end_pos": int(frag["end"]),
                                        "is_interpro_n": 1,
                                    }
                                )

    df = pd.DataFrame(rows)
    df = df.drop_duplicates(
        subset=["Gene", "accession", "start_pos", "end_pos", "is_interpro_n"]
    ).sort_values(["Gene", "start_pos", "end_pos", "accession"]).reset_index(drop=True)
    # Reorder by target priority order in cache, then start_pos
    gene_order = {g: idx for idx, g in enumerate(cache.keys())}
    df["_ord"] = df["Gene"].map(gene_order)
    df = df.sort_values(["_ord", "start_pos", "end_pos", "accession"]).drop(columns=["_ord"]).reset_index(drop=True)
    os.makedirs(os.path.dirname(OUT_INTERPRO), exist_ok=True)
    df.to_csv(OUT_INTERPRO, index=False)
    return df


def build_string_ppi_edges(
    genes_df: pd.DataFrame,
    sc_df: pd.DataFrame,
    coex_df: pd.DataFrame,
    operons_df: pd.DataFrame,
) -> pd.DataFrame:
    raw_tsv = os.path.join(CACHE_DIR, "string_network_raw.tsv")
    raw = pd.read_csv(raw_tsv, sep="\t")

    _u, _wp, _old, resolve_old_locus, _pdb = build_identifier_maps(genes_df)

    sid_to_gene: dict[str, str] = {}
    for _, r in genes_df.iterrows():
        s = str(r["STRING"] or "").strip()
        if s and s != "nan":
            for tok in s.split(";"):
                tok = tok.strip()
                if tok:
                    sid_to_gene[tok] = r["Gene"]

    sc_sym = sc_df.set_index("Gene")["Symbol"].to_dict()
    gene_sym = genes_df.set_index("Gene")["Gene_Name_Final"].to_dict()

    def map_sid(sid: str) -> str | None:
        if sid in sid_to_gene:
            return sid_to_gene[sid]
        parts = sid.split(".", 1)
        if len(parts) == 2:
            return resolve_old_locus(parts[1].upper())
        return None

    def get_sym(gene: str) -> str:
        s = str(sc_sym.get(gene) or gene_sym.get(gene) or "").strip()
        return s if s and s != "nan" else gene

    # Undirected RNA-seq co-expression set from coexpression_edges
    coex_pairs = set()
    for a, b in zip(coex_df["source"], coex_df["target"]):
        if a and b:
            coex_pairs.add((a, b) if a <= b else (b, a))

    # Multi-gene operon lookup from operons + genes.Operon_ID
    gene_operon: dict[str, str] = {}
    for _, r in operons_df.iterrows():
        if int(r["n_genes"] or 0) >= 2:
            op_id = str(r["Operon_ID"])
            for g in str(r["gene_ids"] or "").split(";"):
                g = g.strip()
                if g:
                    gene_operon[g] = op_id

    rows = []
    seen_pairs = set()
    for _, r in raw.iterrows():
        ga = map_sid(str(r["stringId_A"]))
        gb = map_sid(str(r["stringId_B"]))
        if not ga or not gb or ga == gb:
            continue
        pair = (ga, gb) if ga <= gb else (gb, ga)
        if pair in seen_pairs:
            continue
        seen_pairs.add(pair)

        in_coex = pair in coex_pairs
        same_op = (
            ga in gene_operon
            and gb in gene_operon
            and gene_operon[ga] == gene_operon[gb]
        )

        rows.append(
            {
                "Gene_A": ga,
                "Symbol_A": get_sym(ga),
                "Gene_B": gb,
                "Symbol_B": get_sym(gb),
                "stringId_A": str(r["stringId_A"]),
                "stringId_B": str(r["stringId_B"]),
                "combined_score": round(float(r["score"]), 3),
                "escore": round(float(r["escore"]), 3),
                "dscore": round(float(r["dscore"]), 3),
                "nscore": round(float(r["nscore"]), 3),
                "fscore": round(float(r["fscore"]), 3),
                "pscore": round(float(r["pscore"]), 3),
                "ascore": round(float(r["ascore"]), 3),
                "tscore": round(float(r["tscore"]), 3),
                "in_atlas_coexpression": bool(in_coex),
                "same_operon": bool(same_op),
            }
        )

    df = pd.DataFrame(rows).sort_values(
        by=["combined_score", "escore", "Gene_A", "Gene_B"],
        ascending=[False, False, True, True],
    ).reset_index(drop=True)
    os.makedirs(os.path.dirname(OUT_STRING), exist_ok=True)
    df.to_csv(OUT_STRING, index=False)
    return df


def refresh_caches(genes_df: pd.DataFrame, sc_df: pd.DataFrame):
    """Optional online refresh using official skill wrapper scripts via `uv run`."""
    os.makedirs(CACHE_DIR, exist_ok=True)
    search_out = os.path.join(CACHE_DIR, "pdb_search_results.json")
    subprocess.run(
        [
            UV_BIN, "run", "--offline",
            os.path.join(PDB_SCRIPTS, "search_pdb.py"),
            "--query", json.dumps(PDB_SEARCH_QUERY),
            "--return_type", "entry",
            "--sort_by", "rcsb_accession_info.initial_release_date",
            "--sort_direction", "desc",
            "--output", search_out,
        ],
        check=True,
    )
    ids = [x["identifier"] for x in json.load(open(search_out)).get("result_set", [])]
    batches = [ids[:170], ids[170:]]
    for idx, batch in enumerate(batches, 1):
        bjson = json.dumps(batch)
        gql_meta = (
            f"{{ entries(entry_ids: {bjson}) {{ rcsb_id struct {{ title }} exptl {{ method }} "
            f"rcsb_entry_info {{ resolution_combined nonpolymer_bound_components }} "
            f"rcsb_accession_info {{ initial_release_date }} "
            f"rcsb_primary_citation {{ pdbx_database_id_PubMed title year }} "
            f"polymer_entities {{ rcsb_id rcsb_polymer_entity {{ pdbx_description }} "
            f"rcsb_entity_source_organism {{ ncbi_taxonomy_id ncbi_scientific_name scientific_name rcsb_gene_name {{ value }} }} "
            f"rcsb_polymer_entity_container_identifiers {{ reference_sequence_identifiers {{ database_accession database_name }} }} "
            f"entity_poly {{ pdbx_seq_one_letter_code_can }} }} }} }}"
        )
        subprocess.run(
            [
                UV_BIN, "run", "--offline",
                os.path.join(PDB_SCRIPTS, "fetch_pdb_metadata.py"),
                "--query", gql_meta,
                "--output", os.path.join(CACHE_DIR, f"pdb_meta_{idx}.json"),
            ],
            check=True,
        )
        gql_lig = (
            f"{{ entries(entry_ids: {bjson}) {{ rcsb_id nonpolymer_entities {{ "
            f"pdbx_entity_nonpoly {{ comp_id name }} "
            f"rcsb_nonpolymer_entity_annotation {{ comp_id type }} }} }} }}"
        )
        subprocess.run(
            [
                UV_BIN, "run", "--offline",
                os.path.join(PDB_SCRIPTS, "fetch_pdb_metadata.py"),
                "--query", gql_lig,
                "--output", os.path.join(CACHE_DIR, f"pdb_ligs_{idx}.json"),
            ],
            check=True,
        )

    # STRING top 200 prioritized targets
    merged = sc_df.merge(genes_df[["Gene", "STRING"]], on="Gene", how="inner")
    merged = merged[merged["STRING"].notna() & (merged["STRING"] != "")].sort_values(
        ["Target_Priority", "Gene"], ascending=[False, True]
    )
    extra_genes = [
        "BPS_RS23870", "BPS_RS13525", "BPS_RS17315",
        "BPS_RS13300", "BPS_RS11770", "BPS_RS27110", "BPS_RS16275",
    ]
    sids: list[str] = []
    for s in merged["STRING"]:
        sid = str(s).split(";")[0].strip()
        if sid and sid not in sids and len(sids) < 195:
            sids.append(sid)
    for _, r in genes_df[genes_df["Gene"].isin(extra_genes)].iterrows():
        sid = str(r["STRING"] or "").split(";")[0].strip()
        if sid and sid not in sids:
            sids.append(sid)
    for s in merged["STRING"]:
        sid = str(s).split(";")[0].strip()
        if sid and sid not in sids and len(sids) < 200:
            sids.append(sid)

    subprocess.run(
        [
            UV_BIN, "run", "--offline", STRING_CLI, "network",
            "--identifiers", *sids,
            "--species", "272560",
            "--add_nodes", "50",
            "--required_score", "400",
            "--output", os.path.join(CACHE_DIR, "string_network_raw.tsv"),
        ],
        check=True,
    )

    # InterPro + InterPro-N top 40 prioritized targets via fetch_interpro_data
    sys.path.append(INTERPRO_SCRIPTS)
    from interpro_client import fetch_interpro_data  # type: ignore

    top30 = sc_df[sc_df["UniProt"].notna() & (sc_df["UniProt"] != "")].sort_values(
        ["Target_Priority", "Gene"], ascending=[False, True]
    ).head(30)
    extra_ipr = [
        "BPS_RS27110", "BPS_RS16275", "BPS_RS27105", "BPS_RS26940", "BPS_RS13300",
        "BPS_RS15020", "BPS_RS13525", "BPS_RS11770", "BPS_RS17315", "BPS_RS23870",
    ]
    extras_df = sc_df[
        sc_df["Gene"].isin(extra_ipr) & ~sc_df["Gene"].isin(set(top30["Gene"]))
    ].sort_values("Target_Priority", ascending=False)
    ipr_targets = pd.concat([top30, extras_df], ignore_index=True)

    ipr_cache = {}
    for _, r in ipr_targets.iterrows():
        gene = str(r["Gene"])
        acc = str(r["UniProt"]).split(";")[0].strip()
        sym = str(r["Symbol"]) if r["Symbol"] else gene
        std_items = list(
            fetch_interpro_data(
                endpoint="entry",
                source_db="interpro",
                linked_endpoint="protein",
                linked_source_db="uniprot",
                linked_accession=acc,
            )
        )
        iprn_items = []
        if not std_items:
            iprn_items = list(
                fetch_interpro_data(
                    endpoint="protein",
                    source_db="uniprot",
                    accession=acc,
                    flags=["interpro_n"],
                )
            )
        ipr_cache[gene] = {
            "Gene": gene,
            "Symbol": sym,
            "Target_Priority": float(r["Target_Priority"]),
            "Target_Tier": str(r["Tier"]),
            "uniprot_acc": acc,
            "standard_entries": std_items,
            "interpro_n_entries": iprn_items,
        }
    with open(os.path.join(CACHE_DIR, "interpro_top40_raw.json"), "w") as f:
        json.dump(ipr_cache, f, indent=2)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--refresh", action="store_true", help="Re-query remote APIs before building CSVs")
    args = ap.parse_args()

    genes_df, sc_df, coex_df, operons_df = load_readonly_db()
    if args.refresh:
        refresh_caches(genes_df, sc_df)

    pdb_df = build_pdb_catalogue(genes_df, sc_df)
    ipr_df = build_interpro_domains()
    str_df = build_string_ppi_edges(genes_df, sc_df, coex_df, operons_df)

    mapped_pdb = pdb_df[pdb_df["Gene"] != ""]
    lig_pdb = pdb_df[pdb_df["bound_ligands"] != ""]
    print(
        f"[PDB]      {len(pdb_df)} structures -> {OUT_PDB} "
        f"({len(mapped_pdb)} mapped across {mapped_pdb['Gene'].nunique()} unique BPS_RS genes; "
        f"{len(lig_pdb)} ligand/metal-bound)"
    )
    print(
        f"[InterPro] {len(ipr_df)} domain/family/site fragments across "
        f"{ipr_df['Gene'].nunique()} targets -> {OUT_INTERPRO} "
        f"(interpro_n rows: {int((ipr_df['is_interpro_n'] == 1).sum())} across "
        f"{ipr_df.loc[ipr_df['is_interpro_n'] == 1, 'Gene'].nunique()} dark-matter targets)"
    )
    print(
        f"[STRING]   {len(str_df)} edges across "
        f"{len(set(str_df['Gene_A']) | set(str_df['Gene_B']))} BPS_RS nodes -> {OUT_STRING} "
        f"(in_atlas_coexpression={int(str_df['in_atlas_coexpression'].sum())}, "
        f"same_operon={int(str_df['same_operon'].sum())})"
    )


if __name__ == "__main__":
    main()
