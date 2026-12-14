#!/usr/bin/env python3
"""
07_build_enrichment.py — turn the raw UniProt mapping into clean enrichment
tables and a protein FASTA for downstream sequence searches.

Outputs (data/genes/):
  gene_annotation_enriched.csv  one row/gene: UniProt acc, names, function, EC,
                                KEGG, STRING, Pfam, InterPro, PDB, keywords
  gene_go_terms.csv             long: Gene, GO_ID, aspect, term
  proteins.faa                  amino-acid FASTA keyed by our locus tag (Gene)
"""
import os, re, textwrap
import pandas as pd
import requests

PKG = os.path.join(os.getcwd(), "BPS_Transcriptome_Atlas")
G = os.path.join(PKG, "data", "genes")
raw = pd.read_csv(os.path.join(G, "uniprot_raw.tsv"), sep="\t", dtype=str)
print("raw rows:", len(raw), "cols:", list(raw.columns))

def col(*names):
    for n in names:
        if n in raw.columns:
            return n
    return None

C = {k: col(*v) for k, v in {
    "wp": ["From"], "acc": ["Entry"], "gene_primary": ["Gene Names (primary)"],
    "gene_names": ["Gene Names"], "protein": ["Protein names"], "ec": ["EC number"],
    "func": ["Function [CC]"], "go_id": ["Gene Ontology IDs"],
    "go_p": ["Gene Ontology (biological process)"], "go_f": ["Gene Ontology (molecular function)"],
    "go_c": ["Gene Ontology (cellular component)"], "kegg": ["KEGG"], "string": ["STRING"],
    "pfam": ["Pfam"], "interpro": ["InterPro"], "chembl": ["ChEMBL"], "drugbank": ["DrugBank"],
    "pdb": ["PDB"], "kw": ["Keywords"], "len": ["Length"]}.items()}

def nonnull_score(r):
    # prioritise the richest-annotated UniProt entry for each non-redundant
    # protein (same WP_ across strains); function/EC/GO are the high-value fields.
    s = 0.0
    for k, w in [("func", 3), ("ec", 2), ("go_id", 2), ("pfam", 1),
                 ("kegg", 1), ("interpro", 1), ("gene_primary", 1)]:
        if C[k] and pd.notna(r.get(C[k])) and str(r.get(C[k])).strip():
            s += w
    gn = str(r.get(C["gene_names"]) or "")
    if re.search(r"BPS[LS]\d", gn):       # tiebreaker: K96243 ordered-locus entry
        s += 0.1
    return s

# ---- dedupe to one best UniProt row per RefSeq WP_ id -------------------
raw["_score"] = raw.apply(nonnull_score, axis=1)
best = (raw.sort_values("_score", ascending=False)
           .drop_duplicates(subset=[C["wp"]], keep="first")).copy()
print("unique WP mapped:", len(best))

# ---- join onto our gene catalogue (Gene, Gene_Name, Product, Protein_ID, Length_bp)
genes = pd.read_csv(os.path.join(G, "gene_annotation.csv"))
lens = pd.read_csv(os.path.join(G, "gene_lengths.csv"))
genes = genes.merge(lens, on="Gene", how="left")
m = best.rename(columns={C["wp"]: "Protein_ID"})

def take(c): return m[C[c]] if C[c] else pd.NA
enr = pd.DataFrame({
    "Protein_ID": m["Protein_ID"], "UniProt": take("acc"),
    "UniProt_Gene": take("gene_primary"), "UniProt_Protein_Name": take("protein"),
    "EC_Number": take("ec"), "Function": take("func"),
    "KEGG": take("kegg"), "STRING": take("string"), "Pfam": take("pfam"),
    "InterPro": take("interpro"), "PDB": take("pdb"), "ChEMBL": take("chembl"),
    "DrugBank": take("drugbank"), "UniProt_Keywords": take("kw")})
out = genes.merge(enr, on="Protein_ID", how="left")

# best display name: existing Gene_Name -> UniProt gene -> '-'
out["Gene_Name_Final"] = (out["Gene_Name"].fillna("").replace("", pd.NA)
                          .fillna(out["UniProt_Gene"]))
# best function/product: UniProt protein name (usually richer) else original Product
out["Product_Final"] = out["UniProt_Protein_Name"].fillna(out["Product"])
out.to_csv(os.path.join(G, "gene_annotation_enriched.csv"), index=False)
print("wrote gene_annotation_enriched.csv:", out.shape,
      "| with UniProt:", out["UniProt"].notna().sum(),
      "| with function:", out["Function"].notna().sum(),
      "| with EC:", out["EC_Number"].notna().sum())

# ---- long GO table -----------------------------------------------------
def parse_go(series_text, aspect):
    rows = []
    for gene, txt in series_text.items():
        if pd.isna(txt):
            continue
        for term in str(txt).split(";"):
            mm = re.search(r"(.*?)\s*\[(GO:\d+)\]", term.strip())
            if mm:
                rows.append({"Gene": gene, "GO_ID": mm.group(2),
                             "aspect": aspect, "term": mm.group(1).strip()})
    return rows

g2 = out.set_index("Gene")
go_rows = []
for asp, key in [("BP", "go_p"), ("MF", "go_f"), ("CC", "go_c")]:
    if C[key]:
        s = best.rename(columns={C["wp"]: "Protein_ID"})[["Protein_ID", C[key]]]
        s = out[["Gene", "Protein_ID"]].merge(s, on="Protein_ID", how="left").set_index("Gene")[C[key]]
        go_rows += parse_go(s, asp)
go = pd.DataFrame(go_rows).drop_duplicates()
go.to_csv(os.path.join(G, "gene_go_terms.csv"), index=False)
print("wrote gene_go_terms.csv:", go.shape, "| genes with GO:", go.Gene.nunique())

# ---- protein FASTA: translate the reference CDS (covers all genes) ------
# NCBI bacterial code (table 11): same as standard for sense codons; we strip
# the trailing stop. Headers in cds.fna carry [locus_tag=...] = our Gene.
CODON = {}
bases = "TCAG"
aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, a in enumerate(aas):
    CODON["".join(bases[(i >> s) & 3] for s in (4, 2, 0))] = a

def translate(nt):
    nt = nt.upper().replace("U", "T")
    aa = [CODON.get(nt[i:i+3], "X") for i in range(0, len(nt) - len(nt) % 3, 3)]
    seq = "".join(aa)
    if seq.endswith("*"):
        seq = seq[:-1]
    return seq.replace("*", "X")

cds_path = next((p for p in [os.path.join(os.getcwd(), "reference_genome", "cds.fna"),
                             os.path.join(os.getcwd(), "reference_genome", "cds_clean.fna")]
                 if os.path.exists(p)), None)
prot = {}
if cds_path:
    name, buf = None, []
    with open(cds_path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    prot[name] = translate("".join(buf))
                mm = re.search(r"\[locus_tag=([^\]]+)\]", line)
                name = mm.group(1) if mm else None
                buf = []
            elif name:
                buf.append(line.strip())
    if name:
        prot[name] = translate("".join(buf))

valid_genes = set(out["Gene"])
with open(os.path.join(G, "proteins.faa"), "w") as f:
    n = 0
    for gene, seq in prot.items():
        if gene in valid_genes and seq:
            f.write(f">{gene}\n" + "\n".join(textwrap.wrap(seq, 60)) + "\n")
            n += 1
print(f"wrote proteins.faa: {n} sequences (translated from {os.path.basename(cds_path or '?')})")
