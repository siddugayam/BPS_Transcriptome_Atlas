#!/usr/bin/env python3
"""36_annotate_variants.py — translate the RNA-seq variants to amino-acid changes and flag the
clinically meaningful ones -> table `variant_annotations`.

For every variant in notable_variants that falls in a CDS, this computes the codon and reference/
alternate amino acid (missense / synonymous / nonsense; indels classed inframe / frameshift), then
flags whether it sits in an AMR gene and whether it exactly matches a curated known resistance
mutation from build/35 (resistance_mutations). Turns the raw variant layer into something a
clinician can interpret.

Run:  /home/beerus/anaconda3/envs/pubtools/bin/python build/36_annotate_variants.py
"""
import os, re, sqlite3
import pandas as pd

BASE = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DB = os.path.join(BASE, "database", "bps_transcriptome.db")
GENOME = next((p for p in [
    os.path.join(BASE, "..", "reference_genome", "genome.fna"),
    "/media/beerus/DATA Dump/BPS_Dynamics/reference_genome/genome.fna",
] if os.path.exists(p)), os.path.join(BASE, "..", "reference_genome", "genome.fna"))

# Ambler class-A beta-lactamase numbering -> K96243 PenA (BPS_RS23870, 295 aa) 1-based CDS positions
AMBLER_EQUIV = {
    ("BPS_RS23870", "T147A"): {"p.T147A", "p.T153A"},
    ("BPS_RS23870", "P174L"): {"p.P174L", "p.P180L"},
    ("BPS_RS23870", "D240G"): {"p.D240G", "p.D245G"},
    ("BPS_RS23870", "V261I"): {"p.V261I", "p.V267I", "p.V264I"},
}

COMP = {"A": "T", "T": "A", "G": "C", "C": "G", "N": "N"}
CODON = {  # standard genetic code
 "TTT":"F","TTC":"F","TTA":"L","TTG":"L","CTT":"L","CTC":"L","CTA":"L","CTG":"L",
 "ATT":"I","ATC":"I","ATA":"I","ATG":"M","GTT":"V","GTC":"V","GTA":"V","GTG":"V",
 "TCT":"S","TCC":"S","TCA":"S","TCG":"S","CCT":"P","CCC":"P","CCA":"P","CCG":"P",
 "ACT":"T","ACC":"T","ACA":"T","ACG":"T","GCT":"A","GCC":"A","GCA":"A","GCG":"A",
 "TAT":"Y","TAC":"Y","TAA":"*","TAG":"*","CAT":"H","CAC":"H","CAA":"Q","CAG":"Q",
 "AAT":"N","AAC":"N","AAA":"K","AAG":"K","GAT":"D","GAC":"D","GAA":"E","GAG":"E",
 "TGT":"C","TGC":"C","TGA":"*","TGG":"W","CGT":"R","CGC":"R","CGA":"R","CGG":"R",
 "AGT":"S","AGC":"S","AGA":"R","AGG":"R","GGT":"G","GGC":"G","GGA":"G","GGG":"G"}
comp = lambda b: COMP.get(b.upper(), "N")
tr = lambda c: CODON.get(c.upper(), "X")


def load_genome(fp):
    seqs, name, buf = {}, None, []
    for ln in open(fp):
        if ln.startswith(">"):
            if name: seqs[name] = "".join(buf)
            name = ln[1:].split()[0]; buf = []
        else:
            buf.append(ln.strip())
    if name: seqs[name] = "".join(buf)
    return {k: v.upper() for k, v in seqs.items()}


seq = load_genome(GENOME)
print("genome loaded:", {k: len(v) for k, v in seq.items()})
con = sqlite3.connect(DB)
coords = {r.Gene: (r.Chr, int(r.Start), int(r.End), r.Strand)
          for r in pd.read_sql("SELECT Gene,Chr,Start,End,Strand FROM gene_coordinates", con).itertuples()}
amr_set = set(pd.read_sql("SELECT Gene FROM genes WHERE Is_AMR=1", con).Gene)
var = pd.read_sql("SELECT Chr,POS,REF,ALT,AC,AN,Gene,Symbol,Product FROM notable_variants", con)

# curated known simple residue changes, keyed by locus tag
known = {}
for r in pd.read_sql("SELECT locus_tag,change,drug FROM resistance_mutations WHERE locus_tag<>''", con).itertuples():
    m = re.match(r"^([A-Z])(\d+)([A-Z])$", str(r.change).strip())
    if m:
        known.setdefault(r.locus_tag, []).append((m.group(1), int(m.group(2)), m.group(3), r.change, r.drug))
known_gene_set = set(pd.read_sql("SELECT DISTINCT locus_tag FROM resistance_mutations WHERE locus_tag<>''", con).locus_tag)


def annotate(v):
    g = v.Gene
    if g not in coords:
        return "non-coding / unassigned", "", 0
    chrom, start, end, strand = coords[g]
    s = seq.get(chrom, "")
    REF, ALT = str(v.REF).upper(), str(v.ALT).upper()
    if len(REF) != 1 or len(ALT) != 1:                     # indel
        d = len(ALT) - len(REF)
        return ("inframe indel" if d % 3 == 0 else "frameshift"), "", 0
    cds_i = (v.POS - start) if strand == "+" else (end - v.POS)   # 0-based coding offset
    if cds_i < 0 or cds_i >= (end - start + 1):
        return "out-of-CDS", "", 0
    codon_no, pin = cds_i // 3, cds_i % 3
    base0 = codon_no * 3
    bases = []
    for k in range(3):
        ci = base0 + k
        gi = (start - 1 + ci) if strand == "+" else (end - 1 - ci)
        if gi < 0 or gi >= len(s): return "uncertain", "", 0
        b = s[gi]
        bases.append(comp(b) if strand == "-" else b)
    ref_base = REF if strand == "+" else comp(REF)
    alt_base = ALT if strand == "+" else comp(ALT)
    if bases[pin] != ref_base:
        return "uncertain (ref mismatch)", "", 0
    ref_codon = "".join(bases)
    alt_codon = ref_codon[:pin] + alt_base + ref_codon[pin + 1:]
    ra, aa = tr(ref_codon), tr(alt_codon)
    apos = codon_no + 1
    eff = "synonymous" if ra == aa else ("nonsense" if aa == "*" else "missense")
    return eff, f"p.{ra}{apos}{aa}", apos


rows = []
for v in var.itertuples():
    eff, aa, apos = annotate(v)
    in_known_gene = v.Gene in known_gene_set
    matched, matched_drug = "", ""
    if in_known_gene and aa:
        m = re.match(r"^p\.([A-Z])(\d+)([A-Z*])$", aa)
        if m:
            for (kr, kp, ka, kchange, kdrug) in known.get(v.Gene, []):
                equiv = AMBLER_EQUIV.get((v.Gene, kchange), {f"p.{kr}{kp}{ka}"})
                if aa in equiv or (int(m.group(2)) == kp and m.group(1) == kr and m.group(3) == ka):
                    matched, matched_drug = kchange, kdrug
    rows.append(dict(Chr=v.Chr, POS=v.POS, REF=v.REF, ALT=v.ALT, AC=v.AC, AN=v.AN,
                     Gene=v.Gene, Symbol=v.Symbol, Product=v.Product, effect=eff, aa_change=aa,
                     is_amr_gene=int(v.Gene in amr_set), in_known_resistance_gene=int(in_known_gene),
                     matches_known_mutation=matched, matched_drug=matched_drug))
ann = pd.DataFrame(rows)
ann.to_sql("variant_annotations", con, if_exists="replace", index=False)
con.execute("CREATE INDEX IF NOT EXISTS ix_va_gene ON variant_annotations(Gene)")
con.execute("CREATE INDEX IF NOT EXISTS ix_va_effect ON variant_annotations(effect)")

# register
try:
    reg = pd.read_sql("SELECT * FROM _tables", con); reg = reg[reg.table_name != "variant_annotations"]
    ncol = pd.read_sql("PRAGMA table_info(variant_annotations)", con).shape[0]
    reg = pd.concat([reg, pd.DataFrame([{"table_name": "variant_annotations", "n_rows": len(ann), "n_cols": ncol,
        "description": "RNA-seq variants in drug-target/AMR genes translated to amino-acid changes "
                       "(missense/synonymous/nonsense/indel), flagged for AMR genes and matches to curated "
                       "known resistance mutations (resistance_mutations)."}])], ignore_index=True)
    reg.to_sql("_tables", con, if_exists="replace", index=False)
except Exception as e:
    print("  (_tables update skipped:", e, ")")
con.commit()

print("variant_annotations:", len(ann))
print(" by effect:", ann.effect.value_counts().to_dict())
print(" missense in AMR genes:", ann[(ann.effect == 'missense') & (ann.is_amr_gene == 1)].shape[0])
print(" in a known-resistance gene:", ann[ann.in_known_resistance_gene == 1].shape[0])
hits = ann[ann.matches_known_mutation != ""]
print(" EXACT matches to a known resistance mutation:", len(hits))
for h in hits.itertuples():
    print(f"    {h.Symbol or h.Gene} {h.aa_change} == {h.matches_known_mutation} ({h.matched_drug})")
con.close()
