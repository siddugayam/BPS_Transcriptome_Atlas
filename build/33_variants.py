#!/usr/bin/env python3
"""
33_variants.py — call expressed variants / strain SNPs from the existing BAMs
(bcftools) over high-coverage (Tier A) samples, against the K96243 genome. Maps
variants to genes; flags those in drug-target / resistance genes.

RNA-seq variant calling is limited to expressed regions and is noisier than
DNA-seq — treated as strain-variation signal, not definitive genotyping.
Output: variant_genes table (per-gene variant burden) + notable_variants.
"""
import os, subprocess, sqlite3
import pandas as pd

ROOT = os.getcwd()
PKG = os.path.join(ROOT, "BPS_Transcriptome_Atlas")
DB = os.path.join(PKG, "database", "bps_transcriptome.db")
GENOME = os.path.join(ROOT, "reference_genome", "genome.fna")
VCF = "/tmp/bps_variants.vcf.gz"
con = sqlite3.connect(DB)

# high-coverage samples (Tier A) that have a BAM
samp = pd.read_sql("SELECT Sample_ID FROM samples WHERE QC_Tier='A'", con)
bams = [os.path.join(ROOT, "aligned_bam", s + ".sorted.bam") for s in samp.Sample_ID]
bams = [b for b in bams if os.path.exists(b)]
open("/tmp/bamlist.txt", "w").write("\n".join(bams) + "\n")
print(f"calling variants over {len(bams)} Tier-A BAMs ...", flush=True)

if not os.path.exists(VCF):
    mp = subprocess.Popen(["bcftools", "mpileup", "-f", GENOME, "-b", "/tmp/bamlist.txt",
                           "-q", "20", "-Q", "20", "--max-depth", "50", "-a", "FORMAT/DP", "-Ou"],
                          stdout=subprocess.PIPE)
    subprocess.run(["bcftools", "call", "-mv", "--ploidy", "1", "-Oz", "-o", VCF], stdin=mp.stdout, check=True)
    mp.wait()
    subprocess.run(["bcftools", "index", VCF], check=True)

# extract variants: CHROM POS REF ALT AC AN
q = subprocess.run(["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT\t%INFO/AC\t%INFO/AN\n", VCF],
                   capture_output=True, text=True).stdout
rows = []
for ln in q.strip().split("\n"):
    if not ln:
        continue
    p = ln.split("\t")
    try:
        rows.append({"Chr": p[0], "POS": int(p[1]), "REF": p[2], "ALT": p[3],
                     "AC": int(p[4].split(",")[0]) if p[4] != "." else 0, "AN": int(p[5]) if p[5] != "." else 0})
    except Exception:
        pass
v = pd.DataFrame(rows)
print(f"variants called: {len(v)}")

# map to genes by coordinate
coord = pd.read_sql("SELECT Gene, Chr, Start, End FROM gene_coordinates", con)
def gene_at(chrom, pos):
    hit = coord[(coord.Chr == chrom) & (coord.Start <= pos) & (coord.End >= pos)]
    return hit.Gene.iloc[0] if len(hit) else None
v["Gene"] = [gene_at(c, p) for c, p in zip(v.Chr, v.POS)]
vg = v.dropna(subset=["Gene"])
ann = pd.read_sql("SELECT Gene, Gene_Name_Final AS Symbol, Product_Final AS Product, Is_AMR FROM genes", con)
by_gene = vg.groupby("Gene").agg(n_variants=("POS", "size"), max_alt_samples=("AC", "max")).reset_index()
by_gene = by_gene.merge(ann, on="Gene", how="left").sort_values("n_variants", ascending=False)
by_gene.to_sql("variant_genes", con, if_exists="replace", index=False)
# notable: variants in AMR / drug-target genes
tgt = set(pd.read_sql("SELECT Gene FROM drug_target_crossref WHERE Druggable_Family IS NOT NULL", con).Gene) \
      | set(ann[ann.Is_AMR == 1].Gene)
notable = vg[vg.Gene.isin(tgt)].merge(ann[["Gene", "Symbol", "Product"]], on="Gene", how="left")
notable.to_sql("notable_variants", con, if_exists="replace", index=False)
con.execute("CREATE INDEX IF NOT EXISTS ix_vg ON variant_genes(Gene)")
for t, d in [("variant_genes", "Per-gene expressed-variant burden (RNA-seq SNPs/indels, Tier-A samples, bcftools)."),
             ("notable_variants", "Expressed variants located in drug-target / AMR genes.")]:
    reg = pd.read_sql("SELECT * FROM _tables", con); reg = reg[reg.table_name != t]
    n = con.execute(f"SELECT COUNT(*) FROM {t}").fetchone()[0]; cc = pd.read_sql(f"PRAGMA table_info({t})", con).shape[0]
    reg = pd.concat([reg, pd.DataFrame([{"table_name": t, "n_rows": n, "n_cols": cc, "description": d}])], ignore_index=True)
    reg.to_sql("_tables", con, if_exists="replace", index=False)
con.commit(); con.close()
print(f"DONE. variant_genes: {len(by_gene)} | variants in target/AMR genes: {len(notable)}")
