#!/usr/bin/env python3
"""
13_requantify.py — fix the uniform-strandedness bug: re-quantify every BAM with
its OWN auto-detected library layout (SE/PE) and strandedness, recovering signal
the original uniform `-s 2 -p` setting threw away.

Run from the PROJECT ROOT (contains aligned_bam/, reference_genome/, counts/):
    python3 BPS_Transcriptome_Atlas/build/13_requantify.py [sample1 sample2 ...]
With no args: all BAMs. Writes counts_requant/<sample>.txt + a requant_qc.csv,
and (when run on all) a new counts/master_counts_matrix.requant.csv.
"""
import os, sys, glob, subprocess, gzip, shutil, tempfile
from concurrent.futures import ThreadPoolExecutor
import pandas as pd

ROOT = os.getcwd()
BAMDIR = os.path.join(ROOT, "aligned_bam")
OUT = os.path.join(ROOT, "counts_requant")
os.makedirs(OUT, exist_ok=True)
GFF = "/tmp/genes_requant.gff"
if not os.path.exists(GFF):
    with gzip.open(os.path.join(ROOT, "reference_genome", "genes.gff.gz"), "rt") as f, open(GFF, "w") as o:
        o.write(f.read())

def assigned(summary):
    d = {}
    for ln in open(summary):
        if "\t" in ln and not ln.startswith("Status"):
            k, v = ln.split("\t"); d[k] = int(v)
    return d.get("Assigned", 0), sum(d.values())

def fc(bam, out, s, paired, threads=3):
    cmd = ["featureCounts", "-T", str(threads), "-s", str(s), "-t", "gene", "-g", "locus_tag",
           "-a", GFF, "-o", out, bam]
    if paired:
        cmd[1:1] = ["-p", "--countReadPairs"]
    subprocess.run(cmd, check=True, capture_output=True)

def process(bam):
    samp = os.path.basename(bam).replace(".sorted.bam", "")
    try:
        # layout: any paired reads?
        n_paired = int(subprocess.run(["samtools", "view", "-c", "-f", "1", bam],
                                      capture_output=True, text=True).stdout.strip() or 0)
        paired = n_paired > 0
        with tempfile.TemporaryDirectory() as td:
            sub = os.path.join(td, "sub.bam")
            subprocess.run(["samtools", "view", "-b", "-s", "42.03", bam, "-o", sub], check=True)
            subprocess.run(["samtools", "index", sub], check=True)
            a = {}
            for s in (0, 1, 2):
                fc(sub, os.path.join(td, f"d{s}.txt"), s, paired)
                a[s], _ = assigned(os.path.join(td, f"d{s}.txt") + ".summary")
        a0 = max(a[0], 1)
        f1, f2 = a[1] / a0, a[2] / a0
        chosen = 2 if (f2 >= 0.7 and f2 > f1) else 1 if (f1 >= 0.7 and f1 > f2) else 0
        fc(bam, os.path.join(OUT, samp + ".txt"), chosen, paired, threads=3)
        new_a, tot = assigned(os.path.join(OUT, samp + ".txt.summary"))
        return {"Sample_ID": samp, "Layout": "PE" if paired else "SE", "Chosen_s": chosen,
                "sub_s0": a[0], "sub_s1": a[1], "sub_s2": a[2],
                "New_Pct_Assigned": round(100 * new_a / tot, 1) if tot else 0}
    except Exception as e:
        return {"Sample_ID": samp, "error": str(e)[:120]}

def main():
    bams = sorted(glob.glob(os.path.join(BAMDIR, "*.sorted.bam")))
    want = sys.argv[1:]
    if want:
        bams = [b for b in bams if os.path.basename(b).replace(".sorted.bam", "") in want]
    print(f"Re-quantifying {len(bams)} BAMs (auto SE/PE + strand)...", flush=True)
    rows = []
    with ThreadPoolExecutor(max_workers=5) as ex:
        for i, r in enumerate(ex.map(process, bams), 1):
            rows.append(r)
            print(f"  [{i}/{len(bams)}] {r.get('Sample_ID')}: "
                  f"{r.get('Layout','?')} -s{r.get('Chosen_s','?')} -> {r.get('New_Pct_Assigned','ERR')}%",
                  flush=True)
    qc = pd.DataFrame(rows)
    qc.to_csv(os.path.join(OUT, "requant_qc.csv"), index=False)
    print("\nStrand chosen:", qc.Chosen_s.value_counts().to_dict() if "Chosen_s" in qc else "n/a")
    if "New_Pct_Assigned" in qc:
        print("Mean new assignment: %.1f%%" % qc.New_Pct_Assigned.mean())
    # build master matrix if we did the whole set
    if not want:
        mats = []
        for f in sorted(glob.glob(os.path.join(OUT, "*.txt"))):
            samp = os.path.basename(f).replace(".txt", "")
            d = pd.read_csv(f, sep="\t", comment="#")
            mats.append(d.iloc[:, [0, -1]].set_axis(["Gene", samp], axis=1).set_index("Gene"))
        master = pd.concat(mats, axis=1).reset_index()
        master.to_csv(os.path.join(ROOT, "counts", "master_counts_matrix.requant.csv"), index=False)
        print(f"\nWrote counts/master_counts_matrix.requant.csv {master.shape}")

if __name__ == "__main__":
    main()
