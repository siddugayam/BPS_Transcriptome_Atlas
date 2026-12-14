#!/bin/bash
# Download + align the 6 B. mallei (clonal pathogen sibling) RNA-seq runs to the
# BPS K96243 genome (they're ~99% identical, so reads map on the same gene coords),
# enabling a direct pathogen-vs-pathogen expression comparison. Run from PROJECT ROOT.
cd "/media/beerus/DATA Dump/BPS_Dynamics" || exit 1
IDX=reference_genome/bowtie2_index/bp
GFF=/tmp/genes_requant.gff
[ -f "$GFF" ] || zcat reference_genome/genes.gff.gz > "$GFF"
mkdir -p raw_data/_bmallei counts_bmallei
RUNS=$(tail -n +2 /tmp/bmallei_runs.csv | awk -F, '{print $1}')
for run in $RUNS; do
  out=counts_bmallei/$run.txt
  [ -s "$out" ] && { echo "$run done"; continue; }
  ftp=$(grep "^$run," /tmp/bmallei_runs.csv | awk -F, '{print $2}')
  r1=$(echo "$ftp"|cut -d';' -f1); r2=$(echo "$ftp"|cut -d';' -f2)
  f1=raw_data/_bmallei/${run}_1.fastq.gz; f2=raw_data/_bmallei/${run}_2.fastq.gz
  echo "$run downloading..."; wget -q -c -O "$f1" "https://$r1" && wget -q -c -O "$f2" "https://$r2" || { echo "DL FAIL $run"; continue; }
  bam=aligned_bam/$run.sorted.bam
  bowtie2 -x $IDX -1 "$f1" -2 "$f2" -p 14 2>/dev/null | samtools view -bS - | samtools sort -@4 -o "$bam" - && samtools index "$bam"
  sub=raw_data/_bmallei/$run.sub.bam; samtools view -b -s 42.05 "$bam" -o "$sub" 2>/dev/null
  best=0; bests=0
  for s in 0 1 2; do
    featureCounts -T 8 -p --countReadPairs -s $s -t gene -g locus_tag -a "$GFF" -o /tmp/bm_$run.$s.txt "$sub" >/dev/null 2>&1
    a=$(awk -F'\t' '$1=="Assigned"{print $2}' /tmp/bm_$run.$s.txt.summary)
    [ "${a:-0}" -gt "$best" ] && { best=$a; bests=$s; }
  done
  featureCounts -T 14 -p --countReadPairs -s $bests -t gene -g locus_tag -a "$GFF" -o "$out" "$bam" >/dev/null 2>&1
  rm -f "$f1" "$f2" "$sub" /tmp/bm_$run.*; echo "done $run -s$bests"
done
echo "BMALLEI DONE"
python3 - <<'PY'
import glob,os,sqlite3,pandas as pd
mats=[]
for f in sorted(glob.glob("counts_bmallei/*.txt")):
    if f.endswith(".summary"): continue
    run=os.path.basename(f).replace(".txt",""); d=pd.read_csv(f,sep="\t",comment="#")
    mats.append(d.iloc[:,[0,-1]].set_axis(["Gene",run],axis=1).set_index("Gene"))
bm=pd.concat(mats,axis=1)
# TPM (CPM-like) per sample for comparability
tpm=bm.divide(bm.sum(0),axis=1)*1e6
out=pd.DataFrame({"Gene":bm.index,"Bmallei_mean_CPM":tpm.mean(1).values})
PKG="BPS_Transcriptome_Atlas"; out.to_csv(f"{PKG}/data/expression/bmallei_expression.csv",index=False)
con=sqlite3.connect(f"{PKG}/database/bps_transcriptome.db")
out.to_sql("bmallei_expression",con,if_exists="replace",index=False)
con.execute("CREATE INDEX IF NOT EXISTS ix_bm ON bmallei_expression(Gene)")
con.commit();con.close()
print("bmallei_expression:",len(out),"genes from",bm.shape[1],"runs")
PY
