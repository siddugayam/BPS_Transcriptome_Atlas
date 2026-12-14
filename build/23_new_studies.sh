#!/bin/bash
# Download + align + count the 39 new BPS RNA-seq runs (2 studies), matching the
# existing pipeline (bowtie2 -> sorted BAM -> featureCounts with auto strandedness).
# Run from PROJECT ROOT.  Resumable (skips runs already counted).
cd "/media/beerus/DATA Dump/BPS_Dynamics" || exit 1
IDX=reference_genome/bowtie2_index/bp
GFF=/tmp/genes_requant.gff
[ -f "$GFF" ] || zcat reference_genome/genes.gff.gz > "$GFF"
mkdir -p raw_data/_new aligned_bam counts_new
RUNS=$(tail -n +2 /tmp/job1_runs.csv | awk -F, '{print $1}')
n=0; tot=$(echo "$RUNS" | wc -w)
for run in $RUNS; do
  n=$((n+1))
  out=counts_new/$run.txt
  [ -s "$out" ] && { echo "[$n/$tot] $run already counted"; continue; }
  ftp=$(grep "^$run," /tmp/job1_runs.csv | awk -F, '{print $3}')   # fastq_ftp col (R1;R2)
  r1=$(echo "$ftp" | cut -d';' -f1); r2=$(echo "$ftp" | cut -d';' -f2)
  f1=raw_data/_new/${run}_1.fastq.gz; f2=raw_data/_new/${run}_2.fastq.gz
  echo "[$n/$tot] $run downloading..."
  wget -q -c -O "$f1" "https://$r1" && wget -q -c -O "$f2" "https://$r2" || { echo "  DL FAIL $run"; continue; }
  bam=aligned_bam/$run.sorted.bam
  echo "  aligning (bowtie2)..."
  bowtie2 -x $IDX -1 "$f1" -2 "$f2" -p 14 2>raw_data/_new/$run.bt2.log \
    | samtools view -bS - | samtools sort -@4 -o "$bam" - && samtools index "$bam"
  # auto strand on a subsample
  sub=raw_data/_new/$run.sub.bam
  samtools view -b -s 42.05 "$bam" -o "$sub" 2>/dev/null; samtools index "$sub" 2>/dev/null
  best=0; bests=0
  for s in 0 1 2; do
    featureCounts -T 8 -p --countReadPairs -s $s -t gene -g locus_tag -a "$GFF" \
      -o /tmp/det_$run.$s.txt "$sub" >/dev/null 2>&1
    a=$(awk -F'\t' '$1=="Assigned"{print $2}' /tmp/det_$run.$s.txt.summary)
    [ "${a:-0}" -gt "$best" ] && { best=$a; bests=$s; }
  done
  echo "  strand -s$bests ; final count"
  featureCounts -T 14 -p --countReadPairs -s $bests -t gene -g locus_tag -a "$GFF" \
    -o "$out" "$bam" >/dev/null 2>&1
  rm -f "$f1" "$f2" "$sub" "$sub".bai /tmp/det_$run.*    # free disk; keep BAM + counts
  echo "  done $run"
done
echo "=== ALL NEW STUDIES PROCESSED ==="
