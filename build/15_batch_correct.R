#!/usr/bin/env Rscript
# 15_batch_correct.R — remove study-of-origin batch effects from the VST matrix
# (limma::removeBatchEffect), preserving biological condition via the design.
# Run from PROJECT ROOT after DESeq has produced the (re-quantified) VST.
#   Rscript BPS_Transcriptome_Atlas/build/15_batch_correct.R
suppressMessages(library(limma))

vst <- read.csv("counts/deseq2_vst_counts.csv", row.names = 1, check.names = FALSE)
meta <- read.csv("metadata/final_master_metadata.csv")
rownames(meta) <- meta$Sample_ID

samples <- intersect(colnames(vst), meta$Sample_ID)
vst <- as.matrix(vst[, samples])
meta <- meta[samples, ]

batch <- factor(meta$study_accession)
cond  <- factor(meta$Study_Class)
cat("Samples:", length(samples), "| batches (studies):", nlevels(batch),
    "| conditions:", nlevels(cond), "\n")

# preserve biological condition while removing batch (only if condition varies)
design <- if (nlevels(cond) > 1) model.matrix(~cond) else matrix(1, ncol(vst), 1)
corrected <- removeBatchEffect(vst, batch = batch, design = design)

out <- as.data.frame(corrected)
out <- cbind(Gene = rownames(out), out)
write.csv(out, "counts/vst_batch_corrected.csv", row.names = FALSE)
cat("Wrote counts/vst_batch_corrected.csv  (", nrow(out), "genes x", ncol(out) - 1, "samples )\n")
