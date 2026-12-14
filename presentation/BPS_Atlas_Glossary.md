---
title: "BPS Transcriptome Atlas — Plain-English Glossary"
subtitle: "A quick reference for clinical collaborators"
---

This glossary explains, in everyday language, the terms used in the BPS Transcriptome Atlas and its slide deck. You do not need any bioinformatics background. Each entry says what the term means and, where useful, **why it matters** for interpreting the Atlas. "BPS" throughout means *Burkholderia pseudomallei*, the bacterium that causes melioidosis.

---

## The basics

**Gene** — A stretch of DNA that carries the instructions for one product (usually a protein). BPS has about 6,425 genes.

**Genome** — The complete set of an organism's DNA: every gene it could ever use. It is essentially fixed and the same in every cell.

**Transcriptome** — The set of genes that are switched *on* at a given moment. Unlike the genome, it changes with the situation (inside the host, under antibiotic stress, in a biofilm).
*Why it matters:* the genes a pathogen actually uses during infection are the ones most worth targeting with drugs.

**RNA / mRNA** — The working copy a cell makes when it "reads" a gene. Measuring RNA tells us which genes are active and how strongly.

**RNA-sequencing (RNA-seq)** — The laboratory technology that counts the RNA copies of every gene in a sample, giving a snapshot of gene activity.

**Sample** — One RNA-seq measurement from one biological specimen (e.g. bacteria grown in a particular condition). The Atlas contains 212 samples.

**Study (BioProject)** — A group of samples from one research project. The Atlas pools 18 independent studies.

---

## Measuring gene activity

**Expression** — How active a gene is, i.e. how many RNA copies were counted. "Highly expressed" means the gene is strongly switched on.

**TPM / CPM** — Standard units for expression (Transcripts Per Million / Counts Per Million). They adjust the raw counts so samples can be compared fairly.
*Why it matters:* they let you compare a gene's activity across samples of different sizes.

**Read** — A single short piece of sequence produced by the machine. Millions of reads per sample are matched back to genes to count expression.

**Assignment rate** — The percentage of a sample's reads that could be confidently matched to BPS genes. Higher is better.
*Why it matters:* a low rate means most of the data is unusable or is host (not bacterial) RNA — see QC tier.

---

## Comparing conditions

**Differential expression (DE)** — The comparison that finds genes which are more (or less) active in one condition versus another (for example, inside the host vs. in culture).

**Fold-change / log2 fold-change (log2FC)** — How much a gene's activity changes between two conditions. It is given on a log2 scale: +1 = doubled, +2 = four times higher, −1 = halved. So a log2FC of +5 means roughly a 32-fold increase.
*Why it matters:* a large positive value inside the host flags a gene the bacterium ramps up during infection.

**p-value / adjusted p-value (padj, FDR)** — A measure of how likely a result is just chance. Lower is stronger. "Adjusted" or "FDR" values correct for the fact that thousands of genes are tested at once; padj < 0.05 is the usual cut-off for "significant".
*Why it matters:* it separates trustworthy differences from statistical noise.

**Contrast** — The specific two-way comparison being made (e.g. "host vs. non-host"). Differential-expression and pathway results are always tied to a contrast.

---

## Grouping genes into biology

**Pathway** — A set of genes that work together to carry out a biological process (e.g. building the cell wall, or a secretion system).

**GO / KEGG** — Two standard catalogues that label genes by their function (Gene Ontology) or the pathways they belong to (KEGG). They let us summarise long gene lists as biological themes.

**Enrichment (ORA)** — Asks whether a pathway shows up among your genes of interest more than expected by chance. "Over-Representation Analysis" is the simplest form.

**GSEA (Gene Set Enrichment Analysis)** — A more sensitive method that asks whether a whole pathway is coordinately shifted up or down between two conditions, without needing a hard cut-off.
*Why it matters:* it reveals programmes (like a virulence system) turning on together, which single-gene views can miss.

**NES (Normalised Enrichment Score)** — The GSEA score for a pathway. Positive = the pathway is turned up in that condition; negative = turned down. Larger size = stronger.

**Module / cluster** — Groups of genes that behave similarly across many samples, suggesting they are controlled together or share a job.

---

## Data quality and processing

**Pipeline** — The automated sequence of steps that turns raw sequencing files into the finished Atlas.

**Quantification** — Counting how many reads belong to each gene. Doing this consistently for every sample is what makes studies comparable.

**Strandedness / library type** — Technical settings of how a sample was sequenced. Using the wrong setting throws away most of the data; the Atlas auto-detects the correct one per sample.

**Batch effect** — A technical difference caused by the lab, machine or day, rather than by biology.

**Batch correction** — A statistical step that removes batch effects so real biological differences stand out.
*Why it matters:* without it, you can mistake "which lab sequenced this" for a genuine finding.

**QC tier (A / B / C / D)** — A simple quality grade for each sample based on how much usable bacterial data it has. A is best; D samples are mostly host RNA (expected for in-host samples) and are labelled, not hidden.

---

## Targets, drugs and resistance

**Drug target** — A bacterial protein that a drug could block to harm or kill the bacterium.

**Target Scorecard / Target Priority (0–100)** — The Atlas's ranking of every gene as a candidate drug target, combining several independent clues (host induction, network importance, virulence, conservation, druggability, 3D structure, surface accessibility).
*Why it matters:* it turns 6,425 genes into a short, evidence-backed shortlist.

**Virulence factor** — A gene/protein that helps the bacterium cause disease (e.g. invade cells, evade the immune system).

**Secretion system (T3SS, T6SS)** — Molecular "syringes" the bacterium uses to inject toxins into host or competitor cells. Type III and Type VI secretion systems are prominent BPS virulence machines.
*Why it matters:* they are strongly switched on in the host and are attractive drug targets.

**Antimicrobial resistance (AMR)** — The ability of the bacterium to withstand antibiotics.

**CARD** — The Comprehensive Antibiotic Resistance Database, a standard catalogue of resistance genes; the Atlas maps 104 of them onto BPS.

**Essentiality** — Whether a gene is required for the bacterium to survive. Essential genes make good drug targets. *Note:* in this Atlas essentiality is **predicted**, not experimentally proven.

**Druggability** — How amenable a target is to being blocked by a small-molecule drug (e.g. it belongs to a protein family drugs are known to hit).

---

## Structures and genomics

**Protein structure** — The 3D shape of a protein, which determines how a drug can bind it.

**AlphaFold** — An artificial-intelligence tool that predicts a protein's 3D structure from its sequence. The Atlas shows these models with likely binding pockets.

**PDB** — The Protein Data Bank, the public archive of experimentally determined 3D structures.

**Operon** — A run of neighbouring genes switched on together as a single unit; members often share a function.

**Comparative genomics** — Comparing BPS with related species. Comparing it to the harmless cousin *B. thailandensis* highlights genes likely responsible for disease.

**Ortholog** — The equivalent gene in another species. Used to judge how conserved (and how disease-specific) a gene is.

**Variant** — A difference in DNA sequence seen across samples/strains. The Atlas reports RNA-based variants, which are useful leads but need laboratory confirmation.

**Genomic island** — A block of genes that appears to have been acquired as a unit (often carrying virulence or resistance traits).

---

## Using the Atlas

**Locus tag** — The permanent ID of a gene (e.g. `BPS_RS26365`). Every gene has one even if it has no common name.

**Gene symbol** — The short common name of a gene (e.g. `sctN`), when one exists. The Atlas lets you search by symbol.

**Web app** — The point-and-click website that presents the Atlas; the main way in for clinicians.

**API** — A way for software to query the Atlas directly; useful for a bioinformatician on the team.

**FTS / search** — Full-text search: type a gene name, product, or keyword to find matching entries.

---

*Full technical methods are in the Atlas `docs/` folder (METHODS, QC_REPORT, DATA_DICTIONARY). This glossary accompanies the clinician slide deck and user manual.*
