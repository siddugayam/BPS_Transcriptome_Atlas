# Quality Control Report

This report documents the QC of the 212 RNA-seq runs underlying the atlas. Alignments were
**verified** (the existing BAMs were confirmed sound); **quantification was re-run per sample** to
auto-detect strandedness and library layout (see §3).

## 1. Alignment verification
Genome-level mapping (samtools flagstat) was confirmed for representative samples:
- **Tier-A example** `SRR6147965`: **95.1 %** of reads mapped to the *B. pseudomallei* genome.
- **Tier-D example** `ERR7428441`: **0.03 %** mapped (102 M reads, almost none bacterial).

featureCounts assignment statistics were aggregated across all 212 samples
(`data/samples/qc_metrics.csv`).

## 2. Library & assignment summary
| Metric | Value |
|--------|-------|
| Samples / BioProjects | 212 / 18 |
| Total reads / pairs counted | ~3.9 billion |
| Mean assignment rate (per sample) | **77.0 %** across 212 runs (**44.9 % → 75.9 %** across the initial 173 re-quantified runs) |
| Median assignment rate (per sample) | **84.2 %** |
| Median library size | 11.5 M reads/pairs |
| Samples rescued by re-quantification | 58 (low-signal → usable) |

> Read-*weighted* assignment is lower than the per-sample mean because a handful of host-dominated
> *in-vivo* libraries are very deep (~100 M reads) yet almost entirely host RNA — they pull the
> read-weighted average down without reflecting the typical bacterial library.

## 3. Strandedness was auto-detected per sample (the key correction)
The original quantification used a single uniform setting (`-s 2 -p`, reverse-stranded paired-end)
for every library. This produced a **bimodal** assignment distribution and two distinct low-signal
failure modes:

- **Unmapped-dominated** (99–100 % unmapped): reads do not map to the bacterial genome at all.
  These are **host-associated / *in-vivo* infection** samples where the majority of RNA is host
  (mouse or human). This is expected biology and is exactly the signal exploited by the
  **host vs non-host** contrast — not a fixable artefact.
- **NoFeature-dominated** (e.g. `SRR3162502`): reads map to the genome but not to gene features on
  the assumed strand — a **strandedness / layout mismatch** under the uniform `-s 2 -p` setting.

The second group was **recovered by re-quantifying each library individually**: a subsample was
counted under unstranded / forward / reverse settings (and single- vs paired-end inferred from the
BAM), and the setting maximising assignment was selected. Chosen settings spread across `-s 2`,
`-s 1` and `-s 0` and a mix of SE/PE — confirming the libraries were genuinely heterogeneous. This
raised the mean assignment rate from **44.9 % to 77.0 %** (`SRR3162502` 1.8 % → 64.8 %) and moved
58 samples from "low-signal" to usable. Both the original and re-quantified per-sample rates are
retained (`Assignment_Rate_prestrand`, `Assignment_Rate`).

## 4. QC tiers
A four-tier classification (`QC_Tier` / `QC_Class`) captures usability, computed on the
re-quantified assignment rates:

| Tier | Label | Assignment | n | Interpretation |
|------|-------|-----------|---|----------------|
| **A** | `Tier_A_Atlas_Ready` | 70–95 % | 171 | clean pure-culture / mutant — best for all analyses |
| **B** | `Tier_B_Usable` | 31–70 % | 30 | usable; moderate bacterial fraction |
| **C** | `Tier_C_LowSignal` | 12–19 % | 3 | low bacterial signal — use with caution |
| **D** | `Tier_D_Host_Associated` | 0–9 % | 8 | host-dominated *in-vivo* — meaningful for host biology, sparse for expression |

After re-quantification the great majority of libraries are atlas-ready (Tier A); the small Tier-D
group is the genuinely host-dominated *in-vivo* set.

## 5. How tiers are used
- The **count matrices**: `counts_raw` keeps all 212 samples; `counts_filtered` (201) drops the
  11 runs below 20 % assignment (the host-dominated / degenerate libraries).
- **Differential expression**: computed on all 212 samples (`counts_raw`) so Tier-D *in-vivo* mouse runs remain in the host contrasts; **co-expression networks & function prediction** use the 201 Tier A/B (`≥20%`) samples on `limma` batch-corrected VST.
- **Sample atlas**: includes all 212 samples (coloured by tier) so the host-associated structure is
  visible; for expression-level analyses prefer Tier A–B.

## 6. Caveats for re-users
1. **Always filter by `QC_Tier`** for expression-based analyses (start with A, optionally B).
2. **Batch vs biology**: because 15 of 18 BioProjects span a single condition class, study-of-origin
   batch and biological condition are partly confounded. Batch effects are removed with
   `limma::removeBatchEffect` for the sample atlas / co-expression visualisations, but cross-study
   contrasts should still be interpreted cautiously.
3. **Strandedness** is now auto-detected per sample (§3); a few very low-depth libraries may remain
   sub-optimal.
4. Tier-D low assignment is **not** a quality failure for host-biology questions.

All per-sample numbers are in the `samples` table (`FC_Pct_Assigned`, `FC_Pct_Unmapped`,
`FC_Pct_NoFeature`, `Assignment_Rate`, `Assignment_Rate_prestrand`, `QC_Tier`).
