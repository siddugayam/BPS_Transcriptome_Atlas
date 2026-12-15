#!/usr/bin/env python3
"""portal_content.py — Mathematical formulas (F1-F18), KaTeX hover glossary,
and contextual section guides for the BPS Transcriptome Atlas (v1.4.0) static
web server."""

FORMULA_CARDS = [
    {
        "id": "F1",
        "cat": "Transcriptome Quantification",
        "title": "Library-Size & Transcript-Length Normalization (CPM & TPM)",
        "latex": r"\text{TPM}_{g,s} = \frac{c_{g,s} / L_g}{\sum_{j=1}^{G} (c_{j,s} / L_j)} \times 10^6, \qquad \text{CPM}_{g,s} = \frac{c_{g,s}}{\sum_{j=1}^{G} c_{j,s}} \times 10^6",
        "desc": "Normalizes raw featureCounts gene counts across all 212 B. pseudomallei RNA-seq libraries (auto-stranded per library, raising mean read assignment from 44.9% to 77.0%). Within each sample, TPM sums to 10^6 and enables direct cross-condition expression comparisons.",
        "vars": [
            [r"c_{g,s}", "Integer read or fragment count assigned to K96243 locus g in sample s"],
            [r"L_g", "Effective feature length of locus g (kb) from K96243 RefSeq GFF"],
            [r"G = 6{,}375", "Total quantified B. pseudomallei K96243 coding and non-coding loci"],
        ],
        "cite": ["Wagner et al., Theory Biosci. 2012", "https://pubmed.ncbi.nlm.nih.gov/22872506/"],
    },
    {
        "id": "F2",
        "cat": "Differential Expression",
        "title": "DESeq2 Negative-Binomial GLM & Benjamini-Hochberg FDR (6 Contrasts)",
        "latex": r"c_{g,s} \sim \text{NB}\!\left(\mu_{g,s},\, \alpha_g\right), \qquad \log_2 \mu_{g,s} = \log_2 \eta_s + \beta_{g,0} + \beta_{g,1} x_s",
        "desc": "Models raw integer counts across 6 contrasts (host_vs_nonhost, mouse_vs_pure, host_vs_pure, stress_vs_pure, biofilm_vs_pure, mouse_vs_human; 38,250 gene-contrast tests), retaining low-bacterial-fraction in-vivo mouse infection samples via size-factor scaling. Significant DEGs require |log2FC| > 1 and BH-adjusted padj < 0.05.",
        "vars": [
            [r"\eta_s", "Median-of-ratios library size factor for sample s"],
            [r"\alpha_g", "Empirical-Bayes shrunken gene-wise dispersion parameter"],
            [r"\beta_{g,1}", "Condition log2 fold-change (Wald test Z = beta / SE, BH-adjusted padj)"],
        ],
        "cite": ["Love, Huber & Anders, Genome Biol. 2014", "https://pubmed.ncbi.nlm.nih.gov/25516281/"],
    },
    {
        "id": "F3",
        "cat": "Batch Deconfounding",
        "title": "Variance-Stabilizing Transform (VST) & limma Study-Batch Removal",
        "latex": r"Y_{g,s}^{\text{clean}} = \text{VST}(c_{g,s}) - \hat{\Gamma}_g B_s, \qquad \text{preserving } X_s \hat{\mathbf{B}}_g",
        "desc": "Stabilizes mean-variance dependence across dynamic ranges and removes BioProject-of-origin technical batch effects across 18 studies while preserving biological condition differences (Study_Class) for UMAP projections and Spearman co-expression.",
        "vars": [
            [r"\text{VST}(c_{g,s})", "Asymptotic log2-scale variance-stabilized expression value"],
            [r"B_s", "Study-accession batch indicator matrix across 18 SRA/ENA BioProjects"],
            [r"X_s", "Protected biological condition design matrix (6 Study_Class states)"],
        ],
        "cite": ["Ritchie et al., Nucleic Acids Res. 2015", "https://pubmed.ncbi.nlm.nih.gov/25605792/"],
    },
    {
        "id": "F4",
        "cat": "Manifold Atlases",
        "title": "Sample & Gene UMAP Projections + Silhouette K-Means Partitioning",
        "latex": r"\mathcal{L}_{\text{UMAP}} = \sum_{i \neq j} \left[ p_{ij} \log\!\left(\frac{p_{ij}}{q_{ij}}\right) + (1 - p_{ij}) \log\!\left(\frac{1 - p_{ij}}{1 - q_{ij}}\right) \right]",
        "desc": "Projects 212 transcriptomes (top 2,000 HVGs -> 50-PC SVD -> 2D UMAP, k=8 clusters, silhouette 0.38) and 3,000 variable genes (precomputed correlation distance 1 - |r| -> 2D UMAP, k=12 functional clusters GC1-GC12).",
        "vars": [
            [r"p_{ij}", "Fuzzy simplicial local neighborhood affinity in high-dimensional VST space"],
            [r"q_{ij}", "Low-dimensional 2D embedding similarity (1 + a ||z_i - z_j||^{2b})^{-1}"],
            [r"\text{GC1..GC12}", "12 co-regulated gene clusters annotated by KEGG/GO over-representation"],
        ],
        "cite": ["McInnes, Healy & Melville, J. Open Source Softw. 2018", "https://doi.org/10.21105/joss.00861"],
    },
    {
        "id": "F5",
        "cat": "Network Biology",
        "title": "Spearman Rank Co-Expression & TF Regulatory Network Wiring",
        "latex": r"\rho(g_a, g_b) = \frac{\sum_{s \in \mathcal{S}_{AB}} (R_{a,s} - \bar{R}_a)(R_{b,s} - \bar{R}_b)}{\sqrt{\sum_{s \in \mathcal{S}_{AB}} (R_{a,s} - \bar{R}_a)^2 \sum_{s \in \mathcal{S}_{AB}} (R_{b,s} - \bar{R}_b)^2}}, \qquad |\rho| \ge 0.85 \implies (g_a, g_b) \in E_{\text{coexpr}}",
        "desc": "Constructs the 13,813-edge co-expression backbone via tie-adjusted average-rank correlation across n = 201 Tier A/B samples (top 2,000 HVGs), complemented by 15,963 transcription-factor regulatory edges (|r| >= 0.75, p < 0.001) and 2,052 STRING (taxon 272560) physical/functional PPI edges.",
        "vars": [
            [r"\mathcal{S}_{AB}", "201 QC Tier A and Tier B runs (>= 20% bacterial gene assignment)"],
            [r"R_{a,s}", "Tie-adjusted average rank of batch-corrected VST expression for gene a in sample s"],
            [r"C_D(g)", "Normalized degree centrality identifying core adaptive hub bottlenecks"],
        ],
        "cite": ["Langfelder & Horvath, BMC Bioinformatics 2008", "https://pubmed.ncbi.nlm.nih.gov/19114008/"],
    },
    {
        "id": "F6",
        "cat": "Dark-Matter Annotation",
        "title": "Guilt-by-Association Function Prediction for Uncharacterized Loci",
        "latex": r"\text{Conf}(g, \mathcal{T}) = \frac{\sum_{u \in \mathcal{N}_{0.6}(g)} |\rho(g, u)| \cdot \mathbb{I}(u \in \mathcal{T})}{\sum_{u \in \mathcal{N}_{0.6}(g)} |\rho(g, u)|} \cdot \max_{u \in \mathcal{N}_{0.6}(g)} |\rho(g, u)|",
        "desc": "Assigns putative KEGG pathways, GO biological processes, and product themes to 1,456 uncharacterized/hypothetical K96243 proteins from annotated co-expression neighbors at |r| >= 0.60. Computational functional hypotheses require wet-lab genetic or biochemical confirmation.",
        "vars": [
            [r"\mathcal{N}_{0.6}(g)", "Annotated K96243 neighbors correlated with locus g at |r| >= 0.60"],
            [r"\mathcal{T}", "Candidate KEGG pathway, GO process, or curated functional theme"],
        ],
        "cite": ["Oliver, Nature 2000", "https://pubmed.ncbi.nlm.nih.gov/10949293/"],
    },
    {
        "id": "F7",
        "cat": "Pathway Activity",
        "title": "Rank-Permutation GSEA, Single-Sample ssGSEA & 6 Adaptive-State Axes",
        "latex": r"\Delta_k(\mathcal{S}) = \sum_{j \le k, g_j \in \mathcal{S}} \frac{|r_j|^p}{N_R} - \sum_{j \le k, g_j \notin \mathcal{S}} \frac{1}{G - |\mathcal{S}|}, \quad \text{ES}(\mathcal{S}) = \Delta_{k^\star}(\mathcal{S})\;\;(k^\star = \arg\max_k |\Delta_k|), \quad \text{NES} = \frac{\text{ES}}{\mathbb{E}\!\left[|\text{ES}_{\text{perm}}^{\text{same-sign}}|\right]}",
        "desc": "Evaluates 2,904 contrast-pathway pairs via 10,000 rank permutations (GO, KEGG, Modules, Custom sets), 714 per-condition ssGSEA activity profiles, and 6 per-sample adaptive-state VST axes (Transport, Secretion, Stress, Membrane, Motility, Regulation).",
        "vars": [
            [r"r_j", "Signed DESeq2 rank metric (log2FC) of gene j in contrast c"],
            [r"\mathcal{S}", "Pathway or co-expression module gene set; leading edge drives peak ES"],
            [r"A_{a,s}", "Mean VST score of sample s along adaptive functional axis a"],
        ],
        "cite": ["Subramanian et al., PNAS 2005", "https://pubmed.ncbi.nlm.nih.gov/16199517/"],
    },
    {
        "id": "F8",
        "cat": "Client-Side Enrichment",
        "title": "Exact One-Sided Hypergeometric Over-Representation Analysis (ORA)",
        "latex": r"p_{\text{ORA}}(X \ge k) = \sum_{i=k}^{\min(n, M)} \frac{\binom{M}{i} \binom{N - M}{n - i}}{\binom{N}{n}}, \qquad \text{FDR}_m = \min_{j \ge m} \!\left(1,\, \frac{p_{(j)} \cdot K}{j}\right)",
        "desc": "Executed live in browser memory on any user-pasted or file-dropped gene signature against curated K96243 GMT gene sets (in-host programme, PMC3950516 essentiality, CARD AMR, VFDB virulence, T3SS/T6SS, co-expression modules, UMAP gene clusters, and KEGG pathways).",
        "vars": [
            [r"N = 6{,}425", "Total K96243 reference genome background loci"],
            [r"M,\, n,\, k", "Gene-set size M, user query signature size n, and observed intersection k"],
            [r"K", "Total tested gene sets controlled by Benjamini-Hochberg FDR"],
        ],
        "cite": ["Benjamini & Hochberg, J. R. Stat. Soc. B 1995", "https://doi.org/10.1111/j.2517-6161.1995.tb02031.x"],
    },
    {
        "id": "F9",
        "cat": "Comparative Genomics",
        "title": "Operon Architecture, Genomic Islands & B. thailandensis / B. mallei Orthology",
        "latex": r"\Delta\text{GC}_g = \text{GC}_g - \overline{\text{GC}}_{\text{K96243}} \;(\approx 68.1\%), \qquad \text{PathCand}_g = \mathbb{I}(g \in \text{Bm}) \cdot \mathbb{I}(g \notin \text{Bt})",
        "desc": "Groups 6,425 genes into 4,250 co-directional operons (intergenic gap <= 50 bp) and 145 horizontally acquired genomic islands (contiguous blocks absent in avirulent B. thailandensis). Pathogenicity candidates are conserved in virulent B. mallei while absent in B. thailandensis.",
        "vars": [
            [r"\text{Operon}", "Same-strand contiguous K96243 genes with intergenic spacing <= 50 bp"],
            [r"\text{Bt},\, \text{Bm}", "Reciprocal blastp ortholog presence in B. thailandensis E264 and B. mallei ATCC 23344"],
        ],
        "cite": ["Holden et al., PNAS 2004 (K96243 Genome)", "https://pubmed.ncbi.nlm.nih.gov/15377794/"],
    },
    {
        "id": "F10",
        "cat": "Target Prioritization",
        "title": "Integrated Multi-Evidence Target Scorecard (Additive 9-Term Priority)",
        "latex": r"S_{\text{target}}(g) = \max\!\left(0,\; 25\tilde{L}_{\text{host}} + 20\tilde{C}_D + 15\,\mathbb{I}_{\text{vir}} + 15\tilde{B}_{\text{cons}} + 10\,\mathbb{I}_{\text{fam}} + 8\,\mathbb{I}_{\text{3D}} + 7\,\mathbb{I}_{\text{acc}} + 10\,\mathbb{I}_{\text{ess}} - 10\,\mathbb{I}_{\text{AMR}}\right)",
        "desc": "Combines normalized positive in-host transcriptional induction (host_log2FC), co-expression centrality, VFDB virulence, cross-pathogen conservation breadth (0–4 reference species; Broad_Spectrum >= 3/4), validated druggable family (301 loci), PDB/UniProt 3D coverage, surface/membrane accessibility, and experimental K96243 essentiality (+10, Moule et al. 2014 PMC3950516), minus intrinsic CARD AMR penalty (-10; positive weights sum to 110).",
        "vars": [
            [r"\mathbb{I}_{\text{ess}}", "1 if experimentally essential in B. pseudomallei K96243 TraDIS screen (501 mapped loci)"],
            [r"\mathbb{I}_{\text{AMR}}", "1 if CARD antimicrobial-resistance efflux or enzymatic determinant (104 loci)"],
            [r"\text{Tier}", "Top (> 65.0), Strong (45.1–65.0), Moderate (25.1–45.0), or Low (<= 25.0)"],
        ],
        "cite": ["Moule et al., mBio 2014 (PMC3950516)", "https://pubmed.ncbi.nlm.nih.gov/24570371/"],
    },
    {
        "id": "F11",
        "cat": "3D Structural Confidence",
        "title": "AlphaFold v6 Per-Residue pLDDT & PAE Rigid-Domain Partitioning",
        "latex": r"\overline{\text{pLDDT}} = \frac{1}{L} \sum_{i=1}^{L} \text{pLDDT}_i, \qquad \text{PAE}(i, j) = \mathbb{E}\!\left[\|\mathbf{x}_i^{\text{true}} - \mathbf{x}_i^{\text{pred}}\| \;\middle|\; \text{aligned on } j\right]",
        "desc": "Evaluates local atomic confidence (pLDDT >= 90 very high, 70–90 confident backbone, < 50 disordered) and inter-residue Predicted Aligned Error (PAE in A) to partition multi-domain secretion ATPases and membrane gates into rigid docking domains.",
        "vars": [
            [r"L", "Canonical K96243 protein length in amino-acid residues"],
            [r"\text{PAE}(i,j)", "Expected positional error (A) at residue i when frame-aligned on residue j"],
        ],
        "cite": ["Jumper et al., Nature 2021", "https://pubmed.ncbi.nlm.nih.gov/34265844/"],
    },
    {
        "id": "F12",
        "cat": "Structural Homology",
        "title": "Foldseek 3Di + Amino-Acid Structural Alignment & Off-Target Screening",
        "latex": r"S_{\text{Foldseek}}(q, t) = \sum_{(i,j) \in \mathcal{A}} \left[ M_{\text{3Di}}(s_i^q, s_j^t) + w_{\text{AA}} M_{\text{BLOSUM}}(a_i^q, a_j^t) \right] - G_{\text{gap}}",
        "desc": "Aligns AlphaFold tertiary structures across PDB100, CATH50, and AFDB-SwissProt (853 hits) using local 3D interaction (3Di) structural alphabet tokens to resolve unannotated virulence folds (such as BsaT chaperone geometry) and human structural homologs.",
        "vars": [
            [r"s_i^q \in \Sigma_{20}^{\text{3Di}}", "Discretized 20-state 3Di tertiary interaction descriptor at residue i"],
            [r"P_{\text{hom}}", "Posterior homologous-fold probability estimated from E-value distribution"],
        ],
        "cite": ["van Kempen et al., Nat. Biotechnol. 2024", "https://pubmed.ncbi.nlm.nih.gov/37156916/"],
    },
    {
        "id": "F13",
        "cat": "Pocket Druggability",
        "title": "Schrödinger SiteMap Binding-Pocket Druggability (SiteScore & Dscore)",
        "latex": r"\text{Dscore} = 0.094 \sqrt{n_{\text{pts}}} + 0.60\, e_{\text{encl}} - 0.324\, p_{\text{philic}}",
        "desc": "Physics-based cavity scoring over OPLS4-prepared 3D structures (18 pockets across 6 flagship targets). Dscore penalizes excessive polarity more strongly than SiteScore; Dscore >= 0.98 indicates a small-molecule druggable pocket (SctN Dscore = 1.175, TssH = 1.040, TssL = 1.003).",
        "vars": [
            [r"n_{\text{pts}}", "Capped count of favorable van der Waals grid site points (max 100)"],
            [r"e_{\text{encl}}", "Pocket enclosure fraction measuring 3D burial"],
            [r"p_{\text{philic}}", "Relative hydrophilic character penalty preventing bare-ion false positives"],
        ],
        "cite": ["Halgren, J. Chem. Inf. Model. 2009", "https://pubmed.ncbi.nlm.nih.gov/19434826/"],
    },
    {
        "id": "F14",
        "cat": "Molecular Docking",
        "title": "Schrödinger Glide SP Empirical Pose Scoring (Docking Score & Emodel)",
        "latex": r"\Delta G_{\text{GlideSP}} = a \cdot E_{\text{vdW}} + b \cdot E_{\text{Coul}} + E_{\text{lipo}} + E_{\text{Hbond}} + E_{\text{metal}} + E_{\text{rotb}} + E_{\text{site}} + \Delta E_{\text{Epik}}",
        "desc": "Scores 3D ligand conformers (Epik pH 7.0 +/- 2.0, OPLS4) inside 28 A receptor grid boxes across virulence ATPases (SctN, BsaS, TssH) and PenA (3W4P). Docking scores rank putative pose complementarity and do not equate to experimental dissociation constants (Kd/Ki).",
        "vars": [
            [r"E_{\text{lipo}},\, E_{\text{Hbond}}", "Hydrophobic enclosure and directional hydrogen-bond reward terms (kcal/mol)"],
            [r"\Delta E_{\text{Epik}}", "State penalty for higher-energy tautomer or ionization states at pH 7.0"],
        ],
        "cite": ["Friesner et al., J. Med. Chem. 2004", "https://pubmed.ncbi.nlm.nih.gov/15027865/"],
    },
    {
        "id": "F15",
        "cat": "Continuum Solvation",
        "title": "Prime MM-GBSA Implicit-Solvent Binding Free Energy",
        "latex": r"\Delta G_{\text{bind}}^{\text{MM-GBSA}} = E_{\text{complex}}^{\text{OPLS4+VSGB}} - \left(E_{\text{receptor}}^{\text{OPLS4+VSGB}} + E_{\text{ligand}}^{\text{OPLS4+VSGB}}\right)",
        "desc": "Rescores Glide SP poses using OPLS4 molecular mechanics + VSGB 2.1 variable-dielectric generalized Born solvation, decomposing binding energy into Coulombic, lipophilic, van der Waals, polar solvation, and conformational ligand strain components across 115 complexes.",
        "vars": [
            [r"\text{VSGB 2.1}", "Variable-dielectric surface generalized Born continuum water + H-bond model"],
            [r"E_{\text{strain}}", "Internal energy penalty between bound and free minimized ligand conformer"],
        ],
        "cite": ["Li et al., Proteins 2011", "https://pubmed.ncbi.nlm.nih.gov/21905107/"],
    },
    {
        "id": "F16",
        "cat": "Off-Target Counter-Screen",
        "title": "Bacterial Target vs. Human Mitochondrial ATP5F1B Selectivity Window",
        "latex": r"\Delta\Delta G_{\text{sel}} = \Delta G_{\text{bind}}\!\left(\text{Human ATP5F1B}_{\text{P06576}}\right) - \Delta G_{\text{bind}}\!\left(\text{Bacterial Target}\right)",
        "desc": "Quantifies computational selectivity of secretion-ATPase and beta-lactamase ligands against conserved human mitochondrial F1-ATPase beta subunit (ATP5F1B, P06576, Walker A P-loop GGAGVGKT). Positive ddG >= +3.0 kcal/mol indicates predicted bacterial-selective preference, requiring biochemical ATPase counter-assays.",
        "vars": [
            [r"\Delta\Delta G_{\text{sel}} \ge +3.0", "Predicted bacterial-selective window over human ATP5F1B (kcal/mol)"],
            [r"\Delta\Delta G_{\text{sel}} < 0", "Predicted off-target human mitochondrial ATPase risk"],
        ],
        "cite": ["Walker et al., EMBO J. 1982 (P-loop Motif)", "https://pubmed.ncbi.nlm.nih.gov/6329717/"],
    },
    {
        "id": "F17",
        "cat": "Cheminformatics & QSAR",
        "title": "Scaffold-Split QSAR, Tukey HSD Tiering, MMPA & SALI Activity Cliffs",
        "latex": r"\text{SALI}(i, j) = \frac{|y_i - y_j|}{1 - T(\mathbf{f}_i, \mathbf{f}_j) + \epsilon}, \qquad R_{\text{test}}^2 = 1 - \frac{\sum_{i \in \mathcal{D}_{\text{scaf}}} (y_i - \hat{y}_i)^2}{\sum_{i \in \mathcal{D}_{\text{scaf}}} (y_i - \bar{y})^2}",
        "desc": "Models all 183 unique ChEMBL B. pseudomallei compounds across 4 endpoints (pKi_CanB, pKi_CanG, pActivity_Mip, molar pMIC_WholeCell) under Bemis-Murcko scaffold splitting with Tukey HSD alpha=0.05 model tiering, 262 Hussain-Rea MMPA transformations, and 673 SALI activity cliffs.",
        "vars": [
            [r"y_i", "Experimental potency (-log10 M: pKi, pIC50, or molar whole-cell pMIC)"],
            [r"T(\mathbf{f}_i, \mathbf{f}_j)", "Morgan ECFP4 (2,048-bit, radius 2) Tanimoto structural similarity"],
            [r"\epsilon = 10^{-3}", "Smoothing constant preventing division singularity for stereoisomers"],
        ],
        "cite": ["Guha & Van Drie, J. Chem. Inf. Model. 2008", "https://pubmed.ncbi.nlm.nih.gov/18303878/"],
    },
    {
        "id": "F18",
        "cat": "Translational Pharmacology",
        "title": "Neuro-Melioidosis Pfizer CNS MPO & Gram-Negative eNTRY Accumulation",
        "latex": r"\text{CNS MPO} = \sum_{k=1}^{6} T_k(x_k) \in [0, 6], \qquad \text{eNTRY} = \mathbb{I}(\text{NH}_3^+ \text{ at pH 7.4}) \cdot \mathbb{I}(\text{RotB} \le 5) \cdot \mathbb{I}(\text{Glob} \le 0.25)",
        "desc": "Evaluates 29 clinical antibiotics and probes for blood-brain barrier penetration in neurological melioidosis (CNS MPO >= 4.0 desirable; Sulfamethoxazole = 5.23, Trimethoprim = 4.98) alongside Hergenrother Gram-negative outer-membrane porin permeation criteria.",
        "vars": [
            [r"x_1..x_6", "cLogP, cLogD7.4, MW, TPSA, HBD, and most basic pKa monotonic desirability functions"],
            [r"\text{NH}_3^+", "Ionizable non-sterically-encumbered primary amine enhancing Omp porin uptake"],
        ],
        "cite": ["Wager et al., ACS Chem. Neurosci. 2010; Richter et al., Nature 2017", "https://pubmed.ncbi.nlm.nih.gov/28489819/"],
    },
]


TERM_GLOSSARY = {
    "kpi_samples": {
        "cat": "Transcriptome Cohort",
        "title": "212 B. pseudomallei RNA-seq Runs (18 BioProjects)",
        "desc": "Harmonized SRA/ENA libraries aligned to K96243 and re-quantified with auto-detected strandedness across pure culture (45), stress (82), mutant panels (56), biofilm (19), in-vivo mouse infection (6), and ex-vivo human serum (4).",
        "latex": r"N_{\text{runs}} = 212,\quad \overline{\text{Assigned}} = 77.0\%",
        "thresh": "QC Tiers: A (atlas-ready) · B (usable) · C (low-signal) · D (host-associated dual RNA-seq)",
        "cite": ["Holden et al., PNAS 2004", "https://pubmed.ncbi.nlm.nih.gov/15377794/"],
    },
    "kpi_genes": {
        "cat": "Reference Genome",
        "title": "6,425 Annotated K96243 Loci (Chr 1 & Chr 2)",
        "desc": "Complete RefSeq locus catalogue (BPS_RS*) mapped to legacy Sanger tags (BPSL*/BPSS*), UniProtKB, GO, KEGG, Pfam/InterPro, operons (4,250), and genomic islands (145); 6,375 loci quantified across raw/CPM/TPM/VST matrices.",
        "latex": r"G_{\text{annot}} = 6{,}425,\quad G_{\text{quant}} = 6{,}375",
        "thresh": "Two circular chromosomes: Chr 1 (4.07 Mb, housekeeping) & Chr 2 (3.17 Mb, accessory/virulence)",
        "cite": ["RefSeq NC_006350.1 / NC_006351.1", "https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000011545.1/"],
    },
    "kpi_essential": {
        "cat": "Functional Genomics",
        "title": "Experimental K96243 Essentiality (PMC3950516)",
        "desc": "Transposon-directed insertion-site sequencing (TraDIS) essential loci in B. pseudomallei K96243 (Moule et al. 2014 Table S1): 501/505 mapped directly to BPS_RS* tags.",
        "latex": r"\Delta S_{\text{target}} = +10 \cdot \mathbb{I}(g \in \mathcal{E}_{\text{TraDIS}})",
        "thresh": "Reflects rich-medium laboratory viability; conditionally essential in-vivo virulence factors require host models",
        "cite": ["Moule et al., mBio 2014", "https://pubmed.ncbi.nlm.nih.gov/24570371/"],
    },
    "kpi_mmgbsa": {
        "cat": "3D Structure & Selectivity",
        "title": "115 Prime MM-GBSA Receptor-Ligand Selectivity Evaluations",
        "desc": "23 prepared antibacterial drugs and probes docked with Glide SP and rescored via Prime MM-GBSA across bacterial targets (SctN, BsaS, TssH, PenA) and human mitochondrial F1-ATPase counter-screen (ATP5F1B, P06576).",
        "latex": r"\Delta\Delta G_{\text{sel}} = \Delta G_{\text{ATP5F1B}} - \Delta G_{\text{bacterial}}",
        "thresh": "ddG >= +3.0 kcal/mol = predicted bacterial preference; < 0 = predicted human off-target risk",
        "cite": ["Li et al., Proteins 2011", "https://pubmed.ncbi.nlm.nih.gov/21905107/"],
    },
    "kpi_qsar": {
        "cat": "Cheminformatics",
        "title": "183 Curated ChEMBL Compounds & 847 Bioactivities",
        "desc": "578 whole-cell B. pseudomallei MIC records and 269 single-protein IC50/Ki/Kd records benchmarked under Bemis-Murcko scaffold splitting across 4 endpoints (pKi_CanB, pKi_CanG, pActivity_Mip, pMIC_WholeCell).",
        "latex": r"\text{SALI}(i,j) = \frac{|y_i - y_j|}{1 - T_{ij} + 10^{-3}}",
        "thresh": "Includes 40 QSAR benchmarks, Tukey HSD tiers, 673 SALI cliffs, and 262 Hussain-Rea MMPA pairs",
        "cite": ["ChEMBL Database (Taxon 272560)", "https://www.ebi.ac.uk/chembl/"],
    },
    "kpi_pdb": {
        "cat": "Experimental Structural Biology",
        "title": "333 RCSB PDB Structures Across 122 K96243 Genes",
        "desc": "X-ray, cryo-EM, and NMR structures of B. pseudomallei proteins, including co-crystal complexes PenA-taniborbactam (9JSE), OXA-57-meropenem (9HPW), and Omp38-ceftazidime (8JTO).",
        "latex": r"N_{\text{PDB}} = 333,\quad N_{\text{loci}} = 122",
        "thresh": "Complemented by AlphaFold DB v6 PAE domains, 317 InterPro/InterPro-N annotations, and 853 Foldseek hits",
        "cite": ["RCSB Protein Data Bank", "https://www.rcsb.org/"],
    },
    "kpi_clinical": {
        "cat": "Clinical Translation",
        "title": "23 ClinicalTrials.gov Studies, 23 openFDA SPL Labels & 32 Host-Directed Targets",
        "desc": "ClinicalTrials.gov v2 melioidosis, ARV-1801, and Burkholderia studies, 23 official US FDA SPL drug labels + FAERS safety profiles, 29 RDKit CNS MPO / eNTRY profiles, 32 Open Targets / HPA host immune modulators, and 268 PubMed/Europe PMC studies.",
        "latex": r"\text{CNS MPO} \ge 4.0 \implies \text{BBB favorable}",
        "thresh": "Research and discovery reference only — never a substitute for clinical melioidosis guidelines",
        "cite": ["Dance, Clin. Microbiol. Rev. 2014", "https://pubmed.ncbi.nlm.nih.gov/24982320/"],
    },
    "target_priority": {
        "cat": "Scorecard Metric",
        "title": "Target Priority Score (9-Component Additive Scale)",
        "desc": "Composite translational priority combining in-host induction (25), network centrality (20), virulence (15), cross-pathogen conservation (15), druggable family (10), TraDIS essentiality (+10), 3D structure (8), and accessibility (7) minus CARD AMR (-10).",
        "latex": r"S_{\text{target}}(g) \in [0, 110]",
        "thresh": "Top > 65.0 · Strong 45.1–65.0 · Moderate 25.1–45.0 · Low <= 25.0",
        "cite": ["Eq. F10 — BPS Target Scorecard", "#tab=docs"],
    },
    "host_lfc": {
        "cat": "Differential Expression",
        "title": "In-Host Transcriptional Induction (host_log2FC)",
        "desc": "DESeq2 log2 fold-change comparing host-associated (in-vivo mouse tissue & ex-vivo human serum) versus non-host conditions.",
        "latex": r"\log_2 \text{FC}_{\text{host}} = \log_2\!\left(\frac{\mu_{\text{host}}}{\mu_{\text{non-host}}}\right)",
        "thresh": "log2FC > 1 (2-fold up) with BH padj < 0.05 defines the 2,515-gene pathogen-in-host programme",
        "cite": ["Love et al., Genome Biol. 2014", "https://pubmed.ncbi.nlm.nih.gov/25516281/"],
    },
    "dscore": {
        "cat": "Pocket Biophysics",
        "title": "Schrödinger SiteMap Druggability Score (Dscore)",
        "desc": "Weighted pocket enclosure, volume/point count, and hydrophilicity penalty distinguishing ligandable small-molecule pockets from highly polar undruggable clefts.",
        "latex": r"\text{Dscore} = 0.094\sqrt{n} + 0.60 e - 0.324 p",
        "thresh": "Dscore >= 0.98 druggable · 0.83–0.98 moderately druggable · < 0.83 difficult/polar",
        "cite": ["Halgren, J. Chem. Inf. Model. 2009", "https://pubmed.ncbi.nlm.nih.gov/19434826/"],
    },
    "ddg_sel": {
        "cat": "Off-Target Safety",
        "title": "Prime MM-GBSA Selectivity Window (ddG vs. Human ATP5F1B)",
        "desc": "Difference in implicit-solvent binding free energy between human mitochondrial F1-ATPase subunit beta (P06576) and the bacterial target.",
        "latex": r"\Delta\Delta G_{\text{sel}} = \Delta G_{\text{ATP5F1B}} - \Delta G_{\text{target}}",
        "thresh": ">= +3.0 kcal/mol Selective · 0 to +3.0 Moderate · < 0 Off-target risk (in-silico estimate)",
        "cite": ["Eq. F16 — ATP5F1B Counter-Screen", "#tab=docs"],
    },
    "cns_mpo": {
        "cat": "Neuro-Melioidosis PK",
        "title": "Pfizer Central Nervous System Multiparameter Optimization (CNS MPO)",
        "desc": "Six-property desirability score (cLogP, cLogD7.4, MW, TPSA, HBD, basic pKa) relevant to brain-abscess and encephalomyelitis melioidosis regimens.",
        "latex": r"\text{CNS MPO} = \sum_{k=1}^{6} T_k(x_k) \in [0, 6]",
        "thresh": ">= 4.0 high BBB penetration probability (e.g., TMP-SMX eradication components: 4.98 & 5.23)",
        "cite": ["Wager et al., ACS Chem. Neurosci. 2010", "https://pubmed.ncbi.nlm.nih.gov/22778837/"],
    },
    "sali_cliff": {
        "cat": "Structure-Activity Landscape",
        "title": "Structure-Activity Landscape Index (SALI)",
        "desc": "Ratio of potency shift (|Delta pKi| or |Delta pMIC|) to 1 - ECFP4 Tanimoto similarity, highlighting minimal chemical edits that produce large potency jumps.",
        "latex": r"\text{SALI}(i,j) = \frac{|y_i - y_j|}{1 - T_{ij} + 10^{-3}}",
        "thresh": "SALI >= 15 indicates a sharp activity cliff; inspect 2D RDKit pair structures for pharmacophore triggers",
        "cite": ["Guha & Van Drie, J. Chem. Inf. Model. 2008", "https://pubmed.ncbi.nlm.nih.gov/18303878/"],
    },
    "tpm_norm": {
        "cat": "Expression Unit",
        "title": "Transcripts Per Million (TPM)",
        "desc": "Length- and library-size-normalized transcript abundance summing to 10^6 per sample, suitable for comparing relative expression of a gene across conditions.",
        "latex": r"\text{TPM}_{g,s} = \frac{c_{g,s}/L_g}{\sum_j (c_{j,s}/L_j)} \times 10^6",
        "thresh": "Computed across 212 auto-stranded featureCounts libraries (6,375 quantified loci)",
        "cite": ["Wagner et al., Theory Biosci. 2012", "https://pubmed.ncbi.nlm.nih.gov/22872506/"],
    },
    "vst_limma": {
        "cat": "Manifold Input",
        "title": "limma Batch-Corrected Variance-Stabilized Counts (VST)",
        "desc": "DESeq2 variance-stabilized log2 expression adjusted for BioProject-of-origin batch effects via limma::removeBatchEffect while preserving biological condition differences.",
        "latex": r"Y_{g,s}^{\text{clean}} = \text{VST}(c_{g,s}) - \hat{\Gamma}_g B_s",
        "thresh": "Used for Sample UMAP, Gene UMAP, Spearman co-expression, and 6-axis adaptive scores",
        "cite": ["Ritchie et al., Nucleic Acids Res. 2015", "https://pubmed.ncbi.nlm.nih.gov/25605792/"],
    },
    "qc_tiers": {
        "cat": "Library Quality",
        "title": "Sample QC Tiers (A, B, C, D)",
        "desc": "Stratifies 212 runs by bacterial gene-assignment rate and biological context so low-bacterial-fraction dual-RNA-seq tissue runs are properly interpreted.",
        "latex": r"r_{\text{assign}} = \frac{\sum_g c_{g,s}}{N_{\text{reads},s}}",
        "thresh": "A: >=50% clean · B: 20-50% usable · C: <20% culture · D: in-vivo host-dominated dual RNA-seq",
        "cite": ["BPS Atlas QC Report", "manual.html#qc-tiers"],
    },
    "gsea_nes": {
        "cat": "Pathway Enrichment",
        "title": "Normalized Enrichment Score (NES)",
        "desc": "Signed maximum Kolmogorov-Smirnov running-sum enrichment statistic divided by the mean magnitude of same-sign scores across 10,000 gene-set rank permutations.",
        "latex": r"\text{NES} = \frac{\text{ES}(\mathcal{S})}{\mathbb{E}\!\left[|\text{ES}_{\text{perm}}^{\text{same-sign}}(\mathcal{S})|\right]}",
        "thresh": "FDR < 0.25 (canonical GSEA) or FDR < 0.05 (strict); leading edge = core driver genes",
        "cite": ["Subramanian et al., PNAS 2005", "https://pubmed.ncbi.nlm.nih.gov/16199517/"],
    },
    "ora_fdr": {
        "cat": "Hypergeometric Test",
        "title": "Exact One-Sided Hypergeometric ORA & BH-FDR",
        "desc": "Probability of observing at least k query genes overlapping a pathway of size M drawn without replacement from N = 6,425 K96243 genes.",
        "latex": r"p(X \ge k) = \sum_{i=k}^{\min(n,M)} \frac{\binom{M}{i}\binom{N-M}{n-i}}{\binom{N}{n}}",
        "thresh": "Benjamini-Hochberg FDR <= 0.05 indicates statistically significant over-representation",
        "cite": ["Eq. F8 — Client-Side ORA", "#tab=docs"],
    },
    "string_ppi": {
        "cat": "Interactome",
        "title": "STRING Physical & Functional Combined Score",
        "desc": "Prior-corrected naive-Bayes interaction confidence (0–1, random prior pi = 0.041) for B. pseudomallei K96243 (NCBI Taxon 272560) combining experimental, database, neighborhood, fusion, and co-occurrence channels.",
        "latex": r"S_{\text{STRING}} = 1 - (1 - \pi)\prod_{c} \left(1 - \frac{\max(0, S_c - \pi)}{1 - \pi}\right)",
        "thresh": ">= 0.90 highest confidence · >= 0.70 high confidence · >= 0.40 medium",
        "cite": ["Szklarczyk et al., Nucleic Acids Res. 2023", "https://pubmed.ncbi.nlm.nih.gov/36370105/"],
    },
    "dual_role_amr": {
        "cat": "Resistance & Persistence",
        "title": "Dual-Role AMR + In-Host Survival Determinant",
        "desc": "CARD antimicrobial-resistance homologs (such as RND efflux subunits) that are simultaneously induced inside the host (host_vs_nonhost log2FC > 1, padj < 0.05).",
        "latex": r"\text{DualRole}(g) = \mathbb{I}_{\text{AMR}}(g) \cdot \mathbb{I}(\log_2\text{FC}_{\text{host}} > 1 \land p_{\text{adj}} < 0.05)",
        "thresh": "Flags efflux/envelope systems coupling intrinsic antibiotic tolerance to intracellular survival",
        "cite": ["Podnecky et al., Clin. Microbiol. Rev. 2015", "https://pubmed.ncbi.nlm.nih.gov/25788514/"],
    },
    "pae_plddt": {
        "cat": "AlphaFold Biophysics",
        "title": "AlphaFold v6 pLDDT & PAE Rigid Domains",
        "desc": "Per-residue local Distance Difference Test confidence (0–100) paired with Predicted Aligned Error (A) domain block decomposition.",
        "latex": r"\text{pLDDT} \ge 90 \text{ (very high)},\quad \text{PAE}_{ij} < 5\,\text{\AA} \text{ (rigid)}",
        "thresh": "Note: Q63P43 (TssM, 1,302 aa) exceeds the 1,280-aa bacterial TrEMBL cutoff in AFDB v6",
        "cite": ["Jumper et al., Nature 2021", "https://pubmed.ncbi.nlm.nih.gov/34265844/"],
    },
    "entry_rule": {
        "cat": "Outer-Membrane Permeation",
        "title": "Gram-Negative eNTRY Porin Accumulation Rule",
        "desc": "Physicochemical rule set predicting small-molecule accumulation across Gram-negative outer-membrane porins: ionizable primary amine, low rotatable bonds (<= 5), and low 3D globularity.",
        "latex": r"\text{eNTRY} = \mathbb{I}(\text{primary amine}) \cdot \mathbb{I}(\text{RotB} \le 5) \cdot \mathbb{I}(\text{amphiphilic/low glob.})",
        "thresh": "Guides medicinal chemistry optimization for intracellular Gram-negative pathogens",
        "cite": ["Richter et al., Nature 2017", "https://pubmed.ncbi.nlm.nih.gov/28489819/"],
    },
}


SECTION_GUIDES = {
    "explorer": {
        "title": "Gene, Domain, Operon & 3D Docked Pose Workbench",
        "body": """<p>Inspect any of the <strong>6,425 <i>Burkholderia pseudomallei</i> K96243 loci</strong> across full-genome 6-condition expression (<code>TPM</code> + comparative <i>B. mallei</i> <code>CPM</code>), 6-contrast <code>DESeq2</code> fold-changes, InterPro/InterPro-N domain capsules, operon &amp; pathogenicity-island genomic tracks, guilt-by-association dark-matter predictions, expressed amino-acid variants, and 3D structures.</p>
<ul>
  <li><strong>Offline 3D Docked Complexes (<code>site/struct3d/</code>):</strong> Select <code>sctN</code>, <code>bsaS</code>, <code>tssH</code>, <code>penA</code>, or human counter-screen <code>ATP5F1B_human</code> and choose any of the <strong>23 docked compounds</strong> in the dark WebGL toolbar to view its 3D <code>Glide SP</code> pose, <code>4.5 &Aring;</code> pocket residues, polar contacts (<code>&le; 3.5 &Aring;</code>), translucent pocket surface, and <code>2D C&alpha;</code> packing matrix offline.</li>
  <li><strong>Multi-Gene Compare &amp; Coding Variants:</strong> Use the segmented bar below the workbench to compare <code>2&ndash;20</code> genes side-by-side (<code>log2(TPM+1)</code>, <code>Z-score</code>, or raw <code>TPM</code>) or filter all <code>2,558</code> expressed coding variants (including clinical <code>PenA</code> Ambler <code>T147A</code> / <code>p.T153A</code>).</li>
</ul>""",
    },
    "atlases": {
        "title": "Sample UMAP (212 Runs) & Gene Co-Expression UMAP (12 Clusters)",
        "body": """<p>Two interactive 2D manifold embeddings built from <code>limma</code> study-batch-corrected <code>VST</code> profiles:</p>
<ul>
  <li><strong>Sample Atlas (<code>212</code> runs, <code>18</code> BioProjects):</strong> Color runs by <code>Condition (Study_Class)</code>, <code>QC Tier (A&ndash;D)</code>, <code>K-Means Cluster (k=8)</code>, <code>BioProject</code>, or any of the <strong>6 Adaptive-State Axes</strong> (<code>Transport</code>, <code>Secretion</code>, <code>Stress</code>, <code>Membrane</code>, <code>Motility</code>, <code>Regulation</code>). Note that <code>QC Tier D</code> marks in-vivo host-dominated dual-RNA-seq libraries where low bacterial read percentage reflects host RNA abundance rather than technical failure.</li>
  <li><strong>Gene Co-Expression Atlas (<code>3,000</code> HVGs, <code>GC1&ndash;GC12</code>):</strong> Genes switching on and off together cluster into 12 functionally annotated neighbourhoods. Click any point on the canvas to jump directly to its 3D gene report, or inspect the 18-study experimental design and sequencing methodology table.</li>
</ul>""",
    },
    "de": {
        "title": "6-Contrast Volcano / MA Plotter, GSEA & ssGSEA Pathway Activity",
        "body": """<p>Explore transcriptional reprogramming across all <strong>6 DESeq2 contrasts</strong> (<code>host_vs_nonhost</code>, <code>mouse_vs_pure</code>, <code>host_vs_pure</code>, <code>stress_vs_pure</code>, <code>biofilm_vs_pure</code>, and <code>mouse_vs_human</code>; <code>38,250</code> tests):</p>
<ul>
  <li><strong>Volcano &amp; MA Modes:</strong> Toggle between <code>Volcano (log2FC vs -log10 padj)</code> and <code>MA (log10 baseMean vs log2FC)</code>, drag the live <code>|log2FC|</code> and <code>padj</code> sliders to update up/down DEG counts in real time, and click any gene circle to open its 3D explorer profile.</li>
  <li><strong>GSEA &amp; ssGSEA:</strong> Browse <code>2,904</code> rank-permutation GSEA results with interactive leading-edge gene extraction, plus the <code>ssGSEA</code> pathway-by-condition normalized enrichment heatmap and precomputed module GO/KEGG over-representation tables.</li>
</ul>""",
    },
    "networks": {
        "title": "Interactive Multi-Layer Networks, Genomic Islands & AMR Dual-Role Determinants",
        "body": """<p>Integrate physical, regulatory, co-transcriptional, and antimicrobial-resistance wiring:</p>
<ul>
  <li><strong>3-Layer Force-Directed Graph:</strong> Switch live between <strong>Spearman Co-Expression</strong> (<code>|&rho;| &ge; 0.85</code>), <strong>Transcription-Factor Regulatory Edges</strong> (<code>15,963</code> edges), and <strong>STRING Taxon 272560 PPIs</strong> (<code>2,052</code> edges, highlighting edges supported simultaneously by RNA-seq co-expression and shared operon membership). Drag nodes, zoom, or click any node to recenter.</li>
  <li><strong>Genomic Islands &amp; Comparative Genomics:</strong> Inspect all <code>145</code> horizontally acquired genomic islands (absent in avirulent <i>B. thailandensis</i>) and pathogenicity-determinant candidates conserved in <i>B. mallei</i>.</li>
  <li><strong>Antimicrobial Resistance (AMR):</strong> Examine the <code>108</code> AMR-host profile genes (highlighting <code>dual_role</code> efflux/resistance loci induced inside the host), <code>18</code> PubMed-verified clinical resistance mechanisms, AMRFinderPlus hits, and coding variants in resistance genes.</li>
</ul>""",
    },
    "selectivity": {
        "title": "Target Scorecard, Prime MM-GBSA Selectivity vs. Human ATP5F1B & ChEMBL QSAR/SALI",
        "body": """<p>Bridge transcriptomic target discovery with physics-based 3D pocket evaluation and medicinal chemistry SAR:</p>
<ul>
  <li><strong>In-Silico Hedging Principle:</strong> <code>Glide SP</code> docking scores and <code>Prime MM-GBSA</code> <code>&Delta;G_bind</code> values estimate structural complementarity and continuum solvation trends, not experimental binding affinities (<code>K_d</code> / <code>K_i</code>) or clinical efficacy. Positive <code>&Delta;&Delta;G_selectivity &ge; +3.0 kcal/mol</code> against human mitochondrial <code>ATP5F1B</code> (<code>P06576</code>) prioritizes candidates for purified bacterial vs. human ATPase biochemical counter-screening.</li>
  <li><strong>Scaffold-Split QSAR, SALI Cliffs &amp; MMPA:</strong> Inspect all <code>183</code> ChEMBL <i>B. pseudomallei</i> compounds across 4 endpoints (with Tukey HSD family-wise model tiers) and click any <code>SALI</code> activity cliff or <code>Hussain-Rea MMPA</code> transformation to compare side-by-side <strong>2D RDKit chemical structures</strong>.</li>
</ul>""",
    },
    "clinical": {
        "title": "2D RDKit Drug Gallery, openFDA SPL, CNS MPO, ClinicalTrials.gov, Dual-RNA-seq Host HDT & Batch ORA",
        "body": """<p>Connect molecular properties to melioidosis clinical regimens, official FDA labeling, host-directed immunotherapy, and client-side cohort analysis:</p>
<ul>
  <li><strong>2D RDKit Chemical Depictions &amp; openFDA Pharmacology:</strong> Browse vector 2D chemical structures, Pfizer <code>CNS MPO</code> blood-brain barrier desirability (for neuro-melioidosis), Gram-negative <code>eNTRY</code> porin accumulation flags, Schrödinger <code>QikProp</code> 3D ADMET, <code>23</code> official US FDA SPL drug labels (NDA/ANDA/BLA, Boxed Warnings, DailyMed SPL links, and FAERS top adverse events via openFDA), ChEMBL warnings, and <code>23</code> ClinicalTrials.gov studies.</li>
  <li><strong>Dual-RNA-seq Host Response, HDT &amp; PubMed Literature:</strong> Inspect top expressed mouse genes from infected tissue (<code>PRJEB49023</code>; descriptive infected-tissue profile without uninfected control), <code>604</code> human Reactome immune pathways, <code>32</code> Open Targets / HPA Host-Directed Therapy candidates, and <code>268</code> verified PubMed / Europe PMC papers with direct PubMed links.</li>
  <li><strong>Client-Side Batch Signature Triage &amp; Exact ORA:</strong> Drag-and-drop or paste any gene list to score Target Priority, TraDIS essentiality, in-host induction, and exact hypergeometric <strong>Over-Representation Analysis (ORA)</strong> with Benjamini-Hochberg FDR locally in your browser, or export a reproducible <code>.ipynb</code> Jupyter notebook.</li>
</ul>""",
    },
    "docs": {
        "title": "KaTeX Mathematical Specification (F1–F18), Client-Side Query Console & Static REST API",
        "body": """<p>Every metric in <strong>BPS Transcriptome Atlas (v1.5.0)</strong> is specified mathematically with local <code>KaTeX</code> rendering (<code>F1&ndash;F18</code>), backed by the 88-table SQLite database (<code>database/bps_transcriptome.db</code>) and zero-server CORS-friendly JSON endpoints under <code>api/v1/</code> — including individual static JSON records with UniProt biochemistry and curated PubMed PMIDs for all <strong>6,425 K96243 genes</strong> (<code>api/v1/genes/{BPS_RSxxxxx}.json</code>).</p>""",
    },
}
