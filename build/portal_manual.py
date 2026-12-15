#!/usr/bin/env python3
"""portal_manual.py — Generate the comprehensive ArchWiki/academic technical &
mathematical specification manual (site/manual.html and site/USER_MANUAL.md)
with offline bundled KaTeX rendering for BPS Transcriptome Atlas (v1.5.0)."""

import html as html_lib
import os
from portal_content import FORMULA_CARDS


SECTIONS = [
    {
        "num": "1",
        "id": "overview",
        "title": "Overview, scope and reference denominators",
        "html": """<p><strong>BPS Transcriptome Atlas (<code>v1.5.0</code>)</strong> is a zero-server browser workbench, static REST/GMT web service, SQLite relational database (<code>database/bps_transcriptome.db</code>, <code>88</code> registered tables + <code>3</code> views + <code>FTS5</code> search), and reproducible Python/R build pipeline for <i>Burkholderia pseudomallei</i> strain <strong>K96243</strong> (<code>NC_006350.1</code> / <code>NC_006351.1</code>), the Gram-negative causative agent of melioidosis. Client-side batch gene triage, exact hypergeometric over-representation analysis (ORA), multi-gene expression heatmaps, and in-browser structured SQL queries execute locally in browser memory without transmitting user data to an external server.</p>

<h3 id="overview-denominators">1.1 Frozen v1.5.0 multi-modal denominators</h3>
<table class="wikitable">
  <thead>
    <tr>
      <th>Analytical Layer</th>
      <th>Primary Source / Engine</th>
      <th>Frozen Denominator</th>
      <th>Identifier / Coordinate Standard</th>
    </tr>
  </thead>
  <tbody>
    <tr><td>Harmonized pathogen transcriptomes</td><td>SRA / ENA (18 BioProjects, auto-stranded <code>featureCounts</code>)</td><td><code>N = 212</code> RNA-seq runs (mean assigned <code>77.0%</code>)</td><td><code>Sample_ID</code> / <code>run_accession</code> across 6 <code>Study_Class</code> states</td></tr>
    <tr><td>Reference genome &amp; expression matrices</td><td><i>B. pseudomallei</i> K96243 (Chr 1 + Chr 2)</td><td><code>6,425</code> annotated loci (<code>6,375</code> quantified)</td><td>RefSeq <code>BPS_RS*</code> mapped to legacy <code>BPSL*</code>/<code>BPSS*</code></td></tr>
    <tr><td>Differential expression contrasts</td><td><code>DESeq2</code> negative-binomial Wald GLM</td><td><code>6</code> contrasts &times; <code>6,375</code> genes (<code>38,250</code> rows)</td><td><code>host_vs_nonhost</code>, <code>mouse_vs_pure</code>, <code>host_vs_pure</code>, <code>stress</code>, <code>biofilm</code>, <code>mouse_vs_human</code></td></tr>
    <tr><td>Manifold embeddings &amp; modules</td><td><code>limma</code> batch-corrected <code>VST</code> &rarr; <code>PCA</code> &rarr; <code>UMAP</code></td><td><code>212</code> samples (<code>k = 8</code>) &middot; <code>3,000</code> HVGs (<code>GC1&ndash;GC12</code>)</td><td><code>38</code> co-expression communities + <code>6</code> adaptive-state VST axes</td></tr>
    <tr><td>Multi-layer biological networks</td><td>Spearman <code>VST</code> + TF regulons + <code>STRING</code> (272560)</td><td><code>13,813</code> co-expr &middot; <code>15,963</code> TF &middot; <code>2,052</code> PPI edges</td><td>Cross-referenced to <code>4,250</code> operons &amp; <code>145</code> genomic islands</td></tr>
    <tr><td>Experimental essentiality &amp; dark matter</td><td>TraDIS (<code>PMC3950516</code>) + guilt-by-association</td><td><code>501 / 505</code> mapped essential loci &middot; <code>1,456</code> predicted functions</td><td>Moule et al. (<i>mBio</i> 2014) rich-medium K96243 transposon screen</td></tr>
    <tr><td>Antimicrobial resistance &amp; variants</td><td><code>CARD</code> + <code>AMRFinderPlus</code> + <code>bcftools</code> RNA-seq calls</td><td><code>104</code> CARD AMR &middot; <code>18</code> curated mutations &middot; <code>2,558</code> variants</td><td>Includes clinical <code>PenA</code> Ambler <code>T147A</code> (<code>p.T153A</code>) match</td></tr>
    <tr><td>3D structural proteome &amp; homologies</td><td>RCSB PDB + AlphaFold DB v6 PAE + InterPro-N + Foldseek</td><td><code>333</code> PDBs (<code>122</code> genes) &middot; <code>317</code> domains &middot; <code>853</code> Foldseek hits</td><td>Bundled offline coordinates &amp; docked poses in <code>site/struct3d/*.js</code></td></tr>
    <tr><td>3D druggability &amp; human counter-screen</td><td>Schr&ouml;dinger 2026-3 <code>SiteMap</code> + <code>Glide SP</code> + <code>Prime MM-GBSA</code></td><td><code>18</code> SiteMap pockets &middot; <code>92</code> Glide SP &middot; <code>115</code> MM-GBSA poses</td><td>Counter-screened vs. human mitochondrial <code>ATP5F1B</code> (<code>P06576</code>)</td></tr>
    <tr><td>Cheminformatics, QSAR &amp; activity cliffs</td><td>ChEMBL + RDKit Bemis-Murcko QSAR + <code>MMPA</code> / <code>SALI</code></td><td><code>847</code> bioactivities &middot; <code>183</code> QSAR compounds &middot; <code>673</code> SALI cliffs</td><td><code>40</code> model benchmarks + Tukey HSD (<code>&alpha; = 0.05</code>) + <code>262</code> MMPA pairs</td></tr>
    <tr><td>Clinical regimens, openFDA SPL, CNS MPO &amp; HDT</td><td>ClinicalTrials.gov v2 + openFDA + ChEMBL + Dual-RNA-seq + PubMed</td><td><code>23</code> trials &middot; <code>23</code> openFDA labels &middot; <code>29</code> medchem &middot; <code>32</code> HDT &middot; <code>268</code> papers</td><td><code>PRJEB49023</code> infected mouse tissue (<code>35,506</code> host transcripts, <code>604</code> Reactome) + <code>5,670</code> UniProt biochemistry profiles</td></tr>
  </tbody>
</table>

<div class="arch-svg-fig">
  <svg viewBox="0 0 920 175" width="100%" role="img" aria-label="BPS Transcriptome Atlas v1.5.0 end-to-end architecture">
    <defs>
      <marker id="m-arr" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
        <path d="M 0 1 L 10 5 L 0 9 z" fill="#00709b"/>
      </marker>
    </defs>
    <rect x="8" y="18" width="166" height="136" rx="8" fill="#f8fafd" stroke="#cbd5e1"/>
    <text x="20" y="40" font-size="12" font-weight="700" fill="#0f172a">1. Harmonized RNA-seq</text>
    <text x="20" y="60" font-size="11" fill="#475569">212 runs · 18 BioProjects</text>
    <text x="20" y="78" font-size="11" fill="#475569">Auto-stranded featureCounts</text>
    <text x="20" y="96" font-size="11" fill="#475569">44.9% &rarr; 77.0% assigned</text>
    <text x="20" y="114" font-size="11" fill="#475569">limma VST · QC Tiers A&ndash;D</text>
    <text x="20" y="136" font-size="10.5" font-family="monospace" fill="#00709b">6,375 &times; 212 matrices</text>

    <line x1="174" y1="86" x2="196" y2="86" stroke="#00709b" stroke-width="1.8" marker-end="url(#m-arr)"/>

    <rect x="200" y="18" width="166" height="136" rx="8" fill="#f8fafd" stroke="#cbd5e1"/>
    <text x="212" y="40" font-size="12" font-weight="700" fill="#0f172a">2. Systems &amp; Networks</text>
    <text x="212" y="60" font-size="11" fill="#475569">6 DESeq2 contrasts (38.2k)</text>
    <text x="212" y="78" font-size="11" fill="#475569">Sample &amp; Gene UMAPs</text>
    <text x="212" y="96" font-size="11" fill="#475569">Co-expr · TF · STRING PPI</text>
    <text x="212" y="114" font-size="11" fill="#475569">GSEA · ssGSEA · 4,250 operons</text>
    <text x="212" y="136" font-size="10.5" font-family="monospace" fill="#00709b">2,515 in-host loci</text>

    <line x1="366" y1="86" x2="388" y2="86" stroke="#00709b" stroke-width="1.8" marker-end="url(#m-arr)"/>

    <rect x="392" y="18" width="166" height="136" rx="8" fill="#f8fafd" stroke="#cbd5e1"/>
    <text x="404" y="40" font-size="12" font-weight="700" fill="#0f172a">3. Target Scorecard</text>
    <text x="404" y="60" font-size="11" fill="#475569">TraDIS essential (+10 pts)</text>
    <text x="404" y="78" font-size="11" fill="#475569">CARD AMR (-10) · Dual-role</text>
    <text x="404" y="96" font-size="11" fill="#475569">VFDB virulence · Orthology</text>
    <text x="404" y="114" font-size="11" fill="#475569">2,558 AA coding variants</text>
    <text x="404" y="136" font-size="10.5" font-family="monospace" fill="#137333">0&ndash;100 Priority (6,425)</text>

    <line x1="558" y1="86" x2="580" y2="86" stroke="#00709b" stroke-width="1.8" marker-end="url(#m-arr)"/>

    <rect x="584" y="18" width="166" height="136" rx="8" fill="#f8fafd" stroke="#cbd5e1"/>
    <text x="596" y="40" font-size="12" font-weight="700" fill="#0f172a">4. 3D Selectivity &amp; SAR</text>
    <text x="596" y="60" font-size="11" fill="#475569">333 PDBs · AFv6 PAE · Foldseek</text>
    <text x="596" y="78" font-size="11" fill="#475569">SiteMap · Glide SP (92)</text>
    <text x="596" y="96" font-size="11" fill="#475569">MM-GBSA vs Human ATP5F1B</text>
    <text x="596" y="114" font-size="11" fill="#475569">183 QSAR · SALI · MMPA</text>
    <text x="596" y="136" font-size="10.5" font-family="monospace" fill="#b06000">&Delta;&Delta;G &ge; +3.0 kcal/mol</text>

    <line x1="750" y1="86" x2="772" y2="86" stroke="#00709b" stroke-width="1.8" marker-end="url(#m-arr)"/>

    <rect x="776" y="18" width="136" height="136" rx="8" fill="#f0f7fa" stroke="#00709b"/>
    <text x="788" y="40" font-size="12" font-weight="700" fill="#00587c">5. Clinical &amp; Web</text>
    <text x="788" y="60" font-size="11" fill="#334155">29 CNS MPO / eNTRY</text>
    <text x="788" y="78" font-size="11" fill="#334155">13 Trials · FDA/ChEMBL</text>
    <text x="788" y="96" font-size="11" fill="#334155">32 Host HDT · Reactome</text>
    <text x="788" y="114" font-size="11" fill="#334155">3Dmol + KaTeX + ORA</text>
    <text x="788" y="136" font-size="10.5" font-family="monospace" fill="#00709b">/api/v1/genes/*.json</text>
  </svg>
  <div class="arch-svg-cap"><strong>Figure 1.</strong> Five-stage computational architecture of <strong>BPS Transcriptome Atlas (v1.5.0)</strong> connecting auto-stranded pathogen/dual RNA-seq quantification to systems network prioritization, 3D human off-target counter-screening, scaffold-split QSAR, and zero-server client-side analytics.</div>
</div>

<div class="arch-box arch-warning">
  <div class="arch-box-title">Scientific Interpretation &amp; In-Silico Hedging Guardrails</div>
  <p><strong>1. Docking, MM-GBSA &amp; QSAR Predictions:</strong> <code>Glide SP</code> scores, <code>Prime MM-GBSA</code> <code>&Delta;G_bind</code> values, and scaffold-split QSAR models estimate structural complementarity and structure-activity trends; they are <em>not</em> experimental dissociation constants (<code>K_d</code>/<code>K_i</code>) or proof of antimicrobial efficacy. Pair every computational hit with purified enzymatic inhibition (e.g., malachite-green ATPase assay vs. human <code>ATP5F1B</code>) and BSL-3 <i>B. pseudomallei</i> MIC susceptibility testing.<br>
  <strong>2. Rich-Medium TraDIS Essentiality (<code>PMC3950516</code>):</strong> The 501 mapped essential genes reflect laboratory viability in rich LB medium; virulence secretion systems (such as <code>Bsa</code> T3SS-3 and <code>T6SS-1</code>) are dispensable in broth yet essential for intracellular host survival.<br>
  <strong>3. Dual-RNA-seq Host Tissue Profile (<code>PRJEB49023</code>):</strong> Infected mouse tissue samples lack a matched uninfected control group in the source archive and therefore represent a <em>descriptive</em> infected-host transcriptional profile rather than a differential infected-vs-mock contrast.</p>
</div>""",
    },
    {
        "num": "2",
        "id": "installation",
        "title": "Deployment, offline build pipeline and verification suite",
        "html": """<h3 id="install-arch">2.1 Zero-server static architecture</h3>
<ul>
  <li><strong>Browser Requirements (<code>site/index.html</code>):</strong> Any modern Chromium, Safari, or Firefox browser with WebGL enabled. Both <code>3Dmol.js</code> (<code>site/vendor/3Dmol-min.js</code>) and <code>KaTeX</code> (<code>site/vendor/katex/</code>) are bundled locally inside <code>site/vendor/</code> with zero external CDN runtime dependency.</li>
  <li><strong>Offline &amp; <code>file://</code> Compatibility:</strong> All genome-wide data arrays (<code>bundle.js</code>, <code>bundle_omics.js</code>, <code>bundle_chem2d.js</code>) and pre-docked 3D coordinate chunks (<code>site/struct3d/*.js</code>) load via standard script tags so the application operates over GitHub Pages HTTPS, local HTTP, or air-gapped <code>file://</code> bundles.</li>
  <li><strong>Full-Stack Local Servers (Optional):</strong> Researchers requiring full SQLite arbitrary joins or REST OpenAPI endpoints can also launch <code>streamlit run webapp/app.py</code> (19 interactive pages) or <code>uvicorn webapp.api:app</code> / <code>docker compose up</code>.</li>
</ul>

<h3 id="install-rebuild">2.2 Deterministic static portal rebuild &amp; test suite</h3>
<pre class="arch-code"><code># 1. (Optional, requires Schrodinger 2026-3) Refresh offline 3D docked pose chunks &amp; vendor bundle
/opt/schrodinger2026-3/run python3 build/49a_export_3d_poses_and_vendor.py

# 2. Compile full-genome static portal, RDKit 2D SVGs, manual.html &amp; 6,425 per-gene JSON APIs
/home/beerus/anaconda3/bin/python build/49_build_static_portal.py

# 3. Run the 84-check database, FastAPI &amp; 19-page Streamlit integrity suite
/home/beerus/anaconda3/bin/python tests/test_atlas.py

# 4. Verify all 311 release file SHA-256 checksums
sha256sum -c SHA256SUMS.txt

# 5. Serve the static portal locally on port 8080
python3 -m http.server 8080 --directory site</code></pre>""",
    },
    {
        "num": "3",
        "id": "controls-hud",
        "title": "Omni-Search, dynamic plot HUD and keyboard shortcuts",
        "html": """<p>Every interactive vector plot and canvas scatter across the seven workbench tabs integrates with the floating dark coordinate HUD (<code>#dyn-plot-tip</code>), zoom/pan viewport controls, and high-resolution export bar (<code>.plot-hud-bar</code>).</p>

<table class="wikitable">
  <thead>
    <tr>
      <th>Shortcut / Control</th>
      <th>Scope</th>
      <th>Action</th>
    </tr>
  </thead>
  <tbody>
    <tr><td><code>&#8984;K</code> (macOS), <code>Ctrl+K</code>, or <code>/</code></td><td>Global</td><td>Focus the Omni-Search input (<code>BPS_RS*</code>, legacy <code>BPSL*/BPSS*</code>, gene symbol, UniProt, PDB, drug, BioProject, NCT trial, HDT target, or formula <code>F1..F18</code>)</td></tr>
    <tr><td><code>&lsaquo;</code> / <code>&rsaquo;</code> or <code>&larr;</code> / <code>&rarr;</code></td><td>Gene Explorer Stepper</td><td>Step locus-by-locus along <i>B. pseudomallei</i> K96243 chromosomal gene order (<code>1..6,425</code>)</td></tr>
    <tr><td><code>Hover</code> on dotted label (<code>[data-term]</code>)</td><td>All headers &amp; KPIs</td><td>Display floating KaTeX mathematical definition, decision threshold, and primary literature link</td></tr>
    <tr><td><code>Shift + Scroll</code></td><td>Any <code>.svg-track</code> plot</td><td>Smooth cursor-centred <code>viewBox</code> zoom (<code>1&times;</code> to <code>8&times;</code>)</td></tr>
    <tr><td><code>Click + Drag</code></td><td>Zoomed <code>.svg-track</code> plot</td><td>Pan viewport across dense volcano, UMAP, SALI, or operon regions</td></tr>
    <tr><td><code>Double-Click</code> or HUD <code>1:1</code></td><td>Any <code>.svg-track</code> plot</td><td>Reset zoom and pan to exact <code>1:1</code> bounds</td></tr>
    <tr><td>HUD <code>SVG</code> / <code>PNG</code> / <code>&#10530;</code></td><td>Top-right <code>.plot-hud-bar</code></td><td>Export editable vector <code>.SVG</code>, 2&times; Retina <code>.PNG</code>, or open full-screen inspection lightbox (<code>Esc</code> to close)</td></tr>
  </tbody>
</table>""",
    },
    {
        "num": "4",
        "id": "workbench-guide",
        "title": "Module-by-module guide across all seven workbench tabs",
        "html": """<h3 id="guide-tab1">4.1 Tab 1 — Gene, Domain, Operon &amp; 3D Docked Pose Explorer</h3>
<ul>
  <li><strong>Dual Biological Tracks:</strong> Above the 3D viewport, Track A maps residue-level <code>InterPro</code> / deep-learning <code>InterPro-N</code> domains, <code>AlphaFold v6 PAE</code> rigid blocks, <code>SiteMap</code> rank-1 pocket residues, and expressed coding variants; Track B renders the <code>&plusmn;4</code> neighbouring chromosomal genes as strand-oriented operon arrows shaded by horizontal genomic/pathogenicity island membership and <i>B. thailandensis</i> / <i>B. mallei</i> conservation.</li>
  <li><strong>Offline 3D Receptor &amp; Docked Ligand Stage (<code>3Dmol.js</code>):</strong> Pre-packaged coordinate chunks in <code>site/struct3d/</code> render <code>sctN</code> (<code>Q63KG6</code>), <code>bsaS</code> (<code>Q63K25</code>), <code>tssH</code> (<code>Q63P32</code>), <code>penA</code> (<code>3W4P</code> + co-crystal <code>9JSE</code>), <code>oxa57</code> (<code>9HPW</code>), <code>omp38</code> (<code>8JTO</code>), <code>tssL</code>, <code>sctV</code>, <code>bsaT</code>, <code>tssI</code>, and human counter-screen <code>ATP5F1B</code> (<code>P06576</code>) completely offline. Selecting any of the 23 docked ligands displays its 3D <code>Glide SP</code> pose, <code>4.5 &Aring;</code> pocket side chains, dashed intermolecular polar contacts (<code>&le; 3.5 &Aring;</code>), translucent pocket surface, and interactive <code>2D C&alpha;</code> packing matrix. (Note: <code>tssM</code> / <code>Q63P43</code> at <code>1,302 aa</code> exceeds the <code>1,280-aa</code> bacterial TrEMBL cutoff in AlphaFold DB v6 and displays its InterPro domain architecture instead.)</li>
  <li><strong>Full-Genome Per-Gene Coverage:</strong> All <code>6,425</code> K96243 loci carry 6-condition mean <code>TPM</code> bars, comparative <i>B. mallei</i> <code>CPM</code>, 6-contrast <code>DESeq2</code> fold-changes, protein accessibility/transmembrane features, guilt-by-association predictions (<code>1,456</code> uncharacterized genes), and multi-gene side-by-side comparison heatmaps (<code>2&ndash;20</code> genes in <code>log2(TPM+1)</code>, <code>Z-score</code>, or raw <code>TPM</code>).</li>
</ul>

<h3 id="qc-tiers">4.2 Tab 2 — Sample UMAP (212 Runs), Gene UMAP (12 Clusters) &amp; Adaptive Axes</h3>
<ul>
  <li><strong>Auto-Stranded Re-Quantification &amp; QC Tiers A&ndash;D:</strong> Automatic per-library strandedness inference rescued 58 mis-stranded runs and raised mean read assignment from <code>44.9%</code> to <code>77.0%</code>. <code>Tier A</code> (&ge;50% assigned) and <code>Tier B</code> (20&ndash;50%) represent high-coverage bacterial transcriptomes; <code>Tier C</code> marks low-signal culture runs; <code>Tier D</code> designates <em>in-vivo</em> host-dominated dual-RNA-seq tissue libraries where host mRNA comprises &gt;95% of total reads.</li>
  <li><strong>Sample &amp; Gene Embeddings:</strong> Color the 212-run UMAP/PCA scatter by <code>Condition</code>, <code>QC Tier</code>, <code>Atlas Cluster (k=8)</code>, <code>BioProject</code>, or any of the 6 <code>Adaptive-State Axes</code> (<code>Transport</code>, <code>Secretion</code>, <code>Stress</code>, <code>Membrane</code>, <code>Motility</code>, <code>Regulation</code>). Switch to the 3,000-HVG Gene UMAP to highlight functional co-expression clusters <code>GC1&ndash;GC12</code> or inspect the 18-BioProject experimental methodology table and 2,515-gene pathogen-in-host bubble plot.</li>
</ul>

<h3 id="guide-tab3">4.3 Tab 3 — 6-Contrast Differential Expression Volcano/MA, GSEA &amp; ssGSEA</h3>
<ul>
  <li><strong>Interactive Volcano &amp; MA Plotter:</strong> Explore all 6 <code>DESeq2</code> contrasts (<code>38,250</code> gene-contrast rows) with live <code>|log2FC|</code> and <code>padj</code> sliders, switching between <code>Volcano</code> and <code>MA</code> coordinates and highlighting <code>TraDIS Essential</code>, <code>Virulence</code>, <code>CARD AMR</code>, or <code>Top Scorecard</code> loci.</li>
  <li><strong>GSEA Leading-Edge &amp; ssGSEA:</strong> Inspect <code>2,904</code> rank-permutation GSEA pathways (extracting exact leading-edge driver genes per contrast) alongside the condition-level <code>ssGSEA</code> pathway activity heatmap and precomputed module GO/KEGG enrichments.</li>
</ul>

<h3 id="guide-tab4">4.4 Tab 4 — 3-Layer Networks, Genomic Islands &amp; AMR Dual-Role Workbench</h3>
<ul>
  <li><strong>Interactive Force-Directed Graph:</strong> Toggle seamlessly across <strong>Spearman Co-Expression</strong> (<code>|&rho;| &ge; 0.85</code>), <strong>TF Regulatory Edges</strong> (<code>Regulator &rarr; Target</code>), and <strong>STRING Taxon 272560 Physical/Functional PPIs</strong> (highlighting edges co-supported by RNA-seq correlation and shared operon architecture).</li>
  <li><strong>Genomic Islands &amp; Resistance Biology:</strong> Browse all <code>145</code> horizontally acquired genomic islands on Chr 1 and Chr 2, species conservation vs. <i>B. thailandensis</i> / <i>B. mallei</i>, <code>108</code> AMR-host profile genes (flagging <code>dual_role</code> resistance + in-host survival efflux systems), <code>18</code> PubMed-verified clinical resistance mutations, <code>AMRFinderPlus</code> hits, and expressed coding variants (including <code>PenA</code> Ambler <code>T147A</code>).</li>
</ul>

<h3 id="guide-tab5">4.5 Tab 5 — Target Scorecard, Prime MM-GBSA Selectivity &amp; ChEMBL QSAR/SALI</h3>
<ul>
  <li><strong>Sensitivity-Adjustable Target Scorecard:</strong> Filter all <code>6,425</code> genes or adjust live evidence weights (in-host induction, centrality, virulence, conservation, druggability, 3D coverage, TraDIS essentiality, and AMR penalty) to test target-ranking robustness.</li>
  <li><strong>Bacterial vs. Human <code>ATP5F1B</code> Counter-Screen:</strong> Compare bacterial <code>Prime MM-GBSA &Delta;G_bind</code> against human mitochondrial F1-ATPase subunit beta (<code>P06576</code>, Walker A P-loop <code>GGAGVGKT</code>), decompose OPLS4/VSGB energy terms, and click any complex row to inspect its 3D docked pose.</li>
  <li><strong>Scaffold-Split QSAR, SALI &amp; MMPA with 2D RDKit Depictions:</strong> Examine out-of-fold / scaffold-holdout parity plots (<code>732</code> predictions across <code>183</code> ChEMBL compounds), Tukey HSD model tiers, and click any of the top <code>SALI</code> activity cliffs or <code>Hussain-Rea MMPA</code> pairs to inspect side-by-side 2D RDKit chemical structures.</li>
</ul>

<h3 id="guide-tab6">4.6 Tab 6 — 2D RDKit Drug Gallery, CNS MPO, Dual-RNA-seq HDT &amp; Client-Side Batch ORA</h3>
<ul>
  <li><strong>2D Chemical Gallery &amp; Clinical Registry:</strong> Inspect publication-styled 2D RDKit vector structures for all <code>29</code> medicinal chemistry / clinical compounds, Pfizer <code>CNS MPO</code> blood-brain barrier desirability (for neurological melioidosis), Gram-negative <code>eNTRY</code> flags, <code>QikProp</code> 3D ADMET, FDA monographs, ChEMBL boxed warnings, and <code>13</code> ClinicalTrials.gov trials.</li>
  <li><strong>Host-Directed Therapy &amp; Client-Side Batch Triage / ORA:</strong> Explore <code>32</code> Open Targets / HPA host immunomodulators, <code>60</code> enriched Human Reactome pathways, and <code>90</code> Europe PMC papers, or paste/drop any gene list to compute exact one-sided hypergeometric ORA enrichment (with BH-FDR) and export a self-contained <code>.ipynb</code> Jupyter verification notebook.</li>
</ul>""",
    },
    {
        "num": "5",
        "id": "mathematical-spec",
        "title": "Complete mathematical specification (Equations F1–F18)",
        "html": "DYNAMIC_FORMULAS_PLACEHOLDER",
    },
    {
        "num": "6",
        "id": "rest-api",
        "title": "Static REST JSON web services (api/v1/) and Python client",
        "html": """<p>All static endpoints under <code>api/v1/</code> are served with permissive GitHub Pages CORS headers and require zero authentication or API keys.</p>

<table class="wikitable">
  <thead>
    <tr>
      <th>Endpoint Path</th>
      <th>Format</th>
      <th>Contents &amp; Primary Schema</th>
    </tr>
  </thead>
  <tbody>
    <tr><td><a href="api/v1/index.json"><code>api/v1/index.json</code></a></td><td>JSON</td><td>Release metadata (<code>v1.5.0</code>), global counts, endpoint directory, and all 88 SQLite table schemas</td></tr>
    <tr><td><a href="api/v1/genes_compact.json"><code>api/v1/genes_compact.json</code></a></td><td>JSON</td><td>Columnar master catalogue of all <code>6,425</code> K96243 genes (locus, legacy tag, symbol, coordinates, priority, essentiality, flags)</td></tr>
    <tr><td><code>api/v1/genes/{BPS_RSxxxxx}.json</code></td><td>JSON</td><td><strong>Per-gene static REST endpoint for all 6,425 genes</strong> (e.g., <a href="api/v1/genes/BPS_RS26365.json"><code>api/v1/genes/BPS_RS26365.json</code></a>): 6-condition TPM, <i>B. mallei</i> CPM, 6-contrast DESeq2, UniProt biochemistry &amp; molecule processing, curated PubMed PMIDs, operon/island/orthology, variants, PDB/SiteMap/MM-GBSA/STRING</td></tr>
    <tr><td><a href="api/v1/atlas_umap.json"><code>api/v1/atlas_umap.json</code></a></td><td>JSON</td><td>212 Sample UMAP/PCA coordinates + QC + 6-axis adaptive scores + 18 BioProject methodologies + 3,000 Gene UMAP + 12 functional clusters</td></tr>
    <tr><td><a href="api/v1/de_contrasts.json"><code>api/v1/de_contrasts.json</code></a></td><td>JSON</td><td>Full 6-contrast DESeq2 statistics (<code>log2FC</code>, <code>padj</code>, per-contrast <code>baseMean</code>) across all <code>6,375</code> quantified genes</td></tr>
    <tr><td><a href="api/v1/enrichment_gsea.json"><code>api/v1/enrichment_gsea.json</code></a></td><td>JSON</td><td><code>2,904</code> GSEA results with leading-edge loci, <code>714</code> ssGSEA condition scores, <code>30</code> adaptive-axis tests, and unbiased BH-FDR module GO/KEGG ORA</td></tr>
    <tr><td><a href="api/v1/networks_operons.json"><code>api/v1/networks_operons.json</code></a></td><td>JSON</td><td>Co-expression hub edges, TF regulatory edges, <code>2,052</code> STRING PPI edges, <code>38</code> module summaries, and <code>145</code> genomic islands</td></tr>
    <tr><td><a href="api/v1/amr_variants.json"><code>api/v1/amr_variants.json</code></a></td><td>JSON</td><td><code>108</code> AMR-host dual-role profiles, <code>18</code> curated resistance mutations, <code>4</code> AMRFinderPlus hits, and <code>2,558</code> coding variants</td></tr>
    <tr><td><a href="api/v1/selectivity_mmgbsa.json"><code>api/v1/selectivity_mmgbsa.json</code></a></td><td>JSON</td><td><code>115</code> Prime MM-GBSA &amp; human <code>ATP5F1B</code> selectivity evaluations + <code>18</code> SiteMap pockets + <code>92</code> Glide SP poses + <code>333</code> RCSB PDBs</td></tr>
    <tr><td><a href="api/v1/qsar_sali.json"><code>api/v1/qsar_sali.json</code></a></td><td>JSON</td><td><code>40</code> QSAR benchmarks, <code>40</code> Tukey HSD tiers, <code>732</code> OOF/scaffold predictions, all <code>673</code> SALI cliffs, all <code>262</code> MMPA pairs, and ChEMBL bioactivities</td></tr>
    <tr><td><a href="api/v1/clinical_drugs.json"><code>api/v1/clinical_drugs.json</code></a></td><td>JSON</td><td><code>23</code> ClinicalTrials.gov records, <code>23</code> openFDA SPL labels, <code>29</code> RDKit CNS MPO / eNTRY profiles, <code>22</code> QikProp 3D ADMET records, and ChEMBL warnings</td></tr>
    <tr><td><a href="api/v1/openfda_labels.json"><code>api/v1/openfda_labels.json</code></a></td><td>JSON</td><td><code>23</code> official US FDA SPL drug labels (NDA/ANDA/BLA, Boxed Warnings, Indications, Microbiology, Top 5 FAERS adverse events, DailyMed links)</td></tr>
    <tr><td><a href="api/v1/host_hdt_lit.json"><code>api/v1/host_hdt_lit.json</code></a></td><td>JSON</td><td>Dual-RNA-seq top host/immune genes, <code>32</code> Open Targets / HPA HDT targets, <code>60</code> Reactome pathways, and <code>268</code> verified PubMed / Europe PMC papers</td></tr>
    <tr><td><a href="api/v1/BPS_Transcriptome_Atlas_gene_sets.gmt"><code>api/v1/BPS_Transcriptome_Atlas_gene_sets.gmt</code></a></td><td>GMT</td><td>Standard GSEA / Enrichr gene-set library covering in-host, TraDIS essential, Scorecard, CARD AMR, VFDB virulence, T3SS/T6SS, and modules</td></tr>
  </tbody>
</table>

<h3 id="api-quickstart">6.1 Command-line cURL &amp; zero-dependency Python client</h3>
<pre class="arch-code"><code># Fetch any single K96243 gene record directly over HTTPS (all 6,425 genes supported)
curl -s https://siddugayam.github.io/BPS_Transcriptome_Atlas/api/v1/genes/BPS_RS26365.json | python3 -m json.tool | head -n 30

# Run the bundled zero-dependency Python client
python3 examples/bps_atlas_client.py https://siddugayam.github.io/BPS_Transcriptome_Atlas/api/v1 BPS_RS26365</code></pre>""",
    },
]


def _render_formulas_html() -> str:
    blocks = []
    for f in FORMULA_CARDS:
        vars_rows = "".join(
            f"<li><span class='inline-katex' data-latex='{html_lib.escape(sym, quote=True)}'>{html_lib.escape(sym)}</span> &mdash; {html_lib.escape(desc)}</li>"
            for sym, desc in f["vars"]
        )
        cite_lbl, cite_url = f["cite"]
        blocks.append(f"""<div class="eq-spec-block" id="eq-{f['id']}">
  <div class="eq-spec-head">
    <span><strong>Equation {f['id']}.</strong> {html_lib.escape(f['title'])}</span>
    <span class="eq-spec-cat">{html_lib.escape(f['cat'])}</span>
  </div>
  <div class="arch-math" data-latex="{html_lib.escape(f['latex'], quote=True)}">$${html_lib.escape(f['latex'])}$$</div>
  <p>{html_lib.escape(f['desc'])}</p>
  <ul class="eq-spec-vars">{vars_rows}</ul>
  <div class="eq-spec-cite">Primary reference: <a href="{html_lib.escape(cite_url)}" target="_blank" rel="noopener">{html_lib.escape(cite_lbl)}</a></div>
</div>""")
    return "\n".join(blocks)


def build_manual_html() -> str:
    toc_items = []
    sec_blocks = []
    formulas_html = _render_formulas_html()

    for s in SECTIONS:
        toc_items.append(
            f'<li><a href="#{s["id"]}"><span class="tocnumber">{s["num"]}</span> {html_lib.escape(s["title"])}</a></li>'
        )
        body = formulas_html if s["html"] == "DYNAMIC_FORMULAS_PLACEHOLDER" else s["html"]
        sec_blocks.append(f"""<section class="wiki-sec" id="{s['id']}">
  <h2><span>{s['num']}. {html_lib.escape(s['title'])}</span><a class="sec-anchor" href="#{s['id']}" title="Section permalink">#</a></h2>
  {body}
</section>""")

    toc_joined = "\n        ".join(toc_items)
    sections_joined = "\n\n    ".join(sec_blocks)

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>BPS Transcriptome Atlas (v1.5.0) — Technical Manual &amp; Mathematical Specification</title>
<meta name="description" content="Comprehensive technical manual, KaTeX mathematical specification (Equations F1-F18), multi-modal denominators, and static REST JSON API v1 reference for BPS Transcriptome Atlas v1.5.0.">
<link rel="icon" type="image/svg+xml" href="data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 32 32'%3E%3Crect width='32' height='32' rx='8' fill='%23111315'/%3E%3Ccircle cx='11.5' cy='16' r='5' fill='%23009f4d'/%3E%3Ccircle cx='20.5' cy='16' r='5' fill='%2300709b'/%3E%3C/svg%3E">
<link rel="stylesheet" href="vendor/katex/katex.min.css">
<script src="vendor/katex/katex.min.js"></script>
<style>
  :root {{
    --arch-bg: #f4f6f9;
    --arch-sheet: #ffffff;
    --arch-ink: #1e293b;
    --arch-muted: #475569;
    --arch-blue: #00709b;
    --arch-border: #cbd5e1;
    --arch-code-bg: #f8fafc;
    --arch-code-border: #cbd5e1;
    --sans: -apple-system, BlinkMacSystemFont, "SF Pro Text", "Inter", "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
    --mono: "SF Mono", "JetBrains Mono", ui-monospace, Menlo, Consolas, monospace;
  }}
  * {{ box-sizing: border-box; }}
  html {{ -webkit-font-smoothing: antialiased; -moz-osx-font-smoothing: grayscale; scroll-behavior: smooth; }}
  body {{
    margin: 0;
    font-family: var(--sans);
    background: var(--arch-bg);
    color: var(--arch-ink);
    font-size: 14.2px;
    line-height: 1.62;
  }}
  a {{ color: var(--arch-blue); text-decoration: none; }}
  a:hover {{ text-decoration: underline; }}

  .arch-navbar {{
    position: sticky;
    top: 0;
    z-index: 40;
    background: #111315;
    color: #f8fafc;
    border-bottom: 3px solid var(--arch-blue);
  }}
  .arch-navbar-inner {{
    max-width: 1220px;
    margin: 0 auto;
    padding: 0 22px;
    min-height: 54px;
    display: flex;
    align-items: center;
    justify-content: space-between;
    flex-wrap: wrap;
    gap: 12px;
  }}
  .arch-brand {{
    display: inline-flex;
    align-items: center;
    gap: 9px;
    color: #ffffff;
    font-weight: 700;
    font-size: 15.5px;
    text-decoration: none;
  }}
  .arch-brand:hover {{ text-decoration: none; }}
  .arch-brand-badge {{
    font-family: var(--mono);
    font-size: 11px;
    font-weight: 600;
    background: rgba(0, 112, 155, 0.35);
    border: 1px solid rgba(125, 211, 252, 0.35);
    color: #bae6fd;
    padding: 2px 8px;
    border-radius: 999px;
  }}
  .arch-navlinks {{
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    gap: 6px;
    font-size: 12.8px;
  }}
  .arch-navlinks a {{
    color: #cbd5e1;
    padding: 5px 10px;
    border-radius: 6px;
    text-decoration: none;
  }}
  .arch-navlinks a:hover {{ background: rgba(255, 255, 255, 0.08); color: #ffffff; }}
  .arch-navlinks a.active-pill {{ background: var(--arch-blue); color: #ffffff; font-weight: 600; }}

  .wiki-wrap {{ max-width: 1220px; margin: 22px auto 48px; padding: 0 18px; }}
  .wiki-sheet {{
    background: var(--arch-sheet);
    border: 1px solid var(--arch-border);
    padding: 28px 34px 36px;
    box-shadow: 0 1px 4px rgba(15, 23, 42, 0.04);
  }}
  .wiki-title-row {{
    display: flex;
    justify-content: space-between;
    align-items: baseline;
    flex-wrap: wrap;
    gap: 12px;
    border-bottom: 2px solid #1e293b;
    padding-bottom: 10px;
    margin-bottom: 18px;
  }}
  .wiki-title-row h1 {{
    margin: 0;
    font-size: 25px;
    font-weight: 700;
    letter-spacing: -0.02em;
    color: #0f172a;
  }}
  .wiki-print-btn {{
    font-family: var(--sans);
    font-size: 12.5px;
    font-weight: 600;
    background: #ffffff;
    color: #1e293b;
    border: 1px solid #94a3b8;
    border-radius: 4px;
    padding: 5px 12px;
    cursor: pointer;
  }}
  .wiki-print-btn:hover {{ background: #f1f5f9; }}

  .arch-related {{
    float: right;
    width: 288px;
    margin: 0 0 16px 24px;
    background: #f9faff;
    border: 1px solid #cbd7e6;
    font-size: 12.8px;
  }}
  .arch-related-head {{
    background: #e6eff8;
    border-bottom: 1px solid #cbd7e6;
    padding: 7px 12px;
    font-weight: 700;
    color: #1b365d;
  }}
  .arch-related ul {{ margin: 0; padding: 8px 12px 10px 25px; }}
  .arch-related li {{ margin: 5px 0; }}

  .arch-toc {{
    display: inline-block;
    min-width: 340px;
    max-width: 100%;
    background: #f8fafd;
    border: 1px solid #cbd5e1;
    padding: 12px 18px;
    margin: 6px 0 20px;
    font-size: 13.3px;
  }}
  .arch-toc-title {{ font-weight: 700; margin-bottom: 6px; color: #0f172a; }}
  .arch-toc ul {{ list-style: none; margin: 0; padding: 0; }}
  .arch-toc li {{ margin: 4px 0; }}
  .tocnumber {{ color: #475569; font-family: var(--mono); font-size: 12px; margin-right: 6px; }}

  .wiki-sec {{ margin-top: 30px; clear: both; }}
  .wiki-sec h2 {{
    font-size: 20px;
    font-weight: 650;
    color: #0f172a;
    border-bottom: 1px solid #b8c2cc;
    padding-bottom: 5px;
    margin: 26px 0 12px;
    display: flex;
    align-items: baseline;
    justify-content: space-between;
  }}
  .sec-anchor {{ font-size: 14px; color: #94a3b8; opacity: 0.45; padding-left: 8px; }}
  .wiki-sec h2:hover .sec-anchor {{ opacity: 1; }}
  .wiki-sec h3 {{ font-size: 15.8px; font-weight: 700; color: #1e293b; margin: 18px 0 8px; }}

  code {{
    font-family: var(--mono);
    font-size: 12.4px;
    background: var(--arch-code-bg);
    border: 1px solid #e2e8f0;
    padding: 1px 5px;
    border-radius: 3px;
    color: #0f172a;
  }}
  pre.arch-code {{
    position: relative;
    background: var(--arch-code-bg);
    border: 1px solid var(--arch-code-border);
    border-left: 3px solid var(--arch-blue);
    padding: 12px 14px;
    overflow-x: auto;
    margin: 10px 0 14px;
    border-radius: 3px;
  }}
  pre.arch-code code {{
    background: transparent;
    border: none;
    padding: 0;
    font-size: 12.4px;
    line-height: 1.54;
    display: block;
  }}
  .copy-btn {{
    position: absolute;
    top: 7px;
    right: 8px;
    font-family: var(--sans);
    font-size: 11px;
    font-weight: 600;
    background: #ffffff;
    color: #334155;
    border: 1px solid #cbd5e1;
    border-radius: 3px;
    padding: 2px 8px;
    cursor: pointer;
  }}
  .copy-btn:hover {{ background: #e2e8f0; }}

  .arch-box {{
    margin: 14px 0;
    padding: 11px 15px;
    border: 1px solid transparent;
    border-left-width: 5px;
    font-size: 13.5px;
  }}
  .arch-box p {{ margin: 5px 0 0; }}
  .arch-box-title {{ font-weight: 700; font-size: 13.5px; }}
  .arch-warning {{ background: #fdf2f2; border-color: #f1c4c4; border-left-color: #cc2929; }}
  .arch-warning .arch-box-title {{ color: #991b1b; }}
  .arch-note {{ background: #eaf4fc; border-color: #bcd9f2; border-left-color: #2b80cf; }}
  .arch-note .arch-box-title {{ color: #15538c; }}

  table.wikitable {{
    width: 100%;
    border-collapse: collapse;
    margin: 12px 0 16px;
    font-size: 13.1px;
    background: #ffffff;
    font-variant-numeric: tabular-nums;
  }}
  table.wikitable th, table.wikitable td {{
    border: 1px solid #cbd5e1;
    padding: 7px 10px;
    text-align: left;
    vertical-align: top;
  }}
  table.wikitable th {{ background: #eef3f8; color: #0f172a; font-weight: 700; }}
  table.wikitable tr:nth-child(even) td {{ background: #fafcfe; }}

  .arch-svg-fig {{
    margin: 16px 0 18px;
    background: #ffffff;
    border: 1px solid #cbd5e1;
    padding: 12px 14px;
  }}
  .arch-svg-cap {{ margin-top: 8px; font-size: 12.5px; color: var(--arch-muted); }}

  .eq-spec-block {{
    border: 1px solid #dbe3ec;
    background: #ffffff;
    padding: 14px 18px;
    margin: 12px 0;
    border-radius: 4px;
  }}
  .eq-spec-head {{
    display: flex;
    justify-content: space-between;
    align-items: center;
    flex-wrap: wrap;
    gap: 8px;
    margin-bottom: 8px;
    font-size: 14px;
  }}
  .eq-spec-cat {{
    font-family: var(--mono);
    font-size: 11px;
    color: var(--arch-blue);
    background: #eaf4fc;
    padding: 2px 8px;
    border-radius: 999px;
  }}
  .arch-math {{
    background: #f8fafc;
    border: 1px solid #e2e8f0;
    padding: 10px 14px;
    margin: 8px 0 10px;
    overflow-x: auto;
    text-align: center;
  }}
  .eq-spec-vars {{ margin: 6px 0 8px; padding-left: 20px; font-size: 13px; color: #334155; }}
  .eq-spec-vars li {{ margin: 3px 0; }}
  .eq-spec-cite {{ font-size: 12px; color: var(--arch-muted); border-top: 1px solid #eef2f6; padding-top: 6px; }}

  .wiki-footer {{
    margin-top: 34px;
    padding-top: 14px;
    border-top: 1px solid #cbd5e1;
    font-size: 12.5px;
    color: var(--arch-muted);
    display: flex;
    justify-content: space-between;
    flex-wrap: wrap;
    gap: 8px;
  }}
  @media (max-width: 860px) {{
    .arch-related {{ float: none; width: 100%; margin: 0 0 16px 0; }}
    .wiki-sheet {{ padding: 18px 16px 28px; }}
  }}
  @media print {{
    body {{ background: #ffffff; font-size: 11pt; }}
    .arch-navbar, .wiki-print-btn, .copy-btn {{ display: none !important; }}
    .wiki-wrap {{ max-width: 100%; margin: 0; padding: 0; }}
    .wiki-sheet {{ border: none; padding: 0; box-shadow: none; }}
    .eq-spec-block, .arch-box {{ break-inside: avoid; page-break-inside: avoid; }}
  }}
</style>
</head>
<body>

<header class="arch-navbar">
  <div class="arch-navbar-inner">
    <a class="arch-brand" href="index.html">
      <span>BPS Transcriptome Atlas</span>
      <span class="arch-brand-badge">v1.5.0 Manual</span>
    </a>
    <nav class="arch-navlinks" aria-label="Manual navigation">
      <a href="index.html">&larr; Interactive Workbench</a>
      <a href="manual.html" class="active-pill">Technical Manual</a>
      <a href="index.html#tab=docs">KaTeX Equations (F1&ndash;F18)</a>
      <a href="api/v1/index.json" target="_blank" rel="noopener">REST API v1</a>
      <a href="https://drive.google.com/drive/folders/1Ydozb6S0UQMJqrKxLtBcCmOgWrFVK-Gn" target="_blank" rel="noopener">Full SQLite / Parquet Release</a>
      <a href="https://github.com/siddugayam/BPS_Transcriptome_Atlas" target="_blank" rel="noopener">GitHub</a>
    </nav>
  </div>
</header>

<main class="wiki-wrap">
  <article class="wiki-sheet">
    <div class="wiki-title-row">
      <h1>BPS Transcriptome Atlas (v1.5.0): Technical &amp; Mathematical Manual</h1>
      <button class="wiki-print-btn" onclick="window.print()">Print / Save PDF</button>
    </div>

    <aside class="arch-related" aria-label="Interactive quick links">
      <div class="arch-related-head">Interactive Deep-Link Demos</div>
      <ul>
        <li><a href="index.html#gene=BPS_RS26365">3D Docked Pose: <code>sctN</code> (#1 T3SS ATPase)</a></li>
        <li><a href="index.html#gene=BPS_RS23870">3D Co-Crystal &amp; T147A: <code>penA</code> (<code>3W4P</code> / <code>9JSE</code>)</a></li>
        <li><a href="index.html#gene=BPS_RS27105">Foldseek Dark-Matter: <code>bsaT</code></a></li>
        <li><a href="index.html#tab=atlases">212-Run Sample &amp; 12-Cluster Gene UMAPs</a></li>
        <li><a href="index.html#tab=de">6-Contrast Volcano / MA &amp; GSEA</a></li>
        <li><a href="index.html#tab=networks">3-Layer Networks, Operons &amp; AMR</a></li>
        <li><a href="index.html#tab=selectivity">MM-GBSA vs. Human <code>ATP5F1B</code> &amp; SALI</a></li>
        <li><a href="index.html#tab=clinical">2D RDKit CNS MPO &amp; Client-Side ORA</a></li>
        <li><a href="examples/bps_atlas_client.py" download>Download Python REST Client (<code>.py</code>)</a></li>
        <li><a href="api/v1/BPS_Transcriptome_Atlas_gene_sets.gmt" download>Download K96243 Gene Sets (<code>.gmt</code>)</a></li>
      </ul>
    </aside>

    <p>Authoritative technical manual and mathematical specification for the <strong>BPS Transcriptome Atlas (<code>v1.5.0</code>)</strong> web workbench, 86-table SQLite database, Schrödinger 3D selectivity counter-screen, scaffold-split ChEMBL QSAR/MMPA suite, and static <code>/api/v1/</code> JSON endpoints.</p>

    <nav class="arch-toc" aria-label="Table of contents">
      <div class="arch-toc-title">Contents</div>
      <ul>
        {toc_joined}
      </ul>
    </nav>

    {sections_joined}

    <footer class="wiki-footer">
      <span><strong>BPS Transcriptome Atlas (v1.5.0)</strong> &middot; <i>Burkholderia pseudomallei</i> K96243 &middot; Code: <code>MIT</code> &middot; Data: <code>CC BY 4.0</code></span>
      <span>Repository: <a href="https://github.com/siddugayam/BPS_Transcriptome_Atlas" target="_blank" rel="noopener">github.com/siddugayam/BPS_Transcriptome_Atlas</a></span>
    </footer>
  </article>
</main>

<script>
document.querySelectorAll('pre.arch-code').forEach(function(pre) {{
  var btn = document.createElement('button');
  btn.className = 'copy-btn';
  btn.type = 'button';
  btn.textContent = 'Copy';
  btn.onclick = function() {{
    var code = pre.querySelector('code');
    if (!code || !navigator.clipboard) return;
    navigator.clipboard.writeText(code.innerText).then(function() {{
      btn.textContent = 'Copied';
      setTimeout(function() {{ btn.textContent = 'Copy'; }}, 1400);
    }});
  }};
  pre.appendChild(btn);
}});
window.addEventListener('DOMContentLoaded', function() {{
  if (window.katex) {{
    document.querySelectorAll('.arch-math').forEach(function(el) {{
      var raw = el.getAttribute('data-latex') || el.textContent.trim();
      try {{
        window.katex.render(raw, el, {{ displayMode: true, throwOnError: false }});
      }} catch (e) {{}}
    }});
    document.querySelectorAll('.inline-katex').forEach(function(el) {{
      var raw = el.getAttribute('data-latex') || el.textContent.trim();
      try {{
        window.katex.render(raw, el, {{ displayMode: false, throwOnError: false }});
      }} catch (e) {{}}
    }});
  }}
}});
</script>
</body>
</html>
"""


def write_manual_files(site_dir: str) -> None:
    os.makedirs(site_dir, exist_ok=True)
    html_out = os.path.join(site_dir, "manual.html")
    content = build_manual_html()
    with open(html_out, "w", encoding="utf-8") as f:
        f.write(content)
    print(f"Wrote {html_out} ({len(content):,} bytes)")
