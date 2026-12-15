#!/usr/bin/env python3
"""portal_ui_html.py — Complete semantic HTML5 markup across all 7 multi-panel
research tabs for BPS Transcriptome Atlas (v1.4.0)."""

PORTAL_BODY_HTML = r"""
<a class="skip-link" href="#main-workspace">Skip to main workbench</a>

<!-- Sticky Blurred Top Navigation Bar -->
<header class="topbar">
  <div class="wrap topbar-inner">
    <a class="brand" href="#tab=explorer" onclick="switchTab('tab-explorer', document.getElementById('btn-tab-explorer')); return false;">
      <span class="brand-dot"></span>
      <span>BPS Transcriptome Atlas</span>
      <span class="ver-pill">v1.5.0</span>
    </a>

    <nav class="nav-tabs" aria-label="Atlas sections">
      <button class="nav-tab active" id="btn-tab-explorer" onclick="switchTab('tab-explorer', this)">Explorer &amp; 3D</button>
      <button class="nav-tab" id="btn-tab-atlases" onclick="switchTab('tab-atlases', this)">UMAP Atlases</button>
      <button class="nav-tab" id="btn-tab-de" onclick="switchTab('tab-de', this)">DE &amp; Pathways</button>
      <button class="nav-tab" id="btn-tab-networks" onclick="switchTab('tab-networks', this)">Networks &amp; AMR</button>
      <button class="nav-tab" id="btn-tab-selectivity" onclick="switchTab('tab-selectivity', this)">Selectivity &amp; QSAR</button>
      <button class="nav-tab" id="btn-tab-clinical" onclick="switchTab('tab-clinical', this)">Clinical &amp; ORA</button>
      <button class="nav-tab" id="btn-tab-docs" onclick="switchTab('tab-docs', this)">Math, SQL &amp; API</button>
    </nav>

    <div class="top-links">
      <a href="manual.html" target="_blank" rel="noopener" title="Open ArchWiki-style KaTeX Technical Manual">Manual</a>
      <a href="https://drive.google.com/drive/folders/1Ydozb6S0UQMJqrKxLtBcCmOgWrFVK-Gn" target="_blank" rel="noopener" title="Download 190 MB SQLite DB &amp; Parquet Mirrors">Data</a>
      <a href="https://github.com/siddugayam/BPS_Transcriptome_Atlas" target="_blank" rel="noopener">GitHub</a>
    </div>
  </div>
</header>

<!-- Dedicated Sub-Header Row: Synced Public Cross-References -->
<div class="public-bar no-print" role="region" aria-label="External public database cross-references">
  <div class="wrap public-bar-inner">
    <div class="pub-left">
      <span>Active Locus Cross-Refs:</span>
      <span id="pubbar-locus-pill" class="pill pill-info mono">BPS_RS26365 · sctN</span>
    </div>
    <div class="pub-links" id="public-datasets-links"></div>
  </div>
</div>

<!-- Centered Omni-Search Hero -->
<section class="search-hero">
  <div class="wrap">
    <div class="hero-kicker">
      <em>Burkholderia pseudomallei</em> K96243 Multi-Omics, 3D Human Counter-Screen Selectivity, Scaffold-Split QSAR &amp; Melioidosis Translational Server
    </div>
    <div class="search-shell">
      <div class="search-box">
        <svg class="search-icon" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" aria-hidden="true">
          <circle cx="11" cy="11" r="7"></circle>
          <line x1="20" y1="20" x2="16.35" y2="16.35"></line>
        </svg>
        <input type="text" id="global-search" autocomplete="off" aria-label="Omni-search genes, legacy tags, drugs, PDBs, trials, BioProjects, or equations" placeholder="Search 6,425 genes (BPS_RS26365, BPSS1394, sctN, penA), PDB (9JSE), drug, or formula (F16)..." oninput="updateSearchSuggestions(this.value)" onfocus="updateSearchSuggestions(this.value)" onkeydown="handleSearchKey(event)">
        <span class="search-kbd">&#8984;K</span>
      </div>
      <div id="suggest-menu" class="suggest-menu" role="listbox"></div>
    </div>

    <div class="quick-row">
      <button class="chip" onclick="jumpToGene('BPS_RS26365','CB-5083')">sctN (#1 T3SS · Dscore 1.18)</button>
      <button class="chip" onclick="jumpToGene('BPS_RS23870','Avibactam')">penA (3W4P / 9JSE · T147A)</button>
      <button class="chip" onclick="jumpToGene('BPS_RS27110','INP0007')">bsaS (Bsa T3SS-3 ATPase)</button>
      <button class="chip" onclick="jumpToGene('BPS_RS19195','CB-5083')">tssH (T6SS-1 ClpV)</button>
      <button class="chip" onclick="jumpToGene('BPS_RS27565')">sctV (#1 Priority 75.7)</button>
      <button class="chip" onclick="switchTab('tab-atlases')">212-Run &amp; Gene UMAPs</button>
      <button class="chip" onclick="switchTab('tab-selectivity'); switchSub('sel-sub','sel-mmgbsa',document.getElementById('seg-sel-mmgbsa'))">MM-GBSA vs ATP5F1B</button>
      <button class="chip" onclick="switchTab('tab-clinical'); switchSub('clin-sub','clin-batch',document.getElementById('seg-clin-batch'))">Batch Triage &amp; Exact ORA</button>
    </div>

    <div class="stat-ribbon">
      <span data-term="kpi_samples"><strong id="kpi-n-samples">212</strong> RNA-seq runs (18 studies)</span>
      <span data-term="kpi_genes"><strong id="kpi-n-genes">6,425</strong> K96243 loci</span>
      <span data-term="kpi_essential"><strong id="kpi-n-ess">501</strong> TraDIS essential (PMC3950516)</span>
      <span data-term="kpi_mmgbsa"><strong id="kpi-n-mmgbsa">115</strong> MM-GBSA poses</span>
      <span data-term="kpi_qsar"><strong id="kpi-n-qsar">183</strong> ChEMBL QSAR cmpds</span>
      <span data-term="kpi_pdb"><strong id="kpi-n-pdb">333</strong> RCSB PDBs</span>
      <span data-term="kpi_clinical"><strong id="kpi-n-trials">23</strong> clinical trials</span>
      <span><strong id="kpi-n-fda">23</strong> FDA drug labels</span>
      <span><strong id="kpi-n-lit">268</strong> PubMed papers</span>
      <span><strong>32</strong> HDT targets</span>
    </div>

    <div class="stat-ribbon" style="margin-top:5px;font-size:0.72rem;gap:14px;">
      <span><strong>Open Licence:</strong> <a href="https://github.com/siddugayam/BPS_Transcriptome_Atlas/blob/main/LICENSE" target="_blank" rel="noopener">MIT (Code)</a> &middot; <a href="https://creativecommons.org/licenses/by/4.0/" target="_blank" rel="noopener">CC BY 4.0 (Data)</a></span>
      <span>Zero-Server Client-Side Analytics &middot; Bundled <code>3Dmol.js</code> + <code>KaTeX</code> + <code>RDKit SVGs</code></span>
      <span><a href="api/v1/BPS_Transcriptome_Atlas_gene_sets.gmt" download>&#8681; Gene Sets (<code>.gmt</code>)</a> &middot; <a href="examples/bps_atlas_client.py" download>&#8681; Python API Client (<code>.py</code>)</a></span>
      <span><a href="manual.html" target="_blank" rel="noopener" style="color:var(--emerald);font-weight:600;">Technical &amp; Mathematical Manual &rarr;</a></span>
    </div>
  </div>
</section>

<!-- MAIN 7-TAB WORKSPACE -->
<main id="main-workspace" class="workspace">
  <div class="wrap">

    <!-- ================================================================
         TAB 1: GENE, DOMAIN, OPERON & 3D DOCKED POSE EXPLORER
         ================================================================ -->
    <section id="tab-explorer" class="panel active">
      <div class="card">
        <div class="card-head">
          <div style="display:flex;align-items:center;gap:9px;flex-wrap:wrap;">
            <div class="step-group" title="Step along chromosomal gene order (1..6,425) with ‹ / ›">
              <button class="step-btn" onclick="stepGeneOrder(-1)" aria-label="Previous chromosomal locus">&lsaquo;</button>
              <input type="text" class="ctrl-input mono" id="exp-locus-input" value="BPS_RS26365" style="width:142px;border:none;border-left:1px solid var(--line-soft);border-right:1px solid var(--line-soft);border-radius:0;font-weight:600;" onkeydown="if(event.key==='Enter')selectGene(this.value)">
              <button class="step-btn" onclick="stepGeneOrder(1)" aria-label="Next chromosomal locus">&rsaquo;</button>
            </div>
            <select id="exp-quick-tier" onchange="renderQuickGenePicker()" aria-label="Filter gene quick-list">
              <option value="TOP">Top &amp; Flagship Targets</option>
              <option value="DOCKED">Offline 3D Bundled Targets</option>
              <option value="ESSENTIAL">TraDIS Essential (501)</option>
              <option value="AMR">CARD AMR &amp; Dual-Role (108)</option>
              <option value="PDB">Experimental PDB Loci (122)</option>
              <option value="DARK">Predicted Dark-Matter (1,456)</option>
            </select>
            <select id="exp-gene-select" onchange="selectGene(this.value)" style="max-width:268px;font-weight:600;white-space:nowrap;overflow:hidden;text-overflow:ellipsis;" aria-label="Select locus"></select>
            <span id="gd-badges" style="display:inline-flex;gap:5px;flex-wrap:wrap;"></span>
          </div>
          <div style="display:flex;gap:7px;align-items:center;flex-wrap:wrap;">
            <button class="btn-subtle" onclick="copyCurrentGeneLink(this)">Copy Deep Link</button>
            <button class="btn-subtle" onclick="downloadContainerSVG('gene-track-svg-wrap','BPS_Domain_Operon_Track.svg')">Track SVG</button>
            <button class="btn-subtle" onclick="window.print()">Print Report</button>
            <button class="guide-btn" onclick="openGuideDrawer('explorer')">&#9432; How this works</button>
          </div>
        </div>

        <!-- Dual SVG Biological Track: (A) Protein Domains / Pocket / Variants + (B) Chromosomal Operon & Island Neighbourhood -->
        <div id="gene-track-svg-wrap" class="svg-track"></div>

        <!-- Split 3D Receptor / Docked Pose Stage + Full-Genome Gene Scorecard -->
        <div class="workbench" id="explorer-workbench">
          <div class="vp-shell">
            <div class="vp-bar">
              <div class="vp-row">
                <div class="vp-selects">
                  <select id="mol3d-struct-sel" onchange="onChange3DStructure()" aria-label="3D structure source"></select>
                  <select id="mol3d-pose-sel" onchange="refresh3DScene()" aria-label="Docked ligand pose"></select>
                  <select id="mol3d-color" onchange="refresh3DScene()" aria-label="Receptor coloring">
                    <option value="plddt">Color: pLDDT / B-factor</option>
                    <option value="domain">Color: InterPro Domains</option>
                    <option value="pocket">Color: Binding Pocket</option>
                    <option value="spectrum">Color: N&rarr;C Rainbow</option>
                  </select>
                </div>
                <button class="vp-btn" id="btn-3d-expand" onclick="toggleTheatre3D()" title="Toggle theatre full-width 3D stage">Expand &#10530;</button>
              </div>
              <div class="vp-row">
                <div class="vp-actions">
                  <button class="vp-btn" onclick="zoomToPocket3D()">Pocket Focus</button>
                  <button class="vp-btn" onclick="resetFull3D()">Full Receptor</button>
                  <button class="vp-btn active-vp" id="btn-3d-contacts" onclick="toggleContacts3D()">Contacts &amp; H-Bonds</button>
                  <button class="vp-btn" id="btn-3d-surf" onclick="toggleSurface3D()">Surface</button>
                  <button class="vp-btn" id="btn-3d-2dmap" onclick="toggleContactMap2D()">2D C&alpha; Map</button>
                  <button class="vp-btn" id="btn-3d-human" onclick="loadHumanCounterScreen3D()" title="Inspect Human Mitochondrial ATP5F1B (P06576) Counter-Screen Pose">vs Human ATP5F1B</button>
                  <button class="vp-btn" id="btn-3d-spin" onclick="toggleSpin3D()">Spin</button>
                  <button class="vp-btn" onclick="download3DPNG()">PNG</button>
                  <button class="vp-btn" onclick="downloadActivePoseSDF()">PDB/SDF</button>
                </div>
              </div>
            </div>
            <div class="mol3d-stage">
              <div class="mol3d-hud" id="mol3d-hud">Loading 3D structure...</div>
              <div class="contact-hud" id="contact-hud">
                <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:5px;color:#e8eaed;font-size:10.5px;font-family:var(--mono);">
                  <span>2D C&alpha; Packing (&le;24 &Aring;)</span>
                  <button onclick="toggleContactMap2D()" style="border:none;background:none;color:#9aa0a6;cursor:pointer;font-size:14px;line-height:1;">&times;</button>
                </div>
                <canvas id="contact-canvas" width="190" height="190" style="width:190px;height:190px;border-radius:6px;cursor:crosshair;display:block;background:#111315;" onclick="handleContactCanvasClick(event)" title="Click matrix to focus residue in 3D"></canvas>
                <div style="display:flex;justify-content:space-between;margin-top:4px;font-size:9.5px;color:#9aa0a6;font-family:var(--mono);">
                  <span>N-term</span><span style="color:#38bdf8;">0&ndash;24 &Aring;</span><span id="contact-max-lbl">C-term</span>
                </div>
              </div>
              <div id="mol3d-canvas" style="width:100%;height:100%;position:relative;"></div>
              <div class="mol3d-legend" id="mol3d-legend">
                <span><i class="swatch" style="background:#0053d6;"></i>pLDDT &ge;90</span>
                <span><i class="swatch" style="background:#65cbf3;"></i>70&ndash;90</span>
                <span><i class="swatch" style="background:#ffdb13;"></i>50&ndash;70</span>
                <span><i class="swatch" style="background:#10b981;"></i>Docked / Co-Crystal Ligand</span>
                <span><i class="swatch" style="background:#f59e0b;"></i>4.5 &Aring; Pocket Shell</span>
                <span><i class="swatch" style="background:#ef4444;"></i>Polar Contact (&le;3.5 &Aring;)</span>
              </div>
            </div>
          </div>

          <div class="scorecard" id="gene-scorecard-panel"></div>
        </div>
      </div>

      <!-- Segmented Sub-Views Below 3D Workbench -->
      <div class="view-bar">
        <div class="seg-group">
          <button class="seg-btn active" id="seg-exp-evidence" onclick="switchSub('exp-sub','exp-evidence',this)">Multi-Evidence, Regulation, PDB &amp; GO/KEGG</button>
          <button class="seg-btn" id="seg-exp-exprdeep" onclick="switchSub('exp-sub','exp-exprdeep',this); renderGeneDeepExpression();">18-Study Expression &amp; 212-Run Co-Expression Scatter</button>
          <button class="seg-btn" id="seg-exp-compare" onclick="switchSub('exp-sub','exp-compare',this); renderCompareGenes();">Compare Genes Heatmap (2&ndash;20)</button>
          <button class="seg-btn" id="seg-exp-variants" onclick="switchSub('exp-sub','exp-variants',this); renderCodingVariants();">Expressed Coding Variants (2,558)</button>
          <button class="seg-btn" id="seg-exp-catalogue" onclick="switchSub('exp-sub','exp-catalogue',this); renderFullGeneCatalogue();">Browse All 6,425 Genes</button>
        </div>
      </div>

      <div id="exp-evidence" class="subpanel exp-sub active">
        <div class="card" id="exp-evidence-card"></div>
      </div>

      <div id="exp-exprdeep" class="subpanel exp-sub">
        <div class="grid-2">
          <div class="card">
            <div class="card-head">
              <div>
                <h2 id="deep-study-title">Per-Study Expression Distribution Across All 18 SRA/ENA BioProjects (212 Runs)</h2>
                <div class="meta-note">IQR boxes (Q25&ndash;Q75), P10&ndash;P90 whiskers, median bar, and all 212 individual RNA-seq libraries grouped by BioProject &amp; experimental perturbation</div>
              </div>
              <select id="deep-expr-scale" onchange="renderGeneDeepExpression()" aria-label="Study expression scale">
                <option value="log2">Scale: log₂(TPM + 1)</option>
                <option value="linear">Scale: Linear TPM</option>
              </select>
            </div>
            <div id="deep-study-boxplot-wrap" class="svg-track"></div>
          </div>

          <div class="card">
            <div class="card-head">
              <div>
                <h2 id="deep-coexpr-title">212-Run Gene-vs-Gene Co-Expression Regression Scatter</h2>
                <div class="meta-note">Pairwise transcriptomic correlation across all 212 libraries with ordinary least-squares fit, Pearson <i>r</i>, and Spearman <i>&rho;</i></div>
              </div>
            </div>
            <div class="controls">
              <label style="font-size:0.78rem;font-weight:600;color:var(--ink-2);">Partner Locus / Symbol:</label>
              <input type="text" class="ctrl-input mono" id="coexpr-partner-input" value="sctV" style="width:140px;" onkeydown="if(event.key==='Enter')renderGeneDeepExpression()">
              <button class="btn-subtle" onclick="renderGeneDeepExpression()">Plot Pair</button>
              <div id="coexpr-quick-partners" style="display:inline-flex;gap:4px;flex-wrap:wrap;"></div>
            </div>
            <div id="deep-coexpr-scatter-wrap" class="svg-track"></div>
          </div>
        </div>
      </div>

      <div id="exp-compare" class="subpanel exp-sub">
        <div class="card">
          <div class="card-head">
            <div>
              <h2>Side-by-Side Multi-Gene Condition Expression &amp; <i>B. mallei</i> Comparison</h2>
              <div class="meta-note">Compare any 2&ndash;20 K96243 genes across all 6 transcriptomic condition states (mean TPM) plus clonal sibling <i>B. mallei</i> mean CPM</div>
            </div>
            <div style="display:flex;gap:7px;flex-wrap:wrap;">
              <button class="btn-subtle" onclick="loadComparePreset('atpases')">Preset: Virulence ATPases</button>
              <button class="btn-subtle" onclick="loadComparePreset('operon')">Preset: Active Gene Operon</button>
              <button class="btn-subtle" onclick="loadComparePreset('amr')">Preset: PenA &amp; RND Efflux</button>
              <button class="btn-subtle" onclick="exportCompareCSV()">Export CSV</button>
            </div>
          </div>
          <div class="controls">
            <input type="text" class="ctrl-input mono" id="cmp-genes-input" style="flex:1;min-width:280px;" value="sctN, sctV, bsaS, bsaT, tssH, tssL, tssI, penA, amrB, oprM" placeholder="Comma or space separated locus tags / symbols..." oninput="renderCompareGenes()">
            <select id="cmp-scale" onchange="renderCompareGenes()" aria-label="Expression scale">
              <option value="log2">Scale: log₂(TPM + 1)</option>
              <option value="zscore">Scale: Z-Score per Gene</option>
              <option value="raw">Scale: Raw Mean TPM</option>
            </select>
            <button class="btn-subtle" onclick="addActiveGeneToCompare()">+ Add Active Gene</button>
          </div>
          <div id="cmp-heatmap-wrap" class="svg-track"></div>
          <div class="table-wrap" id="cmp-table-wrap"></div>
        </div>
      </div>

      <div id="exp-variants" class="subpanel exp-sub">
        <div class="card">
          <div class="card-head">
            <div>
              <h2>Expressed RNA-seq Coding &amp; Resistance Variants (2,558 Calls Across 171 High-Coverage Runs)</h2>
              <div class="meta-note">Translated amino-acid substitutions in drug-target and CARD AMR loci &middot; Matches to PubMed-curated clinical resistance mutations are highlighted</div>
            </div>
            <span class="meta-note" id="var-count-note"></span>
          </div>
          <div class="controls">
            <input type="search" class="ctrl-input" id="var-search" placeholder="Filter by gene, symbol, AA change (e.g. T153A, T147A, penA)..." style="min-width:260px;" oninput="renderCodingVariants()">
            <select id="var-effect-filter" onchange="renderCodingVariants()">
              <option value="ALL">All variant effects</option>
              <option value="KNOWN">Matches Known Clinical Resistance Mutation</option>
              <option value="missense">Missense only</option>
              <option value="nonsense">Nonsense / Premature Stop</option>
              <option value="AMR">CARD AMR Genes only</option>
              <option value="ACTIVE">Current Active Gene only</option>
            </select>
            <button class="btn-subtle" onclick="exportVariantsCSV()">Export Filtered CSV</button>
          </div>
          <div class="table-wrap">
            <table id="variants-table">
              <thead>
                <tr>
                  <th class="sortable" onclick="sortTableBy('variants-table',0,'str')">Gene</th>
                  <th class="sortable" onclick="sortTableBy('variants-table',1,'str')">Symbol</th>
                  <th class="sortable" onclick="sortTableBy('variants-table',2,'str')">Coord (Chr:Pos Ref&gt;Alt)</th>
                  <th class="sortable" onclick="sortTableBy('variants-table',3,'str')">AA Change</th>
                  <th class="sortable" onclick="sortTableBy('variants-table',4,'str')">Effect</th>
                  <th class="sortable" onclick="sortTableBy('variants-table',5,'num')">Alt Runs (AC/AN)</th>
                  <th class="sortable" onclick="sortTableBy('variants-table',6,'str')">AMR / Clinical Match</th>
                  <th>Product</th>
                </tr>
              </thead>
              <tbody id="variants-tbody"></tbody>
            </table>
          </div>
        </div>
      </div>

      <div id="exp-catalogue" class="subpanel exp-sub">
        <div class="card">
          <div class="card-head">
            <div>
              <h2>Complete K96243 Genome Catalogue (6,425 Annotated Loci)</h2>
              <div class="meta-note">Click any row to load its 3D receptor/pose, domain/operon track, 6-condition TPM profile, and 6-contrast DESeq2 signature</div>
            </div>
            <button class="btn-subtle" onclick="exportGeneCatalogueCSV()">Export Filtered CSV</button>
          </div>
          <div class="controls">
            <input type="search" class="ctrl-input" id="cat-search" placeholder="Filter 6,425 genes by locus, legacy BPSL/BPSS, symbol, product, EC, UniProt, PDB..." style="flex:1;min-width:260px;" oninput="renderFullGeneCatalogue()">
            <select id="cat-filter" onchange="renderFullGeneCatalogue()">
              <option value="ALL">All 6,425 loci</option>
              <option value="Top">Scorecard: Top (&gt;65.0)</option>
              <option value="Strong">Scorecard: Strong (45.1&ndash;65.0)</option>
              <option value="Moderate">Scorecard: Moderate (25.1&ndash;45.0)</option>
              <option value="ESS">TraDIS Essential (501)</option>
              <option value="VIR">VFDB Virulence</option>
              <option value="AMR">CARD AMR (104)</option>
              <option value="PATH">Pathogenicity Candidates (Bm+ / Bt&minus;)</option>
              <option value="PDB">Experimental PDB (122)</option>
            </select>
            <span class="meta-note" id="cat-count-lbl"></span>
          </div>
          <div class="table-wrap">
            <table id="cat-table">
              <thead>
                <tr>
                  <th class="sortable" onclick="sortTableBy('cat-table',0,'str')">Locus</th>
                  <th class="sortable" onclick="sortTableBy('cat-table',1,'str')">Legacy</th>
                  <th class="sortable" onclick="sortTableBy('cat-table',2,'str')">Symbol</th>
                  <th>Product</th>
                  <th class="sortable" data-term="target_priority" onclick="sortTableBy('cat-table',4,'num')">Priority</th>
                  <th class="sortable" onclick="sortTableBy('cat-table',5,'str')">Tier</th>
                  <th class="sortable" data-term="host_lfc" onclick="sortTableBy('cat-table',6,'num')">Host log₂FC</th>
                  <th class="sortable" data-term="tpm_norm" onclick="sortTableBy('cat-table',7,'num')">Mouse TPM</th>
                  <th>Flags</th>
                </tr>
              </thead>
              <tbody id="cat-tbody"></tbody>
            </table>
          </div>
        </div>
      </div>
    </section>

    <!-- ================================================================
         TAB 2: SAMPLE UMAP (212 RUNS) & GENE CO-EXPRESSION UMAP (12 CLUSTERS)
         ================================================================ -->
    <section id="tab-atlases" class="panel">
      <div class="view-bar">
        <div class="seg-group">
          <button class="seg-btn active" id="seg-atl-samples" onclick="switchSub('atl-sub','atl-samples',this); renderSampleAtlas();">Sample UMAP / PCA (212 Runs)</button>
          <button class="seg-btn" id="seg-atl-genes" onclick="switchSub('atl-sub','atl-genes',this); renderGeneAtlas();">Gene Co-Expression UMAP (3,000 HVGs &middot; 12 Clusters)</button>
          <button class="seg-btn" id="seg-atl-adaptive" onclick="switchSub('atl-sub','atl-adaptive',this); renderAdaptiveAxes();">6-Axis Adaptive States</button>
          <button class="seg-btn" id="seg-atl-studies" onclick="switchSub('atl-sub','atl-studies',this); renderStudiesAndInHost();">18 BioProjects &amp; In-Host Programme (2,515)</button>
        </div>
        <button class="guide-btn" onclick="openGuideDrawer('atlases')">&#9432; How this works</button>
      </div>

      <div id="atl-samples" class="subpanel atl-sub active">
        <div class="grid-2">
          <div class="card">
            <div class="card-head">
              <div>
                <h2>Transcriptome Manifold of 212 <i>B. pseudomallei</i> RNA-seq Runs</h2>
                <div class="meta-note">Built over <code>limma</code> study-batch-corrected <code>VST</code> (top 2,000 HVGs &rarr; 50-PC SVD &rarr; UMAP &amp; K-Means k=8, silhouette 0.38)</div>
              </div>
            </div>
            <div class="dyn-ctrl-strip">
              <label>Embedding:
                <select id="sa-coords" onchange="renderSampleAtlas()">
                  <option value="umap">2D UMAP (UMAP1 &times; UMAP2)</option>
                  <option value="pca12">PCA (PC1 &times; PC2)</option>
                  <option value="pca13">PCA (PC1 &times; PC3)</option>
                </select>
              </label>
              <label>Color By:
                <select id="sa-color" onchange="renderSampleAtlas()">
                  <option value="Study_Class">Condition (6 States)</option>
                  <option value="GENE_TPM">Gene Expression: log₂(TPM+1)</option>
                  <option value="QC_Tier">QC Tier (A&ndash;D)</option>
                  <option value="Atlas_Cluster">Atlas Cluster (k=8)</option>
                  <option value="study_accession">BioProject (18 Studies)</option>
                  <option value="Secretion">Adaptive Axis: Secretion</option>
                  <option value="Stress">Adaptive Axis: Stress</option>
                  <option value="Transport">Adaptive Axis: Transport</option>
                  <option value="Membrane">Adaptive Axis: Membrane</option>
                  <option value="Motility">Adaptive Axis: Motility</option>
                  <option value="Regulation">Adaptive Axis: Regulation</option>
                </select>
              </label>
              <label>Gene Overlay:
                <input type="text" class="ctrl-input mono" id="sa-gene-overlay" value="sctN" placeholder="e.g. sctN, penA" style="height:28px;width:110px;" onkeydown="if(event.key==='Enter'){document.getElementById('sa-color').value='GENE_TPM';renderSampleAtlas();}" oninput="if(document.getElementById('sa-color').value==='GENE_TPM')renderSampleAtlas()">
              </label>
              <label>Filter Tier:
                <select id="sa-tier-filter" onchange="renderSampleAtlas()">
                  <option value="ALL">All Tiers (212)</option>
                  <option value="AB">Tiers A+B Clean (&ge;20%)</option>
                  <option value="D">Tier D In-Vivo Dual RNA-seq</option>
                </select>
              </label>
            </div>
            <div id="sample-umap-wrap" class="svg-track"></div>
            <div id="sample-umap-legend" class="table-guide"></div>
          </div>

          <div class="card">
            <div class="card-head">
              <div>
                <h2 id="sa-detail-title">Selected Run Inspector &amp; 6-Axis Adaptive Radar</h2>
                <div class="meta-note" id="sa-detail-sub">Click any run circle on the UMAP scatter to inspect its library QC, specimen provenance, and 6-axis VST state</div>
              </div>
            </div>
            <div id="sa-radar-wrap" style="display:flex;gap:14px;align-items:center;flex-wrap:wrap;margin-bottom:12px;"></div>
            <div class="controls">
              <input type="search" class="ctrl-input" id="sa-table-q" placeholder="Filter 212 runs by SRR/ERR, PRJNA, condition, host, antibiotic..." style="flex:1;" oninput="renderSampleTable()">
              <button class="btn-subtle" onclick="exportSamplesCSV()">Export CSV</button>
            </div>
            <div class="table-wrap" style="max-height:310px;">
              <table id="samples-table">
                <thead>
                  <tr>
                    <th class="sortable" onclick="sortTableBy('samples-table',0,'str')">Run ID</th>
                    <th class="sortable" onclick="sortTableBy('samples-table',1,'str')">Study</th>
                    <th class="sortable" onclick="sortTableBy('samples-table',2,'str')">Condition</th>
                    <th class="sortable" data-term="qc_tiers" onclick="sortTableBy('samples-table',3,'str')">QC</th>
                    <th class="sortable" onclick="sortTableBy('samples-table',4,'num')">Assigned %</th>
                    <th>Context / Perturbation</th>
                  </tr>
                </thead>
                <tbody id="samples-tbody"></tbody>
              </table>
            </div>
          </div>
        </div>
      </div>

      <div id="atl-genes" class="subpanel atl-sub">
        <div class="grid-2">
          <div class="card">
            <div class="card-head">
              <div>
                <h2>Gene Co-Expression UMAP Atlas (3,000 Variable Genes &middot; 12 Functional Clusters)</h2>
                <div class="meta-note">GPU pairwise correlation distance &rarr; 2D UMAP &middot; Click any point on canvas to inspect or load in 3D Explorer</div>
              </div>
              <button class="btn-subtle" onclick="downloadCanvasPNG('gene-umap-canvas','BPS_Gene_Coexpression_UMAP.png')">Export 2&times; PNG</button>
            </div>
            <div class="dyn-ctrl-strip">
              <label>Highlight Cluster:
                <select id="ga-cluster-sel" onchange="renderGeneAtlas()">
                  <option value="ALL">All 12 Clusters (GC1&ndash;GC12)</option>
                </select>
              </label>
              <label>Color Mode:
                <select id="ga-color-mode" onchange="renderGeneAtlas()">
                  <option value="cluster">Co-Expression Cluster (GC1&ndash;GC12)</option>
                  <option value="host_lfc">In-Host Induction (log₂FC)</option>
                  <option value="priority">Target Scorecard Priority</option>
                  <option value="essential">TraDIS Essentiality (PMC3950516)</option>
                </select>
              </label>
              <input type="search" class="ctrl-input" id="ga-search" placeholder="Locate gene on map (e.g. sctN)..." style="height:28px;width:165px;" oninput="renderGeneAtlas()">
            </div>
            <div style="position:relative;border:1px solid var(--line-soft);border-radius:11px;background:#fbfcfd;padding:6px;">
              <canvas id="gene-umap-canvas" width="680" height="470" style="width:100%;height:auto;display:block;cursor:crosshair;" onmousemove="onGeneUmapHover(event)" onmouseleave="hidePlotTip()" onclick="onGeneUmapClick(event)"></canvas>
            </div>
            <div id="ga-cluster-banner" class="table-guide" style="margin-top:10px;"></div>
          </div>

          <div class="card">
            <div class="card-head">
              <div>
                <h2>Functional Identity of Co-Expression Clusters (GC1&ndash;GC12)</h2>
                <div class="meta-note">Click any cluster row to isolate its co-regulated neighbourhood on the 2D UMAP</div>
              </div>
            </div>
            <div class="table-wrap" style="max-height:530px;">
              <table id="gc-clusters-table">
                <thead>
                  <tr>
                    <th>Cluster</th>
                    <th class="sortable" onclick="sortTableBy('gc-clusters-table',1,'num')">Genes</th>
                    <th>Dominant Functional Identity</th>
                    <th>Enriched KEGG &amp; GO</th>
                  </tr>
                </thead>
                <tbody id="gc-clusters-tbody"></tbody>
              </table>
            </div>
          </div>
        </div>
      </div>

      <div id="atl-adaptive" class="subpanel atl-sub">
        <div class="grid-equal">
          <div class="card">
            <div class="card-head">
              <div>
                <h2>Condition-Class Mean Activity Across 6 Adaptive-State Axes</h2>
                <div class="meta-note">Mean batch-corrected VST activity across Transport, Secretion, Stress, Membrane, Motility, and Regulation gene programmes</div>
              </div>
            </div>
            <div id="adaptive-heatmap-wrap" class="svg-track"></div>
            <div style="display:flex;justify-content:space-between;align-items:center;margin:10px 0 6px;flex-wrap:wrap;gap:8px;">
              <strong style="font-size:0.84rem;">212-Run Distribution Across Conditions for Selected Axis:</strong>
              <select id="adaptive-axis-sel" onchange="renderAdaptiveAxisBoxplot()">
                <option value="Secretion">Secretion Axis</option>
                <option value="Stress">Stress Axis</option>
                <option value="Transport">Transport Axis</option>
                <option value="Membrane">Membrane Axis</option>
                <option value="Motility">Motility Axis</option>
                <option value="Regulation">Regulation Axis</option>
              </select>
            </div>
            <div id="adaptive-boxplot-wrap" class="svg-track"></div>
          </div>
          <div class="card">
            <div class="card-head">
              <div>
                <h2>Pairwise Adaptive-Axis Reconfiguration Statistics (30 Contrasts)</h2>
                <div class="meta-note">Two-group axis shifts (&Delta;VST, p-value, BH-FDR) between physiological and infection states</div>
              </div>
            </div>
            <div class="table-wrap" style="max-height:430px;">
              <table id="adaptive-stats-table">
                <thead>
                  <tr>
                    <th class="sortable" onclick="sortTableBy('adaptive-stats-table',0,'str')">Comparison</th>
                    <th class="sortable" onclick="sortTableBy('adaptive-stats-table',1,'str')">Axis</th>
                    <th class="sortable" onclick="sortTableBy('adaptive-stats-table',2,'num')">Mean A</th>
                    <th class="sortable" onclick="sortTableBy('adaptive-stats-table',3,'num')">Mean B</th>
                    <th class="sortable" onclick="sortTableBy('adaptive-stats-table',4,'num')">&Delta; Shift</th>
                    <th class="sortable" onclick="sortTableBy('adaptive-stats-table',5,'num')">BH FDR</th>
                  </tr>
                </thead>
                <tbody id="adaptive-stats-tbody"></tbody>
              </table>
            </div>
          </div>
        </div>
      </div>

      <div id="atl-studies" class="subpanel atl-sub">
        <div class="card">
          <div class="card-head">
            <div>
              <h2>18 SRA/ENA BioProjects: Study Design, Control Availability &amp; Sequencing Methodology</h2>
              <div class="meta-note">Harmonized run-level metadata, control vs. perturbation sample counts, auto-detected strandedness, and PubMed-verified primary protocols</div>
            </div>
          </div>
          <div id="studies-context-svg-wrap" class="svg-track"></div>
          <div class="table-wrap" style="max-height:340px;">
            <table id="studies-meth-table">
              <thead>
                <tr>
                  <th class="sortable" onclick="sortTableBy('studies-meth-table',0,'str')">BioProject</th>
                  <th class="sortable" onclick="sortTableBy('studies-meth-table',1,'str')">Class</th>
                  <th class="sortable" onclick="sortTableBy('studies-meth-table',2,'num')">Runs</th>
                  <th>Strain</th>
                  <th>Treatment / Condition &amp; Timing</th>
                  <th>Platform / Layout / Strand</th>
                  <th class="sortable" onclick="sortTableBy('studies-meth-table',6,'num')">Median Assigned %</th>
                  <th>Publication</th>
                </tr>
              </thead>
              <tbody id="studies-meth-tbody"></tbody>
            </table>
          </div>
        </div>

        <div class="card">
          <div class="card-head">
            <div>
              <h2>Pathogen-in-Host Transcriptional Programme (2,515 Up-Regulated Loci: log₂FC &gt; 1, padj &lt; 0.05)</h2>
              <div class="meta-note">In-host transcriptional induction versus core network centrality (bubble radius = Target Priority; crimson = VFDB virulence factor)</div>
            </div>
            <label style="font-size:0.78rem;display:inline-flex;align-items:center;gap:6px;">
              <input type="checkbox" id="inhost-vir-only" onchange="renderStudiesAndInHost()"> Virulence factors only
            </label>
          </div>
          <div id="inhost-bubble-wrap" class="svg-track"></div>
        </div>
      </div>
    </section>

    <!-- ================================================================
         TAB 3: 6-CONTRAST DIFFERENTIAL EXPRESSION, GSEA & ssGSEA
         ================================================================ -->
    <section id="tab-de" class="panel">
      <div class="view-bar">
        <div class="seg-group">
          <button class="seg-btn active" id="seg-de-volcano" onclick="switchSub('de-sub','de-volcano',this); renderDePlot();">6-Contrast Volcano &amp; MA Plotter (38,250 Tests)</button>
          <button class="seg-btn" id="seg-de-gsea" onclick="switchSub('de-sub','de-gsea',this); renderGseaExplorer();">Rank-Permutation GSEA &amp; Leading-Edge (2,904)</button>
          <button class="seg-btn" id="seg-de-ssgsea" onclick="switchSub('de-sub','de-ssgsea',this); renderSsgseaAndModuleOra();">ssGSEA Activity Heatmap &amp; Module ORA</button>
        </div>
        <button class="guide-btn" onclick="openGuideDrawer('de')">&#9432; How this works</button>
      </div>

      <div id="de-volcano" class="subpanel de-sub active">
        <div class="grid-2">
          <div class="card">
            <div class="card-head">
              <div>
                <h2 id="de-plot-title">DESeq2 Differential Expression Explorer</h2>
                <div class="meta-note" id="de-contrast-desc"></div>
              </div>
              <button class="btn-subtle" onclick="downloadCanvasPNG('de-canvas','BPS_DESeq2_Volcano_MA.png')">Export 2&times; PNG</button>
            </div>
            <div class="dyn-ctrl-strip">
              <label>Contrast:
                <select id="de-contrast-sel" onchange="renderDePlot()">
                  <option value="0">host_vs_nonhost (Host vs Non-Host)</option>
                  <option value="1">mouse_vs_pure (In-Vivo Mouse vs Pure Culture)</option>
                  <option value="2">host_vs_pure (Human Serum vs Pure Culture)</option>
                  <option value="3">stress_vs_pure (In-Vitro Stress vs Pure Culture)</option>
                  <option value="4">biofilm_vs_pure (Biofilm vs Planktonic Pure)</option>
                  <option value="5">mouse_vs_human (In-Vivo Mouse vs Human Serum)</option>
                </select>
              </label>
              <label>Mode:
                <select id="de-plot-mode" onchange="renderDePlot()">
                  <option value="volcano">Volcano (log₂FC vs &minus;log₁₀ padj)</option>
                  <option value="ma">MA Plot (log₁₀ baseMean vs log₂FC)</option>
                </select>
              </label>
              <label>|log₂FC| &ge;
                <input type="range" class="dyn-range" id="de-lfc-cut" min="0" max="5" step="0.25" value="1.0" oninput="renderDePlot()">
                <span class="dyn-val-pill" id="de-lfc-val">1.00</span>
              </label>
              <label>padj &le;
                <select id="de-fdr-cut" onchange="renderDePlot()">
                  <option value="0.05" selected>0.05</option>
                  <option value="0.01">0.01</option>
                  <option value="0.001">0.001</option>
                  <option value="0.1">0.10</option>
                </select>
              </label>
              <label>Highlight:
                <select id="de-hi-group" onchange="renderDePlot()">
                  <option value="NONE">Standard Up / Down</option>
                  <option value="TOP">Top/Strong Scorecard</option>
                  <option value="ESS">TraDIS Essential (501)</option>
                  <option value="VIR">VFDB Virulence</option>
                  <option value="AMR">CARD AMR</option>
                </select>
              </label>
            </div>
            <div style="position:relative;border:1px solid var(--line-soft);border-radius:11px;background:#fbfcfd;padding:6px;">
              <canvas id="de-canvas" width="700" height="460" style="width:100%;height:auto;display:block;cursor:crosshair;" onmousemove="onDeCanvasHover(event)" onmouseleave="hidePlotTip()" onclick="onDeCanvasClick(event)"></canvas>
            </div>
            <div id="de-quadrant-summary" class="table-guide" style="margin-top:10px;"></div>
            <div id="de-contrast-overview-svg" class="svg-track" style="margin-top:10px;margin-bottom:0;"></div>
          </div>

          <div class="card">
            <div class="card-head">
              <div>
                <h2>Significant Differentially Expressed Loci</h2>
                <div class="meta-note" id="de-sig-count"></div>
              </div>
              <div style="display:flex;gap:6px;">
                <button class="btn-subtle" onclick="sendTopDegsToOra()">Send Top Up DEGs &rarr; ORA</button>
                <button class="btn-subtle" onclick="exportDeCSV()">Export CSV</button>
              </div>
            </div>
            <div class="controls">
              <input type="search" class="ctrl-input" id="de-table-q" placeholder="Filter DEGs by locus, symbol, product..." style="flex:1;" oninput="renderDeTableOnly()">
              <select id="de-dir-filter" onchange="renderDeTableOnly()">
                <option value="ALL">Up &amp; Down</option>
                <option value="UP">Up-regulated only</option>
                <option value="DOWN">Down-regulated only</option>
              </select>
            </div>
            <div class="table-wrap" style="max-height:475px;">
              <table id="de-table">
                <thead>
                  <tr>
                    <th class="sortable" onclick="sortTableBy('de-table',0,'str')">Gene</th>
                    <th class="sortable" onclick="sortTableBy('de-table',1,'str')">Symbol</th>
                    <th>Product</th>
                    <th class="sortable" onclick="sortTableBy('de-table',3,'num')">log₂FC</th>
                    <th class="sortable" onclick="sortTableBy('de-table',4,'num')">&minus;log₁₀ padj</th>
                    <th class="sortable" onclick="sortTableBy('de-table',5,'num')">Priority</th>
                  </tr>
                </thead>
                <tbody id="de-tbody"></tbody>
              </table>
            </div>
          </div>
        </div>
      </div>

      <div id="de-gsea" class="subpanel de-sub">
        <div class="grid-2">
          <div class="card">
            <div class="card-head">
              <div>
                <h2>Condition-Specific Rank-Permutation GSEA (10,000 Permutations)</h2>
                <div class="meta-note">Normalized Enrichment Score (NES) across GO, KEGG, Co-Expression Modules, and Custom K96243 functional sets</div>
              </div>
            </div>
            <div class="controls">
              <select id="gsea-contrast-sel" onchange="renderGseaExplorer()">
                <option value="host_vs_nonhost">host_vs_nonhost</option>
                <option value="mouse_vs_pure">mouse_vs_pure</option>
                <option value="host_vs_pure">host_vs_pure</option>
                <option value="stress_vs_pure">stress_vs_pure</option>
                <option value="biofilm_vs_pure">biofilm_vs_pure</option>
                <option value="mouse_vs_human">mouse_vs_human</option>
              </select>
              <select id="gsea-coll-sel" onchange="renderGseaExplorer()"></select>
            </div>
            <div id="gsea-bar-wrap" class="svg-track"></div>
            <div class="table-wrap" style="max-height:260px;">
              <table id="gsea-table">
                <thead>
                  <tr>
                    <th>Pathway / Gene Set</th>
                    <th class="sortable" data-term="gsea_nes" onclick="sortTableBy('gsea-table',1,'num')">NES</th>
                    <th class="sortable" onclick="sortTableBy('gsea-table',2,'num')">p-val</th>
                    <th class="sortable" onclick="sortTableBy('gsea-table',3,'num')">FDR</th>
                    <th>Leading Edge</th>
                  </tr>
                </thead>
                <tbody id="gsea-tbody"></tbody>
              </table>
            </div>
          </div>

          <div class="card">
            <div class="card-head">
              <div>
                <h2 id="gsea-le-title">Leading-Edge Driver Genes Inspector</h2>
                <div class="meta-note" id="gsea-le-sub">Click any GSEA bar or pathway row to extract the core leading-edge genes driving peak enrichment</div>
              </div>
              <button class="btn-subtle" onclick="exportLeadingEdgeCSV()">Export Leading-Edge CSV</button>
            </div>
            <div id="gsea-le-lollipop-wrap" class="svg-track"></div>
            <div class="table-wrap" style="max-height:410px;">
              <table id="gsea-le-table">
                <thead>
                  <tr>
                    <th class="sortable" onclick="sortTableBy('gsea-le-table',0,'str')">Gene</th>
                    <th class="sortable" onclick="sortTableBy('gsea-le-table',1,'str')">Symbol</th>
                    <th>Product</th>
                    <th class="sortable" onclick="sortTableBy('gsea-le-table',3,'num')">Contrast log₂FC</th>
                    <th class="sortable" onclick="sortTableBy('gsea-le-table',4,'num')">Priority</th>
                    <th>Flags</th>
                  </tr>
                </thead>
                <tbody id="gsea-le-tbody"></tbody>
              </table>
            </div>
          </div>
        </div>
      </div>

      <div id="de-ssgsea" class="subpanel de-sub">
        <div class="grid-2">
          <div class="card">
            <div class="card-head">
              <div>
                <h2>Single-Sample GSEA (ssGSEA) Condition Activity Heatmap</h2>
                <div class="meta-note">Most condition-variable pathways scored per sample without contrast thresholds and averaged per Study_Class</div>
              </div>
              <label style="font-size:0.76rem;">Top variable pathways:
                <select id="ssgsea-topn" onchange="renderSsgseaAndModuleOra()">
                  <option value="20">Top 20</option>
                  <option value="32" selected>Top 32</option>
                  <option value="48">Top 48</option>
                </select>
              </label>
            </div>
            <div id="ssgsea-heatmap-wrap" class="svg-track"></div>
          </div>

          <div class="card">
            <div class="card-head">
              <div>
                <h2>Precomputed Module &amp; In-Host Hypergeometric ORA (KEGG &amp; GO)</h2>
                <div class="meta-note">770 GO &amp; 307 KEGG over-representation records across co-expression modules and in-host sets</div>
              </div>
              <select id="mod-ora-set" onchange="renderModuleOraTable()"></select>
            </div>
            <div id="mod-ora-dotplot-wrap" class="svg-track"></div>
            <div class="table-wrap" style="max-height:360px;">
              <table id="mod-ora-table">
                <thead>
                  <tr>
                    <th>DB</th>
                    <th>Pathway / GO Term</th>
                    <th class="sortable" onclick="sortTableBy('mod-ora-table',2,'num')">Overlap (k/M)</th>
                    <th class="sortable" data-term="ora_fdr" onclick="sortTableBy('mod-ora-table',3,'num')">BH FDR</th>
                  </tr>
                </thead>
                <tbody id="mod-ora-tbody"></tbody>
              </table>
            </div>
          </div>
        </div>
      </div>
    </section>

    <!-- ================================================================
         TAB 4: 3-LAYER NETWORKS, GENOMIC ISLANDS & AMR DUAL-ROLE
         ================================================================ -->
    <section id="tab-networks" class="panel">
      <div class="view-bar">
        <div class="seg-group">
          <button class="seg-btn active" id="seg-net-graph" onclick="switchSub('net-sub','net-graph',this); renderNetworkGraph();">Interactive 3-Layer Network (Co-Expr &middot; TF &middot; STRING PPI)</button>
          <button class="seg-btn" id="seg-net-islands" onclick="switchSub('net-sub','net-islands',this); renderIslandsAndSpecies();">145 Genomic Islands &amp; Species Conservation</button>
          <button class="seg-btn" id="seg-net-amr" onclick="switchSub('net-sub','net-amr',this); renderAmrWorkbench();">Resistance (AMR), Dual-Role &amp; Clinical Mutations</button>
        </div>
        <button class="guide-btn" onclick="openGuideDrawer('networks')">&#9432; How this works</button>
      </div>

      <div id="net-graph" class="subpanel net-sub active">
        <div class="grid-2">
          <div class="card">
            <div class="card-head">
              <div>
                <h2>Multi-Layer Interactome &amp; Regulatory Graph</h2>
                <div class="meta-note">Drag nodes to rearrange &middot; Click any node to inspect or recenter &middot; Double-click node to jump to 3D Explorer</div>
              </div>
              <button class="btn-subtle" onclick="downloadCanvasPNG('net-canvas','BPS_Interactome_Network.png')">Export 2&times; PNG</button>
            </div>
            <div class="dyn-ctrl-strip">
              <label>Layer:
                <select id="net-layer-sel" onchange="onNetworkLayerChange()" style="max-width:205px;">
                  <option value="string">STRING PPI (2,052 edges)</option>
                  <option value="coexpr">Spearman Co-Expr (|&rho;| &ge; 0.85)</option>
                  <option value="reg">TF Regulatory (TF &rarr; Target)</option>
                </select>
              </label>
              <label>Scope:
                <select id="net-scope-sel" onchange="onNetworkScopeChange()" style="max-width:140px;">
                  <option value="ego">Focal Gene Hub</option>
                  <option value="module">Module M01&ndash;M38</option>
                </select>
              </label>
              <label>Focal / Module:
                <select id="net-focal-sel" onchange="renderNetworkGraph()" style="max-width:175px;"></select>
              </label>
              <label>Max Nodes:
                <select id="net-max-nodes" onchange="renderNetworkGraph()">
                  <option value="25">25</option>
                  <option value="40" selected>40</option>
                  <option value="65">65</option>
                </select>
              </label>
              <label>Node Color:
                <select id="net-node-color" onchange="drawNetworkCanvas()">
                  <option value="tier">Target Scorecard Tier</option>
                  <option value="host">In-Host log₂FC</option>
                  <option value="module">Co-Expression Module</option>
                </select>
              </label>
              <button class="btn-subtle" style="height:26px;" onclick="relayoutNetwork()">Re-Layout</button>
            </div>
            <div style="position:relative;border:1px solid var(--line-soft);border-radius:11px;background:#fbfcfd;padding:4px;">
              <canvas id="net-canvas" width="700" height="480" style="width:100%;height:auto;display:block;cursor:grab;" onmousedown="onNetMouseDown(event)" onmousemove="onNetMouseMove(event)" onmouseup="onNetMouseUp(event)" onmouseleave="onNetMouseUp(event)" ondblclick="onNetDblClick(event)"></canvas>
            </div>
            <div id="net-graph-summary" class="table-guide" style="margin-top:10px;"></div>
          </div>

          <div class="card">
            <div class="card-head">
              <div>
                <h2>Active Subnetwork Edges &amp; Co-Expression Modules (38)</h2>
                <div class="meta-note">STRING edges co-supported by RNA-seq co-expression or shared operon membership are flagged</div>
              </div>
              <button class="btn-subtle" onclick="exportNetworkEdgesCSV()">Export Edges CSV</button>
            </div>
            <div class="table-wrap" style="max-height:310px;margin-bottom:14px;">
              <table id="net-edges-table">
                <thead>
                  <tr>
                    <th>Source / Regulator</th>
                    <th>Target / Partner</th>
                    <th class="sortable" data-term="string_ppi" onclick="sortTableBy('net-edges-table',2,'num')">Weight / Score</th>
                    <th>Multi-Omic Support</th>
                  </tr>
                </thead>
                <tbody id="net-edges-tbody"></tbody>
              </table>
            </div>
            <h3 style="font-size:0.86rem;margin:6px 0 8px;">Co-Expression Communities (38 Modules)</h3>
            <div class="table-wrap" style="max-height:200px;">
              <table id="mod-summary-table">
                <thead><tr><th>Module</th><th>Genes</th><th>Functional Identity</th><th>Top KEGG / GO</th></tr></thead>
                <tbody id="mod-summary-tbody"></tbody>
              </table>
            </div>
          </div>
        </div>
      </div>

      <div id="net-islands" class="subpanel net-sub">
        <div class="card">
          <div class="card-head">
            <div>
              <h2>Horizontally Acquired Genomic Islands (145) &amp; Candidate Pathogenicity Islands on Chr 1 &amp; Chr 2</h2>
              <div class="meta-note">Contiguous gene blocks absent in avirulent <i>B. thailandensis</i> E264 &middot; Crimson blocks carry VFDB virulence determinants</div>
            </div>
          </div>
          <div id="islands-karyotype-wrap" class="svg-track"></div>
          <div class="controls">
            <select id="isl-chr-filter" onchange="renderIslandsTable()">
              <option value="ALL">Chr 1 &amp; Chr 2 (145 islands)</option>
              <option value="PAI">Candidate Pathogenicity Islands only</option>
              <option value="1">Chromosome 1 only</option>
              <option value="2">Chromosome 2 only</option>
            </select>
            <input type="search" class="ctrl-input" id="isl-search" placeholder="Search island ID or member gene..." oninput="renderIslandsTable()">
          </div>
          <div class="table-wrap" style="max-height:360px;">
            <table id="islands-table">
              <thead>
                <tr>
                  <th class="sortable" onclick="sortTableBy('islands-table',0,'str')">Island ID</th>
                  <th class="sortable" onclick="sortTableBy('islands-table',1,'str')">Chr</th>
                  <th class="sortable" onclick="sortTableBy('islands-table',2,'num')">Coordinates</th>
                  <th class="sortable" onclick="sortTableBy('islands-table',3,'num')">Genes</th>
                  <th class="sortable" onclick="sortTableBy('islands-table',4,'num')">Mean GC %</th>
                  <th class="sortable" onclick="sortTableBy('islands-table',5,'num')">Virulence Loci</th>
                  <th>Class &amp; Representative Members</th>
                </tr>
              </thead>
              <tbody id="islands-tbody"></tbody>
            </table>
          </div>
        </div>
      </div>

      <div id="net-amr" class="subpanel net-sub">
        <div class="grid-2">
          <div class="card">
            <div class="card-head">
              <div>
                <h2>AMR-Host Profile (108 Determinants) &amp; Dual-Role Survival Factors</h2>
                <div class="meta-note">Integrates CARD homologs, AMRFinderPlus hits, in-host induction (<code>dual_role=1</code>), and expressed variant counts</div>
              </div>
              <select id="amr-filter" onchange="renderAmrWorkbench()">
                <option value="ALL">All 108 AMR determinants</option>
                <option value="DUAL">Dual-Role (Resistance + Host-Induced)</option>
                <option value="MECH">Has Curated Resistance Mechanism</option>
              </select>
            </div>
            <div id="amr-heatmap-wrap" class="svg-track"></div>
            <div class="table-wrap" style="max-height:310px;">
              <table id="amr-profile-table">
                <thead>
                  <tr>
                    <th class="sortable" onclick="sortTableBy('amr-profile-table',0,'str')">Gene</th>
                    <th class="sortable" onclick="sortTableBy('amr-profile-table',1,'str')">Symbol</th>
                    <th class="sortable" data-term="host_lfc" onclick="sortTableBy('amr-profile-table',2,'num')">Host log₂FC</th>
                    <th data-term="dual_role_amr">Dual-Role</th>
                    <th class="sortable" onclick="sortTableBy('amr-profile-table',4,'num')">Variants</th>
                    <th>Mechanism / Drugs</th>
                  </tr>
                </thead>
                <tbody id="amr-profile-tbody"></tbody>
              </table>
            </div>
          </div>

          <div class="card">
            <div class="card-head">
              <div>
                <h2>PubMed-Verified Clinical Resistance Mechanisms (18) &amp; AMRFinderPlus (4)</h2>
                <div class="meta-note">Curated literature catalogue of clinically documented <i>B. pseudomallei</i> resistance mutations and regulatory alterations</div>
              </div>
            </div>
            <div class="table-wrap" style="max-height:330px;margin-bottom:14px;">
              <table id="rm-table">
                <thead>
                  <tr>
                    <th>Antibiotic</th>
                    <th>Gene</th>
                    <th>Mutation / Mechanism</th>
                    <th>Phenotypic Effect</th>
                    <th>PubMed</th>
                  </tr>
                </thead>
                <tbody id="rm-tbody"></tbody>
              </table>
            </div>
            <h3 style="font-size:0.86rem;margin:6px 0 8px;">NCBI AMRFinderPlus Reference Proteome Hits</h3>
            <div class="table-wrap" style="max-height:175px;">
              <table id="amrfinder-table">
                <thead><tr><th>Element</th><th>Locus</th><th>Class / Subclass</th><th>% Identity / Cov</th><th>In CARD</th></tr></thead>
                <tbody id="amrfinder-tbody"></tbody>
              </table>
            </div>
          </div>
        </div>
      </div>
    </section>

    <!-- ================================================================
         TAB 5: TARGET SCORECARD, 3D MM-GBSA SELECTIVITY & ChEMBL QSAR/SALI
         ================================================================ -->
    <section id="tab-selectivity" class="panel">
      <div class="view-bar">
        <div class="seg-group">
          <button class="seg-btn active" id="seg-sel-mmgbsa" onclick="switchSub('sel-sub','sel-mmgbsa',this); renderSelectivityView();">Prime MM-GBSA vs. Human ATP5F1B (115 Poses)</button>
          <button class="seg-btn" id="seg-sel-scorecard" onclick="switchSub('sel-sub','sel-scorecard',this); renderInteractiveScorecard();">Sensitivity-Tunable Target Scorecard</button>
          <button class="seg-btn" id="seg-sel-qsar" onclick="switchSub('sel-sub','sel-qsar',this); renderQsarSaliMmpa();">ChEMBL QSAR, SALI 2D Cliffs &amp; MMPA</button>
          <button class="seg-btn" id="seg-sel-pdb" onclick="switchSub('sel-sub','sel-pdb',this); renderPdbCatalogue();">Experimental RCSB PDBs (333)</button>
        </div>
        <button class="guide-btn" onclick="openGuideDrawer('selectivity')">&#9432; How this works</button>
      </div>

      <div id="sel-mmgbsa" class="subpanel sel-sub active">
        <div class="notice-banner">
          <strong>In-Silico Selectivity Hedging:</strong> <code>Glide SP</code> and <code>Prime MM-GBSA</code> free energies (OPLS4 + VSGB 2.1) rank structural pocket complementarity and counter-screen against human mitochondrial F1-ATPase subunit beta (<code>ATP5F1B</code>, <code>P06576</code>, Walker A P-loop <code>GGAGVGKT</code>). Positive <code>&Delta;&Delta;G_sel &ge; +3.0 kcal/mol</code> prioritizes selective chemotypes for experimental ATPase enzymology. Click <strong>3D Pose</strong> on any row to inspect the docked complex in 3Dmol.js.
        </div>
        <div class="grid-equal">
          <div class="card">
            <div class="card-head">
              <div>
                <h2>Bacterial Target vs. Human Mitochondrial ATP5F1B Binding Landscape</h2>
                <div class="meta-note">Diagonal green zone marks <code>&Delta;&Delta;G_selectivity &ge; +3.0 kcal/mol</code> bacterial preference &middot; Click any point to open 3D pose</div>
              </div>
              <select id="sel-target-filter" onchange="renderSelectivityView()">
                <option value="ALL">All Bacterial Targets (92 pairs + 23 human ref)</option>
                <option value="sctN">sctN (T3SS-1 ATPase · Dscore 1.175)</option>
                <option value="bsaS">bsaS (Bsa T3SS-3 ATPase · Dscore 0.975)</option>
                <option value="tssH">tssH (T6SS-1 ClpV ATPase · Dscore 1.040)</option>
                <option value="penA">penA (Class-A Beta-Lactamase · 3W4P)</option>
              </select>
            </div>
            <div id="mmgbsa-scatter-wrap" class="svg-track"></div>
            <div id="mmgbsa-energy-decomp-wrap" class="svg-track"></div>
            <h3 style="font-size:0.85rem;margin:10px 0 6px;">Schrödinger SiteMap Binding-Pocket Druggability (Rank-1 Cavities)</h3>
            <div class="table-wrap" style="max-height:210px;">
              <table id="sitemap-table">
                <thead>
                  <tr>
                    <th>Target</th><th>Source</th>
                    <th data-term="dscore">Dscore</th><th>SiteScore</th><th>Vol (&Aring;&sup3;)</th><th>Druggability Class</th><th>3D</th>
                  </tr>
                </thead>
                <tbody id="sitemap-tbody"></tbody>
              </table>
            </div>
          </div>

          <div class="card">
            <div class="card-head">
              <div>
                <h2>115 Receptor&ndash;Ligand Complexes: Glide SP, Prime MM-GBSA &amp; Energy Terms</h2>
                <div class="meta-note">Includes Coulomb, lipophilic, van der Waals, generalized Born solvation, and conformational ligand strain</div>
              </div>
              <button class="btn-subtle" onclick="exportMmgbsaCSV()">Export CSV</button>
            </div>
            <div class="table-wrap" style="max-height:535px;">
              <table id="mmgbsa-table">
                <thead>
                  <tr>
                    <th>3D</th>
                    <th class="sortable" onclick="sortTableBy('mmgbsa-table',1,'str')">Target</th>
                    <th class="sortable" onclick="sortTableBy('mmgbsa-table',2,'str')">Compound</th>
                    <th class="sortable" onclick="sortTableBy('mmgbsa-table',3,'num')" title="Schrödinger Glide SP Docking Score (kcal/mol)">Glide</th>
                    <th class="sortable" onclick="sortTableBy('mmgbsa-table',4,'num')" title="Bacterial Target Prime MM-GBSA ΔG_bind (kcal/mol)">Bact &Delta;G</th>
                    <th class="sortable" onclick="sortTableBy('mmgbsa-table',5,'num')" title="Human Mitochondrial ATP5F1B Prime MM-GBSA ΔG_bind (kcal/mol)">Hum &Delta;G</th>
                    <th class="sortable" data-term="ddg_sel" onclick="sortTableBy('mmgbsa-table',6,'num')" title="Selectivity ΔΔG = Human ATP5F1B ΔG − Bacterial ΔG (kcal/mol)">&Delta;&Delta;G</th>
                    <th>Window</th>
                  </tr>
                </thead>
                <tbody id="mmgbsa-tbody"></tbody>
              </table>
            </div>
          </div>
        </div>
      </div>

      <div id="sel-scorecard" class="subpanel sel-sub">
        <div class="card">
          <div class="card-head">
            <div>
              <h2>Sensitivity-Tunable Integrated Target Scorecard (All 6,425 K96243 Genes)</h2>
              <div class="meta-note">Inspect default frozen v1.5.0 Priority scores (Eq. F10) or adjust multi-evidence multipliers to test target-ranking robustness</div>
            </div>
            <div style="display:flex;gap:7px;">
              <button class="btn-subtle" onclick="resetScorecardWeights()">Reset Frozen v1.5.0 Weights</button>
              <button class="btn-subtle" onclick="exportScorecardCSV()">Export Ranked CSV</button>
            </div>
          </div>
          <div class="dyn-ctrl-strip">
            <label>Host Induction: <input type="range" class="dyn-range" id="w-host" min="0" max="2" step="0.25" value="1" oninput="renderInteractiveScorecard()"><span class="dyn-val-pill" id="w-host-v">1.0&times;</span></label>
            <label>TraDIS Essential (+10): <input type="range" class="dyn-range" id="w-ess" min="0" max="2" step="0.25" value="1" oninput="renderInteractiveScorecard()"><span class="dyn-val-pill" id="w-ess-v">1.0&times;</span></label>
            <label>VFDB Virulence: <input type="range" class="dyn-range" id="w-vir" min="0" max="2" step="0.25" value="1" oninput="renderInteractiveScorecard()"><span class="dyn-val-pill" id="w-vir-v">1.0&times;</span></label>
            <label>Conservation: <input type="range" class="dyn-range" id="w-cons" min="0" max="2" step="0.25" value="1" oninput="renderInteractiveScorecard()"><span class="dyn-val-pill" id="w-cons-v">1.0&times;</span></label>
            <label>AMR Penalty (&minus;10): <input type="range" class="dyn-range" id="w-amr" min="0" max="2" step="0.25" value="1" oninput="renderInteractiveScorecard()"><span class="dyn-val-pill" id="w-amr-v">1.0&times;</span></label>
            <label><input type="checkbox" id="sc-vir-only" onchange="renderInteractiveScorecard()"> Virulence only</label>
            <label><input type="checkbox" id="sc-drug-only" onchange="renderInteractiveScorecard()"> Druggable family only</label>
          </div>
          <div class="grid-2">
            <div id="sc-top-bars-wrap" class="svg-track"></div>
            <div class="table-wrap" style="max-height:430px;">
              <table id="sc-ranked-table">
                <thead>
                  <tr>
                    <th>Rank</th><th>Gene</th><th>Symbol</th>
                    <th class="sortable" onclick="sortTableBy('sc-ranked-table',3,'num')">Score</th>
                    <th>Tier</th><th>Host log₂FC</th><th>Essential</th><th>Druggable Family</th>
                  </tr>
                </thead>
                <tbody id="sc-ranked-tbody"></tbody>
              </table>
            </div>
          </div>
        </div>
      </div>

      <div id="sel-qsar" class="subpanel sel-sub">
        <div class="grid-2">
          <div class="card">
            <div class="card-head">
              <div>
                <h2>Bemis-Murcko Scaffold-Split QSAR Parity &amp; Tukey HSD Model Tiering</h2>
                <div class="meta-note">183 curated ChEMBL <i>B. pseudomallei</i> compounds modeled across 4 endpoints (732 OOF &amp; scaffold-holdout predictions)</div>
              </div>
              <select id="qsar-ep-sel" onchange="renderQsarSaliMmpa()">
                <option value="pKi_CanG">pKi_CanG (Gamma-Carbonic Anhydrase)</option>
                <option value="pKi_CanB">pKi_CanB (Beta-Carbonic Anhydrase)</option>
                <option value="pActivity_Mip">pActivity_Mip (Mip FKBP PPIase)</option>
                <option value="pMIC_WholeCell">pMIC_WholeCell (Molar Organism MIC)</option>
              </select>
            </div>
            <div id="qsar-parity-wrap" class="svg-track"></div>
            <div class="table-wrap" style="max-height:240px;">
              <table id="qsar-bench-table">
                <thead>
                  <tr>
                    <th>Feature Set</th><th>Regressor</th>
                    <th class="sortable" onclick="sortTableBy('qsar-bench-table',2,'num')">Train CV R&sup2;</th>
                    <th class="sortable" onclick="sortTableBy('qsar-bench-table',3,'num')">Scaffold Test R&sup2;</th>
                    <th class="sortable" onclick="sortTableBy('qsar-bench-table',4,'num')">Test RMSE</th>
                    <th>Tukey Tier (&alpha;=0.05)</th>
                  </tr>
                </thead>
                <tbody id="qsar-bench-tbody"></tbody>
              </table>
            </div>
          </div>

          <div class="card">
            <div class="card-head">
              <div>
                <h2>SALI Activity Cliffs &amp; Hussain-Rea MMPA Transformations (2D RDKit Structures)</h2>
                <div class="meta-note">Click any SALI cliff or MMPA row below to compare side-by-side 2D RDKit vector depictions of Compound 1 vs. Compound 2</div>
              </div>
            </div>
            <div id="cliff-2d-pair-view"></div>
            <div class="seg-group" style="margin-bottom:10px;">
              <button class="seg-btn active" id="btn-sali-mode" onclick="setCliffTableMode('sali',this)">SALI Activity Cliffs (673)</button>
              <button class="seg-btn" id="btn-mmpa-mode" onclick="setCliffTableMode('mmpa',this)">Hussain-Rea MMPA Pairs (262)</button>
              <button class="seg-btn" id="btn-chembl-mode" onclick="setCliffTableMode('chembl',this)">ChEMBL Bioactivities (847)</button>
            </div>
            <div class="table-wrap" style="max-height:290px;" id="cliff-table-container"></div>
          </div>
        </div>
      </div>

      <div id="sel-pdb" class="subpanel sel-sub">
        <div class="card">
          <div class="card-head">
            <div>
              <h2>Experimental RCSB PDB Structures of <i>B. pseudomallei</i> Proteins (333 Structures &middot; 122 K96243 Genes)</h2>
              <div class="meta-note">Includes PenA&ndash;taniborbactam (<code>9JSE</code>), OXA-57&ndash;meropenem (<code>9HPW</code>), Omp38&ndash;ceftazidime (<code>8JTO</code>), FabI, IspF, Mip, and GmhA</div>
            </div>
          </div>
          <div class="controls">
            <input type="search" class="ctrl-input" id="pdb-search" placeholder="Search 333 PDBs by PDB ID, gene symbol, ligand (e.g. meropenem, 9JSE, penA)..." style="flex:1;" oninput="renderPdbCatalogue()">
            <label style="font-size:0.78rem;display:inline-flex;align-items:center;gap:5px;">
              <input type="checkbox" id="pdb-lig-only" checked onchange="renderPdbCatalogue()"> Ligand-bound only
            </label>
          </div>
          <div class="table-wrap" style="max-height:490px;">
            <table id="pdb-cat-table">
              <thead>
                <tr>
                  <th>3D</th>
                  <th class="sortable" onclick="sortTableBy('pdb-cat-table',1,'str')">PDB</th>
                  <th class="sortable" onclick="sortTableBy('pdb-cat-table',2,'str')">Symbol</th>
                  <th class="sortable" onclick="sortTableBy('pdb-cat-table',3,'num')">Priority</th>
                  <th class="sortable" onclick="sortTableBy('pdb-cat-table',4,'num')">Res (&Aring;)</th>
                  <th>Method</th>
                  <th>Bound Ligands</th>
                  <th>Structure Title</th>
                </tr>
              </thead>
              <tbody id="pdb-cat-tbody"></tbody>
            </table>
          </div>
        </div>
      </div>
    </section>

    <!-- ================================================================
         TAB 6: CLINICAL, 2D RDKIT MEDCHEM, HOST HDT & BATCH / EXACT ORA
         ================================================================ -->
    <section id="tab-clinical" class="panel">
      <div class="view-bar">
        <div class="seg-group">
          <button class="seg-btn active" id="seg-clin-drugs" onclick="switchSub('clin-sub','clin-drugs',this); renderClinicalMedchem();">2D RDKit Drug Gallery, openFDA SPL &amp; CNS MPO</button>
          <button class="seg-btn" id="seg-clin-trials" onclick="switchSub('clin-sub','clin-trials',this); renderTrialsAndLit();">ClinicalTrials.gov (23), openFDA (23) &amp; PubMed (268)</button>
          <button class="seg-btn" id="seg-clin-host" onclick="switchSub('clin-sub','clin-host',this); renderHostHdtView();">Dual-RNA-seq Host &amp; HDT (32)</button>
          <button class="seg-btn" id="seg-clin-batch" onclick="switchSub('clin-sub','clin-batch',this); runBatchTriageAndOra();">Batch Signature Triage &amp; Exact ORA</button>
        </div>
        <button class="guide-btn" onclick="openGuideDrawer('clinical')">&#9432; How this works</button>
      </div>

      <div id="clin-drugs" class="subpanel clin-sub active">
        <div class="notice-banner">
          <strong>Research &amp; Discovery Scope:</strong> Chemical descriptors, Pfizer <code>CNS MPO</code> neuro-melioidosis blood-brain barrier scores, Gram-negative <code>eNTRY</code> flags, and <code>QikProp</code> 3D ADMET parameters are provided for antimicrobial research and do not constitute clinical treatment advice.
        </div>
        <div class="grid-2">
          <div class="card">
            <div class="card-head">
              <div>
                <h2>2D RDKit Chemical Structure Gallery (29 Clinical &amp; Anti-Virulence Compounds)</h2>
                <div class="meta-note">Click any compound card to open its integrated RDKit, QikProp 3D ADMET, FDA pharmacology, and ChEMBL boxed-warning monograph</div>
              </div>
              <select id="chem-cat-filter" onchange="renderClinicalMedchem()">
                <option value="ALL">All 29 compounds</option>
                <option value="MPO4">Neuro-Melioidosis CNS MPO &ge; 4.0</option>
                <option value="ENTRY">Gram-Negative eNTRY Favorable</option>
              </select>
            </div>
            <div id="chem-gallery-grid" class="chem-grid" style="max-height:560px;overflow-y:auto;padding-right:4px;"></div>
          </div>

          <div>
            <div class="card" id="drug-monograph-card"></div>
            <div class="card">
              <div class="card-head">
                <div>
                  <h2>Neuro-Melioidosis BBB Penetration: TPSA vs. Pfizer CNS MPO (0&ndash;6)</h2>
                  <div class="meta-note">Dashed line at <code>CNS MPO = 4.0</code> (Sulfamethoxazole 5.23, Trimethoprim 4.98) &middot; Click any point to inspect drug</div>
                </div>
              </div>
              <div id="cns-mpo-svg-wrap" class="svg-track"></div>
            </div>
          </div>
        </div>
        <div class="card">
          <div class="card-head">
            <div>
              <h2>ChEMBL Whole-Cell <i>B. pseudomallei</i> Susceptibility (MIC / MIC90) &amp; 29-Compound MedChem Matrix</h2>
              <div class="meta-note">Experimental organism-level antibacterial MIC records across K96243, 1026b, clinical isolates, and efflux mutants alongside RDKit CNS MPO &amp; eNTRY descriptors</div>
            </div>
            <div class="seg-group">
              <button class="seg-btn active" id="btn-clin-mat-mpo" onclick="renderClinMatrixMode('mpo',this)">29-Compound CNS MPO &amp; QikProp Table</button>
              <button class="seg-btn" id="btn-clin-mat-fda" onclick="renderClinMatrixMode('fda',this)">Official openFDA SPL Labels &amp; FAERS (23)</button>
              <button class="seg-btn" id="btn-clin-mat-mic" onclick="renderClinMatrixMode('mic',this)">ChEMBL Whole-Cell MICs (220)</button>
            </div>
          </div>
          <div class="table-wrap" style="max-height:310px;" id="clin-bottom-matrix-wrap"></div>
        </div>
      </div>

      <div id="clin-trials" class="subpanel clin-sub">
        <div class="card">
          <div class="card-head">
            <div>
              <h2>ClinicalTrials.gov Registered Melioidosis, ARV-1801 &amp; <i>Burkholderia</i> Studies (23 Trials)</h2>
              <div class="meta-note">Interventional, Phase 2/3/4, diagnostic, and observational clinical studies via ClinicalTrials.gov API v2 cross-referenced to Atlas therapeutics</div>
            </div>
          </div>
          <div class="table-wrap" style="max-height:310px;">
            <table id="trials-table">
              <thead>
                <tr>
                  <th>NCT ID</th><th>Scope</th><th>Phase</th><th>Status</th>
                  <th class="sortable" onclick="sortTableBy('trials-table',4,'num')">Enrollment</th>
                  <th>Countries</th><th>Matched Atlas Drugs</th><th>Title &amp; Primary Outcome</th>
                </tr>
              </thead>
              <tbody id="trials-tbody"></tbody>
            </table>
          </div>
        </div>

        <div class="card">
          <div class="card-head">
            <div>
              <h2>Official US FDA SPL Drug Labels &amp; FAERS Pharmacovigilance Profiles (23 Drugs &middot; openFDA)</h2>
              <div class="meta-note">Verified NDA/ANDA/BLA regulatory labels, Boxed Warnings, Indications, Mechanism/Microbiology, Top 5 FAERS MedDRA events, and direct DailyMed SPL links</div>
            </div>
            <input type="search" class="ctrl-input" id="fda-lbl-q" placeholder="Filter 23 FDA drug labels (e.g. ceftazidime, boxed, avycaz, anakinra)..." style="min-width:260px;" oninput="renderTrialsAndLit()">
          </div>
          <div class="table-wrap" style="max-height:320px;">
            <table id="openfda-table">
              <thead>
                <tr>
                  <th class="sortable" onclick="sortTableBy('openfda-table',0,'str')">Drug / Brands</th>
                  <th>Atlas Role</th>
                  <th>NDA / Route</th>
                  <th>Boxed Warning</th>
                  <th>FDA Indications &amp; Microbiology Summary</th>
                  <th>Top FAERS Adverse Events</th>
                  <th>DailyMed</th>
                </tr>
              </thead>
              <tbody id="openfda-tbody"></tbody>
            </table>
          </div>
        </div>

        <div class="card">
          <div class="card-head">
            <div>
              <h2>Curated Peer-Reviewed Bibliography with Direct PubMed Links (268 PubMed &amp; Europe PMC Studies)</h2>
              <div class="meta-note">Clinical trials, K96243 transcriptomics, TraDIS essentiality, structural enzymology, efflux/cell-wall pharmacology, and host immunity</div>
            </div>
            <div style="display:flex;gap:8px;flex-wrap:wrap;">
              <select id="lit-cat-sel" onchange="renderTrialsAndLit()"><option value="ALL">All categories</option></select>
              <input type="search" class="ctrl-input" id="lit-q" placeholder="Filter title, author, PMID, drug, gene..." oninput="renderTrialsAndLit()">
            </div>
          </div>
          <div class="table-wrap" style="max-height:380px;">
            <table id="lit-table">
              <thead>
                <tr>
                  <th class="sortable" onclick="sortTableBy('lit-table',0,'num')">Year</th>
                  <th>PubMed / DOI</th>
                  <th class="sortable" onclick="sortTableBy('lit-table',2,'num')">Citations</th>
                  <th>Category</th><th>First Author &amp; Journal</th><th>Title &amp; Matched Entities</th>
                </tr>
              </thead>
              <tbody id="lit-tbody"></tbody>
            </table>
          </div>
        </div>
      </div>

      <div id="clin-host" class="subpanel clin-sub">
        <div class="notice-banner warn">
          <strong>Methodological Note (Dual-RNA-seq Host Side, <code>PRJEB49023</code>):</strong> Unmapped reads from 4 <i>B. pseudomallei</i>-infected mouse tissue runs (<code>ERR7428441&ndash;ERR7428444</code>) were quantified against mouse <code>GRCm39</code> (<code>35,506</code> transcripts). Because the source BioProject has no uninfected-mouse control group, these values represent a <em>descriptive</em> infected-tissue expression profile rather than differential host fold-changes.
        </div>
        <div class="grid-2">
          <div class="card">
            <div class="card-head">
              <div>
                <h2>Host-Directed Therapy (HDT) &amp; Nutritional Immunity Scorecard (32 Targets)</h2>
                <div class="meta-note">Open Targets Platform + Human Protein Atlas mapping of infected-tissue host effectors to clinical immunomodulators</div>
              </div>
            </div>
            <div class="table-wrap" style="max-height:490px;">
              <table id="hdt-table">
                <thead>
                  <tr>
                    <th class="sortable" onclick="sortTableBy('hdt-table',0,'str')">Human</th>
                    <th class="sortable" onclick="sortTableBy('hdt-table',1,'num')">Mouse Mean TPM</th>
                    <th>Max Phase</th>
                    <th>Known HDT Drugs / Probes</th>
                    <th>Functional Role &amp; Safety Notes</th>
                  </tr>
                </thead>
                <tbody id="hdt-tbody"></tbody>
              </table>
            </div>
          </div>

          <div class="card">
            <div class="card-head">
              <div>
                <h2>Top Infected-Tissue Mouse Host Transcripts &amp; Human Reactome Pathways (60)</h2>
                <div class="meta-note">Crimson bars mark innate immune, chemokine, S100 nutritional immunity, and inflammasome effectors</div>
              </div>
            </div>
            <div id="host-top-bars-wrap" class="svg-track"></div>
            <div class="table-wrap" style="max-height:255px;">
              <table id="reactome-table">
                <thead>
                  <tr>
                    <th>Reactome ID</th><th>Immune / Cellular Pathway</th>
                    <th class="sortable" onclick="sortTableBy('reactome-table',2,'num')">Found</th>
                    <th class="sortable" onclick="sortTableBy('reactome-table',3,'num')">FDR</th>
                  </tr>
                </thead>
                <tbody id="reactome-tbody"></tbody>
              </table>
            </div>
          </div>
        </div>
      </div>

      <div id="clin-batch" class="subpanel clin-sub">
        <div class="card" ondragover="event.preventDefault()" ondrop="handleBatchSignatureDrop(event)">
          <div class="card-head">
            <div>
              <h2>Client-Side Batch Gene Signature Triage &amp; Exact Hypergeometric ORA Enrichment</h2>
              <div class="meta-note">Drop a <code>.txt/.csv/.tsv</code> gene list or paste locus tags (<code>BPS_RS*</code>), legacy Sanger IDs (<code>BPSL*/BPSS*</code>), or symbols &middot; Zero server upload</div>
            </div>
            <div style="display:flex;gap:7px;flex-wrap:wrap;">
              <button class="btn-subtle" onclick="loadSampleBatch('t3ss')">Demo: Secretion &amp; AMR Panel</button>
              <button class="btn-subtle" onclick="loadSampleBatch('inhost_top')">Demo: Top 35 Host-Induced Hubs</button>
              <label class="btn-subtle" style="cursor:pointer;color:var(--accent);border-color:rgba(0,112,155,0.35);">
                Upload File
                <input type="file" accept=".txt,.csv,.tsv" style="display:none;" onchange="handleBatchFileInput(this.files)">
              </label>
              <button class="btn-accent" onclick="runBatchTriageAndOra()">Score &amp; Run Exact ORA</button>
              <button class="btn-subtle" onclick="exportBatchNotebook()">Export <code>.ipynb</code> Notebook</button>
              <button class="btn-subtle" onclick="exportBatchTriageCSV()">Export CSV</button>
            </div>
          </div>
          <textarea id="batch-input" class="batch-area" placeholder="BPS_RS26365, sctV, tssL, tssH, bsaS, bsaT, tssI, penA, oprM, folA, amrB, pchE, wcbB..."></textarea>
          <div id="batch-summary-pills" style="margin:10px 0;"></div>

          <div class="grid-2">
            <div>
              <h3 style="font-size:0.88rem;margin:6px 0 8px;">Matched K96243 Loci Scorecard &amp; Multi-Omic Triage</h3>
              <div class="table-wrap" style="max-height:380px;">
                <table id="batch-triage-table">
                  <thead>
                    <tr>
                      <th class="sortable" onclick="sortTableBy('batch-triage-table',0,'str')">Gene</th>
                      <th class="sortable" onclick="sortTableBy('batch-triage-table',1,'str')">Symbol</th>
                      <th class="sortable" onclick="sortTableBy('batch-triage-table',2,'num')">Priority</th>
                      <th>Tier</th>
                      <th class="sortable" onclick="sortTableBy('batch-triage-table',4,'num')">Host log₂FC</th>
                      <th>Essential</th>
                      <th>Flags</th>
                    </tr>
                  </thead>
                  <tbody id="batch-triage-tbody"></tbody>
                </table>
              </div>
            </div>

            <div>
              <h3 style="font-size:0.88rem;margin:6px 0 8px;">Exact One-Sided Hypergeometric ORA (N = 6,425 Background, BH-FDR)</h3>
              <div id="ora-bars-wrap" class="svg-track" style="margin-bottom:10px;"></div>
              <div class="table-wrap" style="max-height:245px;">
                <table id="ora-results-table">
                  <thead>
                    <tr>
                      <th>Gene Set / Pathway</th>
                      <th class="sortable" onclick="sortTableBy('ora-results-table',1,'num')">Overlap</th>
                      <th class="sortable" onclick="sortTableBy('ora-results-table',2,'num')">Fold</th>
                      <th class="sortable" onclick="sortTableBy('ora-results-table',3,'num')">Exact p</th>
                      <th class="sortable" data-term="ora_fdr" onclick="sortTableBy('ora-results-table',4,'num')">BH FDR</th>
                    </tr>
                  </thead>
                  <tbody id="ora-results-tbody"></tbody>
                </table>
              </div>
            </div>
          </div>
        </div>
      </div>
    </section>

    <!-- ================================================================
         TAB 7: KATEX FORMULAS (F1-F18), CLIENT-SIDE SQL CONSOLE & REST API
         ================================================================ -->
    <section id="tab-docs" class="panel">
      <div class="view-bar">
        <div class="seg-group">
          <button class="seg-btn active" id="seg-doc-eq" onclick="switchSub('doc-sub','doc-eq',this); renderFormulaGallery();">KaTeX Mathematical Specification (F1&ndash;F18)</button>
          <button class="seg-btn" id="seg-doc-sql" onclick="switchSub('doc-sub','doc-sql',this); runClientSqlQuery();">In-Browser SQL / Table Query Console</button>
          <button class="seg-btn" id="seg-doc-api" onclick="switchSub('doc-sub','doc-api',this); renderApiAndTables();">88-Table Catalogue &amp; Static REST API (api/v1/)</button>
        </div>
        <button class="guide-btn" onclick="openGuideDrawer('docs')">&#9432; How this works</button>
      </div>

      <div id="doc-eq" class="subpanel doc-sub active">
        <div class="eq-grid" id="formula-cards-grid"></div>
      </div>

      <div id="doc-sql" class="subpanel doc-sub">
        <div class="card">
          <div class="card-head">
            <div>
              <h2>Zero-Server Read-Only SQL <code>SELECT</code> Console (In-Browser Query Engine)</h2>
              <div class="meta-note">Execute read-only <code>SELECT ... FROM &lt;table&gt; WHERE ... ORDER BY ... LIMIT ...</code> queries across all bundled Atlas tables directly in browser memory</div>
            </div>
            <div style="display:flex;gap:7px;">
              <button class="btn-accent" onclick="runClientSqlQuery()">Run Query</button>
              <button class="btn-subtle" onclick="exportSqlResultCSV()">Export Result CSV</button>
            </div>
          </div>
          <div class="controls">
            <select id="sql-preset-sel" onchange="document.getElementById('sql-query-box').value=this.value; runClientSqlQuery();" style="flex:1;">
              <option value="SELECT Gene, Symbol, Product, Target_Priority, Target_Tier, host_log2FC, essential FROM genes WHERE host_log2FC > 3 AND essential = 1 ORDER BY Target_Priority DESC LIMIT 25">Preset 1: Host-induced (log2FC &gt; 3) AND experimentally essential targets</option>
              <option value="SELECT Target_Symbol, Compound, Docking_Score_kcal_mol, MMGBSA_dG_Bind_kcal_mol, Human_ATP5F1B_dG_Bind_kcal_mol, ddG_Selectivity_vs_ATP5F1B, Selectivity_Window FROM schrodinger_mmgbsa_selectivity WHERE ddG_Selectivity_vs_ATP5F1B >= 3 ORDER BY ddG_Selectivity_vs_ATP5F1B DESC LIMIT 30">Preset 2: Bacterial-selective Prime MM-GBSA poses (ddG &ge; +3.0 kcal/mol vs Human ATP5F1B)</option>
              <option value="SELECT compound, category, MW, cLogP, TPSA, CNS_MPO, QED, gram_neg_entry_favorable FROM medchem_descriptors WHERE CNS_MPO >= 3.5 ORDER BY CNS_MPO DESC LIMIT 30">Preset 3: Neuro-melioidosis BBB-favorable compounds (CNS MPO &ge; 3.5)</option>
              <option value="SELECT Gene_Cluster, n_genes, label, top_kegg FROM atlas_gene_clusters ORDER BY n_genes DESC LIMIT 12">Preset 4: All 12 Gene Co-Expression UMAP functional clusters</option>
              <option value="SELECT drug, gene, locus_tag, change, mechanism_type, effect, pmid FROM resistance_mutations ORDER BY drug ASC LIMIT 25">Preset 5: Curated PubMed-verified clinical AMR resistance mutations</option>
              <option value="SELECT compound, drug_role, application_number, route, has_boxed_warning, faers_top5_reactions, dailymed_url FROM openfda_drug_labels ORDER BY has_boxed_warning DESC LIMIT 25">Preset 6: Official US FDA SPL drug labels, NDA/ANDA numbers &amp; top FAERS reactions</option>
              <option value="SELECT table_name, n_rows, n_cols, description FROM _tables ORDER BY n_rows DESC LIMIT 95">Preset 7: Full 88-table SQLite database registry sorted by row count</option>
            </select>
          </div>
          <textarea id="sql-query-box" class="batch-area" style="min-height:74px;">SELECT Gene, Symbol, Product, Target_Priority, Target_Tier, host_log2FC, essential FROM genes WHERE host_log2FC > 3 AND essential = 1 ORDER BY Target_Priority DESC LIMIT 25</textarea>
          <div id="sql-status-msg" class="meta-note" style="margin:8px 0;"></div>
          <div class="table-wrap" style="max-height:430px;" id="sql-result-wrap"></div>
        </div>
      </div>

      <div id="doc-api" class="subpanel doc-sub">
        <div class="grid-2">
          <div class="card">
            <div class="card-head">
              <div>
                <h2>Static REST JSON Web Services (<code>api/v1/</code> &amp; 6,425 Per-Gene Endpoints)</h2>
                <div class="meta-note">Zero-authentication CORS-enabled static JSON endpoints for Python, R, cURL, and workflow integration</div>
              </div>
            </div>
            <div class="table-wrap" style="max-height:340px;margin-bottom:12px;">
              <table>
                <thead><tr><th>Endpoint URL</th><th>Description</th></tr></thead>
                <tbody id="api-endpoints-tbody"></tbody>
              </table>
            </div>
            <div class="code-box"># Query any of the 6,425 K96243 genes as standalone REST JSON:
curl -s https://siddugayam.github.io/BPS_Transcriptome_Atlas/api/v1/genes/BPS_RS26365.json | jq .

# Or run the zero-dependency Python client:
python3 examples/bps_atlas_client.py https://siddugayam.github.io/BPS_Transcriptome_Atlas/api/v1 BPS_RS26365</div>
          </div>

          <div class="card">
            <div class="card-head">
              <div>
                <h2>SQLite Master Schema Registry (88 Registered Tables + 2 Views)</h2>
                <div class="meta-note">Full <code>190 MB</code> SQLite database and <code>320 MB</code> CSV/Parquet mirrors available in the Release Drive</div>
              </div>
              <input type="search" class="ctrl-input" id="schema-q" placeholder="Filter 88 tables..." oninput="renderApiAndTables()">
            </div>
            <div class="table-wrap" style="max-height:430px;">
              <table id="schema-reg-table">
                <thead>
                  <tr>
                    <th class="sortable" onclick="sortTableBy('schema-reg-table',0,'str')">Table Name</th>
                    <th class="sortable" onclick="sortTableBy('schema-reg-table',1,'num')">Rows</th>
                    <th class="sortable" onclick="sortTableBy('schema-reg-table',2,'num')">Cols</th>
                    <th>Description</th>
                  </tr>
                </thead>
                <tbody id="schema-reg-tbody"></tbody>
              </table>
            </div>
          </div>
        </div>
      </div>
    </section>

  </div>
</main>

<!-- About & Citation Footer Band -->
<section id="about-atlas" class="about-section">
  <div class="wrap">
    <div class="grid-2">
      <div>
        <h2 style="margin:0 0 8px;font-size:1.08rem;">About BPS Transcriptome Atlas (v1.5.0)</h2>
        <p style="margin:0 0 10px;color:var(--ink-2);max-width:72ch;">
          <strong>BPS Transcriptome Atlas</strong> unifies <strong>212 public RNA-seq libraries</strong> across <strong>18 SRA/ENA BioProjects</strong> for <em>Burkholderia pseudomallei</em> K96243 with UniProtKB enzymatic biochemistry &amp; molecule processing (<code>5,670</code> proteins), experimental TraDIS essentiality (Moule et al. 2014, <code>PMC3950516</code>), multi-layer co-expression / TF / STRING interactomes, 333 experimental RCSB PDB structures, Schrödinger 2026-3 <code>SiteMap</code> &amp; <code>Prime MM-GBSA</code> human mitochondrial <code>ATP5F1B</code> selectivity counter-screening, Bemis-Murcko scaffold-split ChEMBL QSAR / SALI activity cliffs, official US FDA SPL drug labels (<code>openFDA</code>), ClinicalTrials.gov v2 studies, PubMed cross-links, and dual-RNA-seq Host-Directed Therapy candidates.
        </p>
        <div style="display:flex;gap:8px;flex-wrap:wrap;">
          <a class="btn-subtle" href="manual.html">Technical &amp; KaTeX Manual</a>
          <a class="btn-subtle" href="api/v1/index.json" target="_blank" rel="noopener">REST API Manifest (<code>index.json</code>)</a>
          <a class="btn-subtle" href="https://drive.google.com/drive/folders/1Ydozb6S0UQMJqrKxLtBcCmOgWrFVK-Gn" target="_blank" rel="noopener">Download 190 MB SQLite &amp; Parquet Release &nearr;</a>
        </div>
      </div>
      <div>
        <div style="font-weight:650;margin-bottom:6px;font-size:0.86rem;">BibTeX Citation (Cite Atlas + Underlying BioProjects)</div>
        <div class="code-box" style="font-size:0.71rem;">@dataset{bps_transcriptome_atlas_v150,
  title   = {BPS Transcriptome Atlas (v1.5.0): Burkholderia pseudomallei K96243
             Transcriptome, Biochemistry, 3D ATP5F1B Selectivity, QSAR, openFDA &amp; HDT Portal},
  version = {1.5.0},
  year    = {2026},
  url     = {https://siddugayam.github.io/BPS_Transcriptome_Atlas/}
}</div>
      </div>
    </div>
  </div>
</section>

<footer>
  <div class="wrap" style="display:flex;justify-content:space-between;flex-wrap:wrap;gap:10px;">
    <span><strong>BPS Transcriptome Atlas v1.5.0</strong> &middot; <em>Burkholderia pseudomallei</em> K96243 &middot; Code: MIT / Data: CC BY 4.0</span>
    <span>Zero-server static architecture &middot; Bundled local <code>3Dmol.js</code>, <code>KaTeX</code> &amp; <code>RDKit 2D SVGs</code></span>
  </div>
</footer>

<!-- Floating KaTeX Glossary Term Popover -->
<div id="term-popover" class="popover" role="tooltip">
  <div class="pop-cat" id="pop-cat"></div>
  <div class="pop-title" id="pop-title"></div>
  <div class="pop-desc" id="pop-desc"></div>
  <div class="pop-math" id="pop-math"></div>
  <div class="pop-thresh" id="pop-thresh"></div>
  <div class="pop-cite" id="pop-cite"></div>
</div>

<!-- Universal Dark Plot Coordinate Tooltip -->
<div id="dyn-plot-tip"></div>

<!-- Slide-Over Contextual Guide Drawer -->
<div id="drawer-backdrop" class="drawer-backdrop" onclick="closeGuideDrawer()"></div>
<aside id="guide-drawer" class="drawer" aria-label="Section methodology guide">
  <div style="display:flex;justify-content:space-between;align-items:center;border-bottom:1px solid var(--line-soft);padding-bottom:10px;margin-bottom:14px;">
    <strong id="drawer-title" style="font-size:1rem;">How this works</strong>
    <button class="btn-subtle" onclick="closeGuideDrawer()">Close &times;</button>
  </div>
  <div id="drawer-body" style="font-size:0.84rem;color:var(--ink-2);line-height:1.6;"></div>
</aside>

<!-- Full-Screen Plot Inspection Lightbox -->
<div id="plot-lightbox" class="lightbox-backdrop" onclick="if(event.target===this)closePlotLightbox()">
  <div class="lightbox-card">
    <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:10px;">
      <strong id="lightbox-title">Plot Inspection</strong>
      <button class="btn-subtle" onclick="closePlotLightbox()">Close (Esc)</button>
    </div>
    <div id="lightbox-content"></div>
  </div>
</div>
"""
