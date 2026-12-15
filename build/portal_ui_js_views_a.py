#!/usr/bin/env python3
"""portal_ui_js_views_a.py — Interactive renderers for Tabs 1-3:
  - Tab 1: Gene, Domain/Operon Dual SVG Track, Full-Genome 6-Condition & 6-Contrast Scorecard,
           Multi-Gene Compare Heatmap (2-20 genes), Coding Variants (2,558), 6,425-Gene Catalogue
  - Tab 2: 212-Run Sample UMAP/PCA + 6-Axis Radar, 3,000-HVG Gene UMAP (12 Clusters),
           Adaptive-State Axes, 18-BioProject Methodology & 2,515-Gene In-Host Bubble Plot
  - Tab 3: 6-Contrast Volcano & MA Interactive Canvas, Rank-Permutation GSEA + Leading-Edge,
           ssGSEA Condition Activity Heatmap & Precomputed Module ORA
"""

PORTAL_JS_VIEWS_A = r"""
/* ============================================================================
   TAB 1: GENE, DOMAIN, OPERON & 3D DOCKED POSE EXPLORER
   ============================================================================ */
const VARIANT_COLS = (D.amr && D.amr.variants && D.amr.variants.cols) ? D.amr.variants.cols : [];
const ALL_VARIANTS = ((D.amr && D.amr.variants && D.amr.variants.rows) ? D.amr.variants.rows : []).map(r => {
  const o = {};
  for (let i = 0; i < VARIANT_COLS.length; i++) o[VARIANT_COLS[i]] = r[i];
  return o;
});
const VARIANTS_BY_GENE = new Map();
ALL_VARIANTS.forEach(v => {
  if (!VARIANTS_BY_GENE.has(v.Gene)) VARIANTS_BY_GENE.set(v.Gene, []);
  VARIANTS_BY_GENE.get(v.Gene).push(v);
});

function renderQuickGenePicker() {
  const mode = document.getElementById('exp-quick-tier').value;
  const sel = document.getElementById('exp-gene-select');
  if (!sel) return;
  const mf = (D.struct3d_manifest && D.struct3d_manifest.gene_to_key) ? D.struct3d_manifest.gene_to_key : {};
  const dockedOpt = document.querySelector('#exp-quick-tier option[value="DOCKED"]');
  if (dockedOpt) dockedOpt.textContent = `Offline 3D Bundled (${Object.keys(mf).length})`;
  let list = [];
  if (mode === 'DOCKED') {
    list = GENES.filter(g => mf[g.Gene]);
  } else if (mode === 'ESSENTIAL') {
    list = GENES.filter(g => g.essential === 1).slice(0, 250);
  } else if (mode === 'AMR') {
    list = GENES.filter(g => g.Is_AMR === 1 || g.dual_role === 1);
  } else if (mode === 'PDB') {
    list = GENES.filter(g => g.PDB).slice(0, 200);
  } else if (mode === 'DARK') {
    list = GENES.filter(g => D.details && D.details[g.Gene] && D.details[g.Gene].predicted_fn).slice(0, 250);
  } else {
    const flagIds = ['BPS_RS26365','BPS_RS23870','BPS_RS27565','BPS_RS27110','BPS_RS19195','BPS_RS19125','BPS_RS26400','BPS_RS27105','BPS_RS26940','BPS_RS30235','BPS_RS25500','BPS_RS14770','BPS_RS10980'];
    const flagGenes = flagIds.map(id => GENE_MAP.get(id)).filter(Boolean);
    const seen = new Set(flagGenes.map(g => g.Gene));
    list = [...flagGenes, ...GENES.filter(g => !seen.has(g.Gene)).slice(0, 180)];
  }
  sel.innerHTML = list.map(g => {
    const lbl = (g.Symbol && g.Symbol !== g.Gene)
      ? `${g.Symbol} (${g.Gene}) · P=${num(g.Target_Priority, 1)}`
      : `${g.Gene} · P=${num(g.Target_Priority, 1)}`;
    return `<option value="${escAttr(g.Gene)}" title="${escAttr(g.Product || '')}">${esc(lbl)}</option>`;
  }).join('');
  if (currentGene && list.some(g => g.Gene === currentGene.Gene)) sel.value = currentGene.Gene;
}

function stepGeneOrder(delta) {
  if (!currentGene) return;
  const idx = (currentGene._chrOrderIdx || 0) + delta;
  const next = GENES_BY_CHR_ORDER[(idx + GENES_BY_CHR_ORDER.length) % GENES_BY_CHR_ORDER.length];
  if (next) selectGene(next.Gene);
}

function copyCurrentGeneLink(btn) {
  if (!currentGene) return;
  const url = window.location.href.split('#')[0] + '#gene=' + currentGene.Gene;
  if (navigator.clipboard) {
    navigator.clipboard.writeText(url).then(() => {
      const old = btn.textContent;
      btn.textContent = 'Copied URL';
      setTimeout(() => { btn.textContent = old; }, 1300);
    });
  }
}

function selectGene(geneKey, preferredLigand = null) {
  const q = String(geneKey || '').trim().toUpperCase();
  const g = GENE_MAP.get(q) || GENES.find(x => (x.Symbol || '').toUpperCase() === q);
  if (!g) return;
  currentGene = g;
  if (activeTabId === 'tab-explorer') {
    history.replaceState(null, '', '#gene=' + g.Gene);
  }
  const inp = document.getElementById('exp-locus-input');
  if (inp) inp.value = g.Gene;
  const sel = document.getElementById('exp-gene-select');
  if (sel && Array.from(sel.options).some(o => o.value === g.Gene)) sel.value = g.Gene;

  const det = (D.details && D.details[g.Gene]) ? D.details[g.Gene] : {};
  const badges = [
    g.Target_Tier ? `<span class="pill pill-info">${esc(g.Target_Tier)} (${num(g.Target_Priority,1)})</span>` : '',
    g.essential === 1 ? '<span class="pill pill-ok" title="Moule et al. 2014 PMC3950516 K96243 TraDIS">TraDIS Essential</span>' : '',
    g.Is_Virulence === 1 ? '<span class="pill pill-warn">VFDB Virulence</span>' : '',
    g.Is_AMR === 1 ? '<span class="pill pill-bad">CARD AMR</span>' : '',
    g.dual_role === 1 ? '<span class="pill pill-bad">Dual-Role (AMR + In-Host)</span>' : '',
    g.Pathogenicity_candidate === 1 ? '<span class="pill pill-info" title="Present in B. mallei, absent in avirulent B. thailandensis">Pathogenicity Cand. (Bm+/Bt&minus;)</span>' : '',
  ].filter(Boolean).join('');
  document.getElementById('gd-badges').innerHTML = badges;

  updatePublicCrossRefBar(g, det);
  renderDualBiologicalTrack(g, det);
  renderGeneScorecardPanel(g, det);
  renderGeneEvidenceCard(g, det);
  if (document.getElementById('exp-exprdeep') && document.getElementById('exp-exprdeep').classList.contains('active')) {
    renderGeneDeepExpression(true);
  }
  populate3DControlsForGene(g, det, preferredLigand);
}

function updatePublicCrossRefBar(g, det) {
  document.getElementById('pubbar-locus-pill').textContent =
    `${g.Gene}${g.Legacy ? ' ('+g.Legacy+')' : ''}${g.Symbol ? ' · '+g.Symbol : ''} · ${fmtChr(g.Chr)}:${(g.Start || 0).toLocaleString()}..${(g.End || 0).toLocaleString()} (${g.Strand || '+'})`;
  const links = [];
  links.push(`<a class="xref-pill" href="api/v1/genes/${encodeURIComponent(g.Gene)}.json" target="_blank" rel="noopener">Static JSON API &nearr;</a>`);
  links.push(`<a class="xref-pill" href="https://www.ncbi.nlm.nih.gov/gene/?term=${encodeURIComponent(g.Gene)}" target="_blank" rel="noopener">NCBI Gene</a>`);
  if (g.UniProt) {
    const up = g.UniProt.split(';')[0].trim();
    links.push(`<a class="xref-pill" href="https://www.uniprot.org/uniprotkb/${encodeURIComponent(up)}" target="_blank" rel="noopener">UniProt ${esc(up)}</a>`);
    if (up !== 'Q63P43') {
      links.push(`<a class="xref-pill" href="https://alphafold.ebi.ac.uk/entry/${encodeURIComponent(up)}" target="_blank" rel="noopener">AlphaFold DB</a>`);
    }
  }
  if (g.PDB) {
    const p0 = g.PDB.split(';')[0].trim();
    links.push(`<a class="xref-pill" href="https://www.rcsb.org/structure/${encodeURIComponent(p0)}" target="_blank" rel="noopener">RCSB ${esc(p0)}</a>`);
  }
  if (g.KEGG) {
    const k0 = g.KEGG.split(';')[0].trim();
    links.push(`<a class="xref-pill" href="https://www.kegg.jp/entry/${encodeURIComponent(k0)}" target="_blank" rel="noopener">KEGG</a>`);
  }
  if (det.crossref && det.crossref.ChEMBL) {
    const c0 = String(det.crossref.ChEMBL).split(';')[0].trim();
    links.push(`<a class="xref-pill" href="https://www.ebi.ac.uk/chembl/target_report_card/${encodeURIComponent(c0)}/" target="_blank" rel="noopener">ChEMBL ${esc(c0)}</a>`);
  }
  if (det.biochem && det.biochem.rhea) {
    const rh0 = String(det.biochem.rhea).split(';')[0].trim();
    const rhNum = rh0.replace(/^RHEA:/i, '');
    if (rhNum) links.push(`<a class="xref-pill" href="https://www.rhea-db.org/rhea/${encodeURIComponent(rhNum)}" target="_blank" rel="noopener">${esc(rh0)} &nearr;</a>`);
  }
  if (det.biochem && det.biochem.pm_url) {
    const nPm = det.biochem.n_pm ? ` (${det.biochem.n_pm})` : '';
    links.push(`<a class="xref-pill" href="${escAttr(det.biochem.pm_url)}" target="_blank" rel="noopener">PubMed${esc(nPm)} &nearr;</a>`);
  }
  document.getElementById('public-datasets-links').innerHTML = links.join('');
}

/* Dual SVG Track: (A) Protein Domains, Pocket & Variants + (B) Chromosomal Operon & Island Neighbourhood */
function renderDualBiologicalTrack(g, det) {
  const wrap = document.getElementById('gene-track-svg-wrap');
  if (!wrap) return;
  const W = 1160, H = 190;
  const aaLen = Math.max(60, (det.alphafold_pae && det.alphafold_pae.seq_length)
    ? det.alphafold_pae.seq_length
    : Math.round(((g.End || 900) - (g.Start || 0)) / 3));
  const x0 = 172, x1 = W - 26, spanW = x1 - x0;
  const aaToX = pos => x0 + Math.max(0, Math.min(1, pos / aaLen)) * spanW;

  // Track A: De-overlap InterPro capsules across up to 2 clean lanes
  const rawDomains = (det.interpro || []).filter(d => d.start_pos && d.end_pos);
  const dbRank = db => {
    const s = String(db || '').toLowerCase();
    if (s.includes('pfam')) return 0;
    if (s.includes('cdd') || s.includes('ncbifam') || s.includes('tigr')) return 1;
    if (s.includes('smart') || s.includes('prosite')) return 2;
    return 3;
  };
  const sortedDomains = [...rawDomains].sort((a, b) => {
    const ra = dbRank(a.source_db), rb = dbRank(b.source_db);
    if (ra !== rb) return ra - rb;
    return (a.start_pos - b.start_pos) || ((b.end_pos - b.start_pos) - (a.end_pos - a.start_pos));
  });

  // Deduplicate nearly identical spans (>65% overlap with an already accepted domain) & pack into <= 2 lanes
  const chosenDomains = [];
  const laneEnds = [-999, -999];
  for (const d of sortedDomains) {
    const lenD = Math.max(1, d.end_pos - d.start_pos);
    const isDup = chosenDomains.some(c => {
      const ov = Math.max(0, Math.min(d.end_pos, c.end_pos) - Math.max(d.start_pos, c.start_pos));
      const lenC = Math.max(1, c.end_pos - c.start_pos);
      return (ov / Math.min(lenD, lenC)) > 0.68;
    });
    if (isDup && chosenDomains.length >= 2) continue;
    const sx = aaToX(d.start_pos), ex = Math.max(sx + 8, aaToX(d.end_pos));
    let lane = -1;
    if (sx >= laneEnds[0] + 4) lane = 0;
    else if (sx >= laneEnds[1] + 4) lane = 1;
    if (lane === -1) continue;
    laneEnds[lane] = ex;
    chosenDomains.push({ ...d, sx, ex, lane });
    if (chosenDomains.length >= 8) break;
  }
  const useTwoLanes = chosenDomains.some(d => d.lane === 1);

  const domColors = ['#00709b', '#0d9488', '#7c3aed', '#b06000', '#2563eb', '#db2777'];
  const domRects = chosenDomains.map((d, idx) => {
    const col = domColors[idx % domColors.length];
    const w = d.ex - d.sx;
    const yRect = useTwoLanes ? (d.lane === 0 ? 27 : 45) : 34;
    const hRect = useTwoLanes ? 15 : 20;
    const yTxt = useTwoLanes ? (yRect + 11) : 48;
    const maxChars = Math.floor((w - 10) / 6.1);
    const rawName = (d.entry_name || d.accession || '').replace(/_/g, ' ');
    const lbl = maxChars >= 7 ? smartTrunc(rawName, maxChars) : '';
    return `<g class="dom-cap" style="cursor:pointer;" onmousemove="showPlotTip(event,'${escAttr(d.entry_name || d.accession)}',['${escAttr(d.source_db || 'InterPro')} · ${escAttr(d.accession)} (${d.start_pos}–${d.end_pos} aa)','${d.is_interpro_n ? 'Deep-Learning InterPro-N annotation' : 'Curated signature (Click to zoom in 3D)'}'])" onmouseleave="hidePlotTip()" onclick="focusResidueRange3D(${d.start_pos},${d.end_pos})">
      <rect x="${d.sx.toFixed(1)}" y="${yRect}" width="${w.toFixed(1)}" height="${hRect}" rx="4.5" fill="${col}" fill-opacity="0.88"/>
      ${lbl ? `<text x="${((d.sx + d.ex) / 2).toFixed(1)}" y="${yTxt}" text-anchor="middle" font-size="9.6" font-weight="600" fill="#ffffff">${esc(lbl)}</text>` : ''}
    </g>`;
  }).join('');

  // Pocket residue ticks
  let pocketTicks = '';
  if (det.sitemap && det.sitemap[0] && det.sitemap[0].Pocket_Residues) {
    const pNums = (det.sitemap[0].Pocket_Residues.match(/\d+/g) || []).map(Number);
    const yTick0 = useTwoLanes ? 61 : 56;
    pocketTicks = pNums.map(rn => {
      const px = aaToX(rn);
      return `<line x1="${px.toFixed(1)}" y1="${yTick0}" x2="${px.toFixed(1)}" y2="${yTick0 + 6}" stroke="#d97706" stroke-width="1.8"/>`;
    }).join('');
  }

  // Expressed coding variant lollipops for this gene
  const gVars = VARIANTS_BY_GENE.get(g.Gene) || [];
  const yStemBase = useTwoLanes ? 27 : 34;
  const varStems = gVars.slice(0, 40).map(v => {
    const m = String(v.aa_change || '').match(/(\d+)/);
    const pos = m ? parseInt(m[1], 10) : Math.round(aaLen * 0.5);
    const vx = aaToX(pos);
    const isKnown = Boolean(v.matches_known_mutation);
    const isMis = v.effect === 'missense' || v.effect === 'nonsense';
    const col = isKnown ? '#c5221f' : (isMis ? '#d97706' : '#64748b');
    const r = isKnown ? 5.0 : 3.5;
    const yTop = isKnown ? 12 : 16;
    return `<g style="cursor:pointer;" onmousemove="showPlotTip(event,'${escAttr(g.Symbol || g.Gene)} ${escAttr(v.aa_change || v.effect)}',['${escAttr(fmtChr(v.Chr))}:${v.POS} ${escAttr(v.REF)}>${escAttr(v.ALT)} · AC=${v.AC}/${v.AN}','Effect: ${escAttr(v.effect)}${isKnown ? ' · Clinical resistance match: '+escAttr(v.matches_known_mutation) : ''}'])" onmouseleave="hidePlotTip()" onclick="focusResidueRange3D(${pos},${pos})">
      <line x1="${vx.toFixed(1)}" y1="${yTop}" x2="${vx.toFixed(1)}" y2="${yStemBase}" stroke="${col}" stroke-width="1.4"/>
      <circle cx="${vx.toFixed(1)}" cy="${yTop}" r="${r}" fill="${col}" stroke="#ffffff" stroke-width="1"/>
    </g>`;
  }).join('');

  // Track B: Genomic & Operon Neighbourhood (±4 genes on Chr)
  const nbrs = [];
  if (g.Chr && g.Gene_order !== null && g.Gene_order !== undefined) {
    for (let d = -4; d <= 4; d++) {
      const nb = ORDER_MAP.get(`${g.Chr}:${g.Gene_order + d}`);
      if (nb) nbrs.push(nb);
    }
  } else {
    nbrs.push(g);
  }
  const minStart = Math.min(...nbrs.map(n => n.Start || 0));
  const maxEnd = Math.max(...nbrs.map(n => n.End || (minStart + 1000)), minStart + 500);
  const gToX = bp => x0 + ((bp - minStart) / (maxEnd - minStart)) * spanW;

  const operonInfo = (g.Operon_ID && D.atlas && D.atlas.operons && D.atlas.operons[g.Operon_ID])
    ? D.atlas.operons[g.Operon_ID] : null;

  let lastGeneLblRight = -999;
  const geneArrows = nbrs.map(nb => {
    const gx0 = gToX(nb.Start || minStart);
    const gx1 = Math.max(gx0 + 18, gToX(nb.End || (minStart + 300)));
    const gw = gx1 - gx0;
    const head = Math.min(10, gw * 0.35);
    const yMid = 132, hHalf = 11;
    const pts = nb.Strand === '-'
      ? `${(gx0 + head).toFixed(1)},${yMid - hHalf} ${gx1.toFixed(1)},${yMid - hHalf} ${gx1.toFixed(1)},${yMid + hHalf} ${(gx0 + head).toFixed(1)},${yMid + hHalf} ${gx0.toFixed(1)},${yMid}`
      : `${gx0.toFixed(1)},${yMid - hHalf} ${(gx1 - head).toFixed(1)},${yMid - hHalf} ${gx1.toFixed(1)},${yMid} ${(gx1 - head).toFixed(1)},${yMid + hHalf} ${gx0.toFixed(1)},${yMid + hHalf}`;
    const isSelf = nb.Gene === g.Gene;
    const sameOp = g.Operon_ID && nb.Operon_ID === g.Operon_ID;
    const fill = isSelf ? '#c5221f' : (sameOp ? '#00709b' : (nb.Island_ID ? '#b06000' : '#94a3b8'));
    const lbl = smartTrunc(nb.Symbol || nb.Gene.replace('BPS_', ''), 12);
    const cxTxt = (gx0 + gx1) / 2;
    const estHalfW = lbl.length * 3.1;
    const canLabel = (isSelf || gw >= 34) && (cxTxt - estHalfW >= lastGeneLblRight + 4);
    if (canLabel) lastGeneLblRight = cxTxt + estHalfW;
    return `<g style="cursor:pointer;" onclick="selectGene('${escAttr(nb.Gene)}')" onmousemove="showPlotTip(event,'${escAttr(nb.Symbol || nb.Gene)} (${escAttr(nb.Gene)})',['${escAttr(nb.Product || '')}','${escAttr(fmtChr(nb.Chr))}:${(nb.Start||0).toLocaleString()}–${(nb.End||0).toLocaleString()} (${nb.Strand}) · Operon: ${escAttr(nb.Operon_ID || 'singleton')}${nb.Island_ID ? ' · Island '+escAttr(nb.Island_ID) : ''}'])" onmouseleave="hidePlotTip()">
      <polygon points="${pts}" fill="${fill}" fill-opacity="${isSelf ? '0.96' : '0.80'}" stroke="${isSelf ? '#111315' : '#ffffff'}" stroke-width="${isSelf ? '1.6' : '0.8'}"/>
      ${canLabel ? `<text x="${cxTxt.toFixed(1)}" y="158" text-anchor="middle" font-size="9.8" font-weight="${isSelf ? '700' : '500'}" fill="${isSelf ? '#c5221f' : '#475569'}">${esc(lbl)}</text>` : ''}
    </g>`;
  }).join('');

  const opSummary = operonInfo
    ? `Operon ${g.Operon_ID} (${operonInfo[0]} loci)`
    : 'Singleton transcript';
  const islSummary = g.Island_ID ? ` · Genomic Island ${g.Island_ID} (GC ${num(g.GC,1)}%)` : ` · GC ${num(g.GC,1)}% (GC3 ${num(g.GC3,1)}%)`;
  const spSummary = ` · B. thailandensis: ${g.Bthai_ortholog ? num(g.Bthai_pident,0)+'% id' : 'absent'} · B. mallei: ${g.In_Bmallei ? 'conserved' : 'absent'}`;

  wrap.innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}" role="img" aria-label="Protein domain and chromosomal operon track">
    <!-- Track A Label -->
    <text x="10" y="34" font-size="11.2" font-weight="700" fill="#202124">Protein Architecture</text>
    <text x="10" y="49" font-size="10" fill="#5f6368">${aaLen} aa · ${rawDomains.length} InterPro sigs</text>
    <text x="10" y="63" font-size="9.5" fill="#80868b">${gVars.length} RNA-seq coding variants</text>
    <rect x="${x0}" y="41" width="${spanW}" height="6" rx="3" fill="#e2e8f0"/>
    ${domRects}
    ${pocketTicks}
    ${varStems}
    <text x="${x0}" y="80" font-size="9.5" font-family="monospace" fill="#80868b">1 aa</text>
    <text x="${(x0 + spanW * 0.5).toFixed(1)}" y="80" text-anchor="middle" font-size="9.5" font-family="monospace" fill="#80868b">${Math.round(aaLen / 2)} aa ${det.alphafold_pae && det.alphafold_pae.mean_plddt ? '· AFv6 mean pLDDT '+det.alphafold_pae.mean_plddt+' ('+det.alphafold_pae.n_rigid_domains+' PAE domains)' : ''}</text>
    <text x="${x1}" y="80" text-anchor="end" font-size="9.5" font-family="monospace" fill="#80868b">${aaLen} aa</text>

    <line x1="10" y1="95" x2="${x1}" y2="95" stroke="#ebeef2" stroke-dasharray="3,3"/>

    <!-- Track B Label -->
    <text x="10" y="122" font-size="11.2" font-weight="700" fill="#202124">Operon &amp; Chromosome</text>
    <text x="10" y="137" font-size="10" fill="#5f6368">${esc(fmtChr(g.Chr))} &middot; ${(minStart / 1e6).toFixed(3)} Mb</text>
    <text x="10" y="151" font-size="9.5" font-weight="600" fill="#00709b">${esc(opSummary)}</text>
    <line x1="${x0}" y1="132" x2="${x1}" y2="132" stroke="#cbd5e1" stroke-width="2"/>
    ${geneArrows}
    <text x="${x0}" y="178" font-size="9.5" fill="#5f6368"><tspan fill="#c5221f" font-weight="700">&#9632;</tspan> Active locus &nbsp; <tspan fill="#00709b" font-weight="700">&#9632;</tspan> Shared operon &nbsp; <tspan fill="#b06000" font-weight="700">&#9632;</tspan> Genomic island${esc(islSummary)}${esc(spSummary)}</text>
  </svg>`;
  attachSvgHud('gene-track-svg-wrap', `BPS_${g.Gene}_Track`, `${g.Symbol || g.Gene} Architecture & Operon Track`);
}

function focusResidueRange3D(startAa, endAa) {
  if (!viewer3d) return;
  const resi = [];
  for (let r = startAa; r <= endAa; r++) resi.push(r);
  viewer3d.zoomTo({ hetflag: false, resi }, 380);
  viewer3d.render();
}

/* Right-Hand Gene Scorecard (Full-Genome 6-Condition TPM + 6-Contrast DESeq2) */
/* Right-Hand Gene Scorecard (9-Component Breakdown + 212-Run Box/Jitter + 6-Contrast Forest Plot) */
let scorecardExprScale = 'log2';
let scorecardShowJitter = true;

function setScorecardExprScale(mode) {
  scorecardExprScale = mode;
  if (currentGene) renderGeneScorecardPanel(currentGene, (D.details && D.details[currentGene.Gene]) || {});
}
function toggleScorecardJitter() {
  scorecardShowJitter = !scorecardShowJitter;
  if (currentGene) renderGeneScorecardPanel(currentGene, (D.details && D.details[currentGene.Gene]) || {});
}
function openDeepExprSubtab(partnerGene = null) {
  if (partnerGene) {
    const inp = document.getElementById('coexpr-partner-input');
    if (inp) inp.value = partnerGene;
  }
  switchSub('exp-sub', 'exp-exprdeep', document.getElementById('seg-exp-exprdeep'));
  renderGeneDeepExpression(!partnerGene);
  const el = document.getElementById('seg-exp-exprdeep');
  if (el) el.scrollIntoView({ behavior: 'smooth', block: 'start' });
}

function renderGeneScorecardPanel(g, det) {
  const panel = document.getElementById('gene-scorecard-panel');
  if (!panel) return;

  const exprArr = (OM.expr_by_gene && OM.expr_by_gene[g.Gene]) ? OM.expr_by_gene[g.Gene] : null;
  const condNames = OM.cond_names || ['Mouse_Infection','Human_Associated','Biofilm','Stress_Response','Mutant_Study','Pure_Bacterial'];
  const bpsCpm = exprArr ? exprArr[6] : null;
  const bmCpm = exprArr ? exprArr[7] : null;

  const sm0 = (det.sitemap && det.sitemap[0]) ? det.sitemap[0] : null;
  const structMetric = sm0 ? `Dscore ${sm0.Dscore}` : (g.PDB ? `PDB ${g.PDB.split(';')[0]}` : (g.UniProt ? `AF-${g.UniProt.split(';')[0]}` : 'Sequence'));

  // 1. Exact 9-Component Target Scorecard Waterfall Breakdown Bar
  const scBrk = computeScorecardBreakdown(g);
  const posSum = SC_COMP_META.reduce((acc, cm) => acc + Math.max(0, scBrk[cm.key] || 0), 0);
  const drawScale = posSum > 0 ? (Math.min(100, scBrk.total) / posSum) * 3.6 : 3.6;
  let curX = 0;
  const segRects = SC_COMP_META.map(cm => {
    const v = scBrk[cm.key] || 0;
    if (v <= 0.05) return '';
    const x = curX;
    curX += v;
    return `<rect x="${(x * drawScale).toFixed(1)}" y="2" width="${Math.max(1.5, v * drawScale).toFixed(1)}" height="11" fill="${cm.color}"
      onmousemove="showPlotTip(event,'${escAttr(cm.label)}',['Contribution: +${v.toFixed(1)} / ${cm.max} pts','Net Priority: ${num(scBrk.total,1)} (${escAttr(scBrk.tier)} tier)'])" onmouseleave="hidePlotTip()"/>`;
  }).join('');
  const amrPenBadge = scBrk.p_amr < 0 ? `<span style="color:var(--crimson);font-weight:600;">AMR ${scBrk.p_amr.toFixed(0)}</span>` : '';
  const scBarHtml = `<div style="background:var(--canvas);border:1px solid var(--line-soft);border-radius:8px;padding:6px 9px;">
    <div style="display:flex;justify-content:space-between;align-items:center;font-size:0.70rem;color:var(--ink-2);margin-bottom:3px;">
      <span><strong>Scorecard Evidence Decomposition</strong> (9-term additive)</span>
      <span class="mono">${amrPenBadge ? amrPenBadge + ' · ' : ''}Net <strong>${num(scBrk.total, 1)}</strong></span>
    </div>
    <svg viewBox="0 0 360 15" width="100%" height="15" style="display:block;border-radius:4px;overflow:hidden;background:#e2e8f0;">
      ${segRects}
      <line x1="${45 * 3.6}" y1="0" x2="${45 * 3.6}" y2="15" stroke="#475569" stroke-width="1" stroke-dasharray="2,2"/>
      <line x1="${65 * 3.6}" y1="0" x2="${65 * 3.6}" y2="15" stroke="#111315" stroke-width="1.2" stroke-dasharray="2,2"/>
    </svg>
    <div style="display:flex;flex-wrap:wrap;gap:3px 9px;margin-top:4px;font-size:0.66rem;color:var(--ink-3);">
      ${SC_COMP_META.filter(cm => (scBrk[cm.key] || 0) > 0.2).map(cm =>
        `<span class="leg-item"><i class="leg-box" style="background:${cm.color};"></i>${esc(cm.label.split(' ').slice(-1)[0])} +${scBrk[cm.key].toFixed(1)}</span>`
      ).join('') || '<span>Baseline unprioritized locus</span>'}
    </div>
  </div>`;

  // 2. Real 212-Sample Condition Box-and-Whisker + Individual Run Jitter Plot
  const samples = (D.atlas && D.atlas.samples) ? D.atlas.samples : [];
  const sampleVals = getGeneSampleValues(g.Gene, scorecardExprScale);
  let exprSvg = '<div class="meta-note">No quantified RNA-seq reads for this locus (unexpressed or tRNA/rRNA).</div>';

  if (sampleVals && samples.length === sampleVals.length) {
    const groups = condNames.map((c, ci) => {
      const pts = [];
      for (let i = 0; i < samples.length; i++) {
        if (samples[i].Study_Class === c) pts.push({ val: sampleVals[i], s: samples[i], idx: i });
      }
      return { cond: c, pts, st: computeBoxStats(pts.map(p => p.val)), meanRawTpm: exprArr ? (exprArr[ci] || 0) : 0 };
    });

    const allV = Array.from(sampleVals);
    const xMaxRaw = scorecardExprScale === 'log2'
      ? Math.max(4.0, Math.ceil(Math.max(...allV, 1) * 1.08))
      : Math.max(10, Math.max(... groups.map(gr => gr.st.p90), ...groups.map(gr => gr.st.mean), 1) * 1.22);
    const W = 456, rowH = 23, padL = 148, padR = 72, padT = 10, padB = 28;
    const pw = W - padL - padR, ph = groups.length * rowH;
    const H = padT + ph + padB;
    const sx = v => padL + (Math.max(0, Math.min(xMaxRaw, v)) / (xMaxRaw || 1)) * pw;
    const xTicks = niceLinearTicks(0, xMaxRaw, 4);

    let grid = `<rect x="${padL}" y="${padT}" width="${pw}" height="${ph}" fill="#ffffff"/>`;
    xTicks.forEach(tv => {
      const tx = sx(tv);
      grid += `<line x1="${tx.toFixed(1)}" y1="${padT}" x2="${tx.toFixed(1)}" y2="${padT + ph}" stroke="#eef1f5" stroke-width="1"/>`;
      grid += `<line x1="${tx.toFixed(1)}" y1="${padT + ph}" x2="${tx.toFixed(1)}" y2="${padT + ph + 3.5}" stroke="#94a3b8"/>`;
      grid += `<text x="${tx.toFixed(1)}" y="${padT + ph + 13}" text-anchor="middle" font-size="8.8" font-family="monospace" fill="#5f6368">${fmtTickVal(tv)}</text>`;
    });

    const shortCond = {
      Mouse_Infection: 'Mouse in vivo',
      Human_Associated: 'Human serum',
      Biofilm: 'Biofilm matrix',
      Stress_Response: 'In-vitro stress',
      Mutant_Study: 'Mutant panel',
      Pure_Bacterial: 'Pure culture',
    };

    const rowsSvg = groups.map((gr, i) => {
      const cy = padT + (i + 0.5) * rowH;
      const col = COND_COLORS[gr.cond] || '#00709b';
      const st = gr.st;
      const x10 = sx(st.p10), x25 = sx(st.q25), xMed = sx(st.med), x75 = sx(st.q75), x90 = sx(st.p90), xMean = sx(st.mean);
      const bh = 11;

      let jit = '';
      if (scorecardShowJitter) {
        gr.pts.forEach((p, pi) => {
          const jx = sx(p.val);
          const jy = cy + (((pi * 19) % 11) - 5) * 0.85;
          const linTpm = scorecardExprScale === 'log2' ? Math.max(0, Math.pow(2, p.val) - 1) : p.val;
          jit += `<circle cx="${jx.toFixed(1)}" cy="${jy.toFixed(1)}" r="1.9" fill="${col}" fill-opacity="0.46" style="cursor:pointer;"
            onclick="switchTab('tab-atlases'); selectSampleOnUmap('${escAttr(p.s.Sample_ID)}');"
            onmousemove="showPlotTip(event,'${escAttr(p.s.Sample_ID)} · ${escAttr(p.s.study_accession)}',['${escAttr(COND_LABELS[gr.cond])} (QC Tier ${escAttr(p.s.QC_Tier)})','TPM: ${linTpm.toFixed(2)} · log₂(TPM+1): ${Math.log2(linTpm + 1).toFixed(2)}','Context: ${escAttr(p.s.Perturbation || p.s.Specimen_Context || 'Baseline')}'])"
            onmouseleave="hidePlotTip()"/>`;
        });
      }

      const medDisp = st.med.toFixed(1);
      const iqrDisp = `${st.q25.toFixed(1)}–${st.q75.toFixed(1)}`;
      return `<g>
        ${i > 0 ? `<line x1="${padL}" y1="${(padT + i * rowH).toFixed(1)}" x2="${padL + pw}" y2="${(padT + i * rowH).toFixed(1)}" stroke="#f8fafc"/>` : ''}
        <text x="${padL - 6}" y="${(cy + 3.2).toFixed(1)}" text-anchor="end" font-size="9.6" font-weight="500" fill="#334155">${esc(shortCond[gr.cond] || gr.cond)} <tspan fill="#94a3b8" font-family="monospace" font-size="8.6">(n=${st.n})</tspan></text>
        ${jit}
        <g onmousemove="showPlotTip(event,'${escAttr(COND_LABELS[gr.cond])} (n = ${st.n} runs)',['Median: ${st.med.toFixed(2)} · IQR: ${iqrDisp} (${scorecardExprScale === 'log2' ? 'log₂ TPM+1' : 'TPM'})','Mean TPM: ${gr.meanRawTpm.toFixed(2)} · P10–P90: ${st.p10.toFixed(2)}–${st.p90.toFixed(2)}'])" onmouseleave="hidePlotTip()">
          <line x1="${x10.toFixed(1)}" y1="${cy.toFixed(1)}" x2="${x25.toFixed(1)}" y2="${cy.toFixed(1)}" stroke="${col}" stroke-width="1.3"/>
          <line x1="${x75.toFixed(1)}" y1="${cy.toFixed(1)}" x2="${x90.toFixed(1)}" y2="${cy.toFixed(1)}" stroke="${col}" stroke-width="1.3"/>
          <line x1="${x10.toFixed(1)}" y1="${(cy - 3.5).toFixed(1)}" x2="${x10.toFixed(1)}" y2="${(cy + 3.5).toFixed(1)}" stroke="${col}" stroke-width="1.2"/>
          <line x1="${x90.toFixed(1)}" y1="${(cy - 3.5).toFixed(1)}" x2="${x90.toFixed(1)}" y2="${(cy + 3.5).toFixed(1)}" stroke="${col}" stroke-width="1.2"/>
          <rect x="${x25.toFixed(1)}" y="${(cy - bh / 2).toFixed(1)}" width="${Math.max(2, x75 - x25).toFixed(1)}" height="${bh}" rx="2" fill="${col}" fill-opacity="0.22" stroke="${col}" stroke-width="1.4"/>
          <line x1="${xMed.toFixed(1)}" y1="${(cy - bh / 2).toFixed(1)}" x2="${xMed.toFixed(1)}" y2="${(cy + bh / 2).toFixed(1)}" stroke="${col}" stroke-width="2.4"/>
          <polygon points="${xMean.toFixed(1)},${(cy - 3.3).toFixed(1)} ${(xMean + 3.1).toFixed(1)},${cy.toFixed(1)} ${xMean.toFixed(1)},${(cy + 3.3).toFixed(1)} ${(xMean - 3.1).toFixed(1)},${cy.toFixed(1)}" fill="#111315"/>
        </g>
        <text x="${padL + pw + 6}" y="${(cy + 3.2).toFixed(1)}" font-size="9" font-family="monospace" fill="#202124">${medDisp} <tspan fill="#80868b">(${gr.meanRawTpm.toFixed(1)})</tspan></text>
      </g>`;
    }).join('');

    const axisUnitLbl = scorecardExprScale === 'log2' ? 'log₂(TPM + 1) across 212 runs · Right: Med (Mean TPM)' : 'Transcripts Per Million (TPM) · Right: Med (Mean TPM)';
    exprSvg = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
      ${grid}
      ${rowsSvg}
      <rect x="${padL}" y="${padT}" width="${pw}" height="${ph}" fill="none" stroke="#dadce0"/>
      <text x="${(padL + pw / 2).toFixed(1)}" y="${H - 3}" text-anchor="middle" font-size="9.4" font-weight="600" fill="#475569">${axisUnitLbl}</text>
    </svg>`;
  }

  // 3. Authentic 6-Contrast DESeq2 Forest Plot (log2FC ± 1.96 * lfcSE)
  const deArr = (OM.de_by_gene && OM.de_by_gene[g.Gene]) ? OM.de_by_gene[g.Gene] : null;
  const seArr = (OM.de_se_by_gene && OM.de_se_by_gene[g.Gene]) ? OM.de_se_by_gene[g.Gene] : null;
  const cList = OM.contrasts || ['host_vs_nonhost','mouse_vs_pure','host_vs_pure','stress_vs_pure','biofilm_vs_pure','mouse_vs_human'];
  const cPretty = {
    host_vs_nonhost: 'Host vs Non-host',
    mouse_vs_pure: 'Mouse vs Pure',
    host_vs_pure: 'Serum vs Pure',
    stress_vs_pure: 'Stress vs Pure',
    biofilm_vs_pure: 'Biofilm vs Pure',
    mouse_vs_human: 'Mouse vs Serum',
  };

  let deStripHtml = '';
  if (deArr) {
    const bmByC = (OM.de_bm_by_gene && OM.de_bm_by_gene[g.Gene]) ? OM.de_bm_by_gene[g.Gene] : null;
    const sigCut = -Math.log10(0.05);
    const fRows = cList.map((cn, i) => {
      const lfc = deArr[1 + i * 2];
      const nlp = deArr[2 + i * 2];
      const hasSe = Boolean(seArr && seArr[i] !== null && seArr[i] !== undefined);
      const se = hasSe ? seArr[i] : 0;
      const bm = (bmByC && bmByC[i] !== null && bmByC[i] !== undefined) ? bmByC[i] : deArr[0];
      return { cn, idx: i, lfc, nlp, se, hasSe, bm };
    });
    const maxAbs = Math.max(3.5, Math.min(10.5, Math.ceil(Math.max(...fRows.map(r => Math.abs(r.lfc || 0) + (r.hasSe ? 1.96 * r.se : 0)), 2.5))));
    const W = 456, rH = 20, padL = 112, padR = 98, padT = 8, padB = 26;
    const pw = W - padL - padR, ph = fRows.length * rH, H = padT + ph + padB;
    const sx = v => padL + ((Math.max(-maxAbs, Math.min(maxAbs, v)) + maxAbs) / (2 * maxAbs)) * pw;
    const fTicks = maxAbs >= 7 ? [-8, -4, -1, 0, 1, 4, 8].filter(t => Math.abs(t) <= maxAbs) : [-4, -2, -1, 0, 1, 2, 4].filter(t => Math.abs(t) <= maxAbs);

    let fGrid = `<rect x="${padL}" y="${padT}" width="${pw}" height="${ph}" fill="#ffffff"/>`;
    fGrid += `<rect x="${sx(-1).toFixed(1)}" y="${padT}" width="${(sx(1) - sx(-1)).toFixed(1)}" height="${ph}" fill="#f8fafc"/>`;
    fTicks.forEach(tv => {
      const tx = sx(tv);
      const isZ = tv === 0;
      const isCut = Math.abs(tv) === 1;
      fGrid += `<line x1="${tx.toFixed(1)}" y1="${padT}" x2="${tx.toFixed(1)}" y2="${padT + ph}" stroke="${isZ ? '#475569' : (isCut ? '#94a3b8' : '#eef1f5')}" stroke-width="${isZ ? '1.2' : '1'}" ${isCut ? 'stroke-dasharray="3,2"' : ''}/>`;
      fGrid += `<text x="${tx.toFixed(1)}" y="${padT + ph + 12}" text-anchor="middle" font-size="8.6" font-family="monospace" fill="#5f6368">${tv > 0 ? '+' + tv : tv}</text>`;
    });

    const fSvgRows = fRows.map((r, i) => {
      const cy = padT + (i + 0.5) * rH;
      if (r.lfc === null || r.lfc === undefined) {
        return `<text x="${padL - 6}" y="${(cy + 3).toFixed(1)}" text-anchor="end" font-size="9.4" fill="#64748b">${esc(cPretty[r.cn] || r.cn)}</text>
          <text x="${padL + pw + 6}" y="${(cy + 3).toFixed(1)}" font-size="8.8" font-family="monospace" fill="#94a3b8">NA</text>`;
      }
      const lo = r.lfc - 1.96 * r.se, hi = r.lfc + 1.96 * r.se;
      const sig = r.nlp !== null && r.nlp >= sigCut && Math.abs(r.lfc) >= 1.0;
      const col = sig ? (r.lfc > 0 ? '#c5221f' : '#00709b') : '#64748b';
      const xLo = sx(lo), xHi = sx(hi), xPt = sx(r.lfc);
      const pStars = r.nlp >= 3 ? '***' : (r.nlp >= 2 ? '**' : (r.nlp >= sigCut ? '*' : 'ns'));
      const ciTip = r.hasSe ? `log₂FC: ${(r.lfc>=0?'+':'')+r.lfc.toFixed(2)} ± ${(1.96*r.se).toFixed(2)} (95% CI: ${lo.toFixed(2)} to ${hi.toFixed(2)})` : `log₂FC: ${(r.lfc>=0?'+':'')+r.lfc.toFixed(2)} (lfcSE not reported)`;
      const whiskersSvg = r.hasSe
        ? `<line x1="${xLo.toFixed(1)}" y1="${cy.toFixed(1)}" x2="${xHi.toFixed(1)}" y2="${cy.toFixed(1)}" stroke="${col}" stroke-width="1.7"/>
        <line x1="${xLo.toFixed(1)}" y1="${(cy - 3).toFixed(1)}" x2="${xLo.toFixed(1)}" y2="${(cy + 3).toFixed(1)}" stroke="${col}" stroke-width="1.3"/>
        <line x1="${xHi.toFixed(1)}" y1="${(cy - 3).toFixed(1)}" x2="${xHi.toFixed(1)}" y2="${(cy + 3).toFixed(1)}" stroke="${col}" stroke-width="1.3"/>`
        : '';
      return `<g style="cursor:pointer;" onclick="switchTab('tab-de'); document.getElementById('de-contrast-sel').value='${r.idx}'; renderDePlot();"
        onmousemove="showPlotTip(event,'${escAttr(r.cn)} (DESeq2 Wald Test)',['${ciTip}','−log₁₀(BH padj): ${num(r.nlp,2)} · baseMean: ${num(r.bm,1)} (Click to open Volcano)'])"
        onmouseleave="hidePlotTip()">
        <text x="${padL - 6}" y="${(cy + 3.2).toFixed(1)}" text-anchor="end" font-size="9.4" font-weight="${sig ? '600' : '400'}" fill="${sig ? '#202124' : '#64748b'}">${esc(cPretty[r.cn] || r.cn)}</text>
        ${whiskersSvg}
        <circle cx="${xPt.toFixed(1)}" cy="${cy.toFixed(1)}" r="${sig ? '3.6' : '2.8'}" fill="${col}" stroke="#ffffff" stroke-width="0.9"/>
        <text x="${padL + pw + 6}" y="${(cy + 3.2).toFixed(1)}" font-size="8.8" font-family="monospace" font-weight="${sig ? '700' : '400'}" fill="${col}">${(r.lfc >= 0 ? '+' : '') + r.lfc.toFixed(2)} <tspan fill="#64748b">${pStars}</tspan></text>
      </g>`;
    }).join('');

    deStripHtml = `<div>
      <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:3px;">
        <span style="font-size:0.74rem;font-weight:650;color:var(--ink-2);">6-Contrast DESeq2 Forest Plot (log₂FC &plusmn; 95% CI)</span>
        <span class="meta-note" style="font-size:0.67rem;">*** padj&lt;0.001 &middot; * &lt;0.05</span>
      </div>
      <svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
        ${fGrid}
        ${fSvgRows}
        <rect x="${padL}" y="${padT}" width="${pw}" height="${ph}" fill="none" stroke="#dadce0"/>
        <text x="${(padL + pw / 2).toFixed(1)}" y="${H - 3}" text-anchor="middle" font-size="9.2" font-weight="600" fill="#475569">DESeq2 log₂ Fold-Change (Shaded: |log₂FC| &lt; 1.0)</text>
      </svg>
    </div>`;
  }

  // Function, Predicted dark-matter function, Protein features & Linked Drugs
  const notes = [];
  if (det.function_text) {
    notes.push(`<div><strong>UniProt Function:</strong> ${esc(smartTrunc(det.function_text, 240))}</div>`);
  }
  if (det.predicted_fn) {
    const pf = det.predicted_fn;
    notes.push(`<div style="background:#f8fafd;border-left:3px solid var(--accent);padding:6px 9px;border-radius:5px;">
      <strong>Guilt-by-Association Prediction:</strong> ${esc(pf.theme || pf.process || pf.pathway || 'Co-regulated module member')}
      <span class="meta-note">(${pf.n_nbrs} neighbors, max |r|=${num(pf.max_corr,2)} · hypothesis requiring wet-lab test)</span>
    </div>`);
  }
  const featBits = [];
  if (g.Accessibility) featBits.push(esc(g.Accessibility));
  if (g.n_transmembrane) featBits.push(`${g.n_transmembrane} TM helices`);
  if (g.signal_peptide) featBits.push('Signal peptide');
  if (g.n_active_site || g.n_binding_site) featBits.push(`${g.n_active_site||0} active / ${g.n_binding_site||0} binding sites`);
  if (det.protein_extra && det.protein_extra.n_ptm) featBits.push(`${det.protein_extra.n_ptm} PTMs`);
  if (featBits.length) notes.push(`<div><strong>Localization &amp; Topology:</strong> ${featBits.join(' · ')}</div>`);

  if (det.gene_drugs && det.gene_drugs.length) {
    const d0 = det.gene_drugs[0].drug;
    const svgThumb = CHEM2D[d0] ? `<div style="width:80px;height:50px;border:1px solid var(--line-soft);border-radius:6px;padding:2px;background:#fff;flex-shrink:0;cursor:pointer;" onclick="openDrugFromSearch('${escAttr(d0)}')" title="Inspect ${escAttr(d0)} in Clinical &amp; MedChem">${CHEM2D[d0]}</div>` : '';
    const dLinks = det.gene_drugs.map(d => `<a href="#tab=clinical" onclick="openDrugFromSearch('${escAttr(d.drug)}');return false;"><strong>${esc(d.drug)}</strong></a> (${esc(d.clinical_status)})`).join(', ');
    notes.push(`<div style="display:flex;gap:9px;align-items:center;">${svgThumb}<div><strong>Target-Family Drugs:</strong> ${dLinks}</div></div>`);
  }
  if (det.resistance_mutations && det.resistance_mutations.length) {
    notes.push(`<div style="color:var(--crimson);"><strong>Curated AMR Mutations:</strong> ${det.resistance_mutations.map(m => `${esc(m.drug)} (${esc(m.change)})`).join('; ')}</div>`);
  }

  const modTags = [g.Module, g.Gene_Cluster].filter(Boolean).join(' · ') || `${fmtChr(g.Chr)} (${g.Strand || '+'})`;
  const pocketSub = sm0
    ? ((sm0.Dscore || 0) >= 0.98 ? 'Druggable cavity' : 'Sub-druggable pocket')
    : (g.Druggable_Family ? smartTrunc(g.Druggable_Family, 22) : 'Annotated CDS');

  panel.innerHTML = `
    <div>
      <div style="display:flex;justify-content:space-between;align-items:baseline;gap:8px;flex-wrap:wrap;">
        <h3 style="margin:0;font-size:1.06rem;font-weight:700;">${esc(g.Symbol || g.Gene)} <span class="mono" style="font-size:0.80rem;color:var(--ink-2);font-weight:500;">${esc(g.Gene)}${g.Legacy ? ' · '+esc(g.Legacy) : ''}</span></h3>
        <span class="mono" style="font-size:0.71rem;color:var(--ink-3);">${esc(modTags)}</span>
      </div>
      <div style="font-size:0.80rem;color:var(--ink-2);margin-top:2px;">${esc(g.Product || 'Uncharacterized protein')}</div>
    </div>

    <div class="metric-tiles">
      <div class="m-tile">
        <span class="m-lbl" data-term="target_priority">Target Priority</span>
        <div class="m-val">${num(g.Target_Priority, 1)}</div>
        <div class="m-sub">${esc(g.Target_Tier || 'Unranked')} tier</div>
      </div>
      <div class="m-tile">
        <span class="m-lbl" data-term="host_lfc">In-Host log₂FC</span>
        <div class="m-val" style="color:${(g.host_log2FC || 0) > 1 ? 'var(--crimson)' : 'var(--ink)'};">${g.host_log2FC !== null && g.host_log2FC !== undefined ? (g.host_log2FC >= 0 ? '+' : '') + num(g.host_log2FC, 2) : '—'}</div>
        <div class="m-sub">padj ${sci(g.host_padj)}</div>
      </div>
      <div class="m-tile">
        <span class="m-lbl" data-term="dscore">3D / Pocket</span>
        <div class="m-val" style="font-size:0.86rem;">${esc(structMetric)}</div>
        <div class="m-sub">${esc(pocketSub)}</div>
      </div>
      <div class="m-tile">
        <span class="m-lbl" data-term="kpi_essential">TraDIS K96243</span>
        <div class="m-val" style="color:${g.essential === 1 ? 'var(--emerald)' : 'var(--ink-2)'};">${g.essential === 1 ? 'Essential' : 'Non-Ess.'}</div>
        <div class="m-sub">PMC3950516 (+10)</div>
      </div>
      <div class="m-tile">
        <span class="m-lbl">B.ps / B.mallei</span>
        <div class="m-val" style="font-size:0.88rem;">${bpsCpm !== null ? Math.round(bpsCpm) : '—'} / ${bmCpm !== null ? Math.round(bmCpm) : '—'}</div>
        <div class="m-sub">Mean CPM</div>
      </div>
      <div class="m-tile">
        <span class="m-lbl">Orthology</span>
        <div class="m-val">${g.Conservation_breadth !== null && g.Conservation_breadth !== undefined ? g.Conservation_breadth + '/4 spp' : '—'}</div>
        <div class="m-sub">${g.Broad_Spectrum ? 'Broad-spectrum' : 'Genus-restricted'}</div>
      </div>
    </div>

    ${scBarHtml}

    <div>
      <div style="display:flex;justify-content:space-between;align-items:center;gap:6px;flex-wrap:wrap;margin-bottom:4px;">
        <span style="font-size:0.74rem;font-weight:650;color:var(--ink-2);" data-term="tpm_norm">212-Run Condition Distribution (IQR + Whiskers)</span>
        <div style="display:inline-flex;align-items:center;gap:5px;">
          <div class="mini-seg">
            <button type="button" class="${scorecardExprScale === 'log2' ? 'active' : ''}" onclick="setScorecardExprScale('log2')">log₂(TPM+1)</button>
            <button type="button" class="${scorecardExprScale === 'linear' ? 'active' : ''}" onclick="setScorecardExprScale('linear')">Linear</button>
            <button type="button" class="${scorecardShowJitter ? 'active' : ''}" onclick="toggleScorecardJitter()" title="Toggle 212 individual RNA-seq run points">Dots</button>
          </div>
          <button type="button" class="btn-subtle" style="height:22px;padding:0 7px;font-size:0.68rem;" onclick="openDeepExprSubtab()">18 Studies &rarr;</button>
        </div>
      </div>
      ${exprSvg}
    </div>

    ${deStripHtml}

    <div style="font-size:0.76rem;color:var(--ink-2);display:flex;flex-direction:column;gap:5px;border-top:1px solid var(--line-soft);padding-top:8px;">
      ${notes.join('') || '<div>Standard K96243 annotated coding sequence.</div>'}
    </div>
  `;
}

function renderGeneEvidenceCard(g, det) {
  const card = document.getElementById('exp-evidence-card');
  if (!card) return;
  const blocks = [];

  // 0. UniProt Biochemistry, Molecule Processing & Curated PubMed Literature (v1.5.0)
  if (det.biochem) {
    const bc = det.biochem;
    const bioItems = [];
    if (g.EC_Number || bc.rhea) {
      const rheaPills = bc.rhea
        ? String(bc.rhea).split(';').map(x => x.trim()).filter(Boolean).map(rh => {
            const rhNum = rh.replace(/^RHEA:/i, '');
            return `<a class="xref-pill" href="https://www.rhea-db.org/rhea/${encodeURIComponent(rhNum)}" target="_blank" rel="noopener">${esc(rh)} &nearr;</a>`;
          }).join(' ')
        : '';
      bioItems.push(`<div><strong>Enzyme / Reaction IDs:</strong> ${g.EC_Number ? `<span class="pill pill-info mono">EC ${esc(g.EC_Number)}</span> ` : ''}${rheaPills || '<span class="meta-note">No Rhea ID assigned</span>'}</div>`);
    }
    if (bc.cat) bioItems.push(`<div><strong>Catalytic Activity:</strong> ${esc(bc.cat)}</div>`);
    if (bc.cof) bioItems.push(`<div><strong>Cofactors:</strong> ${esc(bc.cof)}</div>`);
    if (bc.path) bioItems.push(`<div><strong>Metabolic Pathway:</strong> ${esc(bc.path)}</div>`);
    if (bc.sub) bioItems.push(`<div><strong>Subunit Stoichiometry:</strong> ${esc(bc.sub)}</div>`);
    if (bc.reg) bioItems.push(`<div><strong>Activity Regulation:</strong> ${esc(bc.reg)}</div>`);
    if (bc.ptm) bioItems.push(`<div><strong>Post-Translational Notes:</strong> ${esc(bc.ptm)}</div>`);
    if (bc.proc) bioItems.push(`<div><strong>Molecule Processing &amp; Topology Spans:</strong> <span class="mono" style="font-size:0.74rem;">${esc(bc.proc)}</span></div>`);

    const metaPills = [];
    if (bc.rev) metaPills.push(`<span class="pill ${bc.rev === 'reviewed' ? 'pill-ok' : 'pill-neutral'}">${bc.rev === 'reviewed' ? 'UniProt Swiss-Prot Reviewed' : 'UniProt TrEMBL'}</span>`);
    if (bc.mass) metaPills.push(`<span class="pill pill-neutral mono">${Number(bc.mass).toLocaleString()} Da</span>`);
    if (bc.ncbi_url) metaPills.push(`<a class="xref-pill" href="${escAttr(bc.ncbi_url)}" target="_blank" rel="noopener">NCBI RefSeq Protein &nearr;</a>`);
    if (bc.ipr_url) metaPills.push(`<a class="xref-pill" href="${escAttr(bc.ipr_url)}" target="_blank" rel="noopener">InterPro Entry &nearr;</a>`);
    if (bc.str_url) metaPills.push(`<a class="xref-pill" href="${escAttr(bc.str_url)}" target="_blank" rel="noopener">STRING Network &nearr;</a>`);

    const pmidList = bc.pmids ? String(bc.pmids).split(';').map(s => s.trim()).filter(Boolean) : [];
    const pmidPills = pmidList.map(pm =>
      `<a class="xref-pill" href="https://pubmed.ncbi.nlm.nih.gov/${encodeURIComponent(pm)}/" target="_blank" rel="noopener">PMID ${esc(pm)} &nearr;</a>`
    ).join(' ');
    const pmSearchBtn = bc.pm_url
      ? `<a class="xref-pill" style="border-color:var(--accent);color:var(--accent);font-weight:600;" href="${escAttr(bc.pm_url)}" target="_blank" rel="noopener">Search All Locus Papers on PubMed &nearr;</a>`
      : '';

    blocks.push(`<div style="background:var(--canvas);border:1px solid var(--line-soft);border-radius:10px;padding:11px 13px;">
      <div style="display:flex;justify-content:space-between;align-items:center;gap:8px;flex-wrap:wrap;margin-bottom:7px;">
        <h3 style="font-size:0.88rem;margin:0;">Biochemistry, Molecule Processing &amp; Curated PubMed Literature</h3>
        <div style="display:flex;gap:5px;flex-wrap:wrap;">${metaPills.join('')}</div>
      </div>
      <div style="font-size:0.77rem;color:var(--ink-2);display:flex;flex-direction:column;gap:5px;line-height:1.48;">
        ${bioItems.length ? bioItems.join('') : '<div class="meta-note">No curated catalytic reaction or post-translational processing cleave span recorded in UniProtKB for this K96243 locus.</div>'}
        <div style="display:flex;align-items:center;gap:6px;flex-wrap:wrap;margin-top:3px;padding-top:6px;border-top:1px dashed var(--line-soft);">
          <strong style="font-size:0.75rem;color:var(--ink);">PubMed Literature (${bc.n_pm ? `${bc.n_pm} locus-specific` : 'K96243 reference'}):</strong>
          ${pmidPills}
          ${pmSearchBtn}
        </div>
      </div>
    </div>`);
  }

  // 1. Prime MM-GBSA / Glide SP poses for this gene
  const mmRows = ((D.selectivity && D.selectivity.mmgbsa) || []).filter(r => r.Gene === g.Gene);
  if (mmRows.length) {
    blocks.push(`<div>
      <h3 style="font-size:0.88rem;margin:0 0 6px;">Schrödinger Glide SP &amp; Prime MM-GBSA Selectivity vs. Human ATP5F1B (${mmRows.length} Complexes)</h3>
      <div class="table-wrap" style="max-height:215px;"><table>
        <thead><tr><th>3D</th><th>Compound</th><th>Glide SP</th><th>Bact. &Delta;G</th><th>Human &Delta;G</th><th>&Delta;&Delta;G Sel.</th><th>Window</th></tr></thead>
        <tbody>${mmRows.map(r => `<tr>
          <td><button class="btn-subtle" style="height:24px;padding:0 8px;" onclick="jumpToGene('${escAttr(g.Gene)}','${escAttr(r.Compound)}')">Pose</button></td>
          <td><strong>${esc(r.Compound)}</strong></td>
          <td class="mono">${num(r.Docking_Score_kcal_mol,2)}</td>
          <td class="mono">${num(r.MMGBSA_dG_Bind_kcal_mol,2)}</td>
          <td class="mono">${num(r.Human_ATP5F1B_dG_Bind_kcal_mol,2)}</td>
          <td class="mono"><strong>${r.ddG_Selectivity_vs_ATP5F1B !== null && r.ddG_Selectivity_vs_ATP5F1B !== undefined ? (r.ddG_Selectivity_vs_ATP5F1B >= 0 ? '+' : '') + num(r.ddG_Selectivity_vs_ATP5F1B,2) : '—'}</strong></td>
          <td><span class="pill ${(r.Selectivity_Window||'').startsWith('Selective')?'pill-ok':((r.Selectivity_Window||'').startsWith('Off')?'pill-bad':'pill-warn')}" title="${escAttr(r.Selectivity_Window)}">${esc(shortWindowLbl(r.Selectivity_Window))}</span></td>
        </tr>`).join('')}</tbody>
      </table></div>
    </div>`);
  }

  // 2. Experimental PDBs + Foldseek 3D Homologs
  if ((det.pdb_structures && det.pdb_structures.length) || (det.foldseek && det.foldseek.length)) {
    const pdbHtml = (det.pdb_structures && det.pdb_structures.length)
      ? `<div class="table-wrap" style="max-height:190px;"><table>
          <thead><tr><th>PDB</th><th>Res (&Aring;)</th><th>Method</th><th>Bound Ligands</th></tr></thead>
          <tbody>${det.pdb_structures.map(p => `<tr class="clickable" onclick="loadPdbInExplorer('${escAttr(g.Gene)}','${escAttr(p.pdb_id)}')">
            <td class="mono"><strong>${esc(p.pdb_id)}</strong></td><td class="mono">${p.resolution_A || '—'}</td><td>${esc(p.method)}</td><td>${esc(p.bound_ligands || 'apo')}</td>
          </tr>`).join('')}</tbody></table></div>` : '<div class="meta-note">No experimental RCSB PDB deposited for this locus.</div>';

    const fsHtml = (det.foldseek && det.foldseek.length)
      ? `<div class="table-wrap" style="max-height:190px;"><table>
          <thead><tr><th>DB</th><th>3D Homolog</th><th>Prob</th><th>SeqId%</th><th>Description</th></tr></thead>
          <tbody>${det.foldseek.map(f => `<tr>
            <td class="mono">${esc(f.database)}</td><td class="mono">${esc(f.target_id)}</td><td class="mono">${num(f.prob,3)}</td><td class="mono">${num(f.seq_identity,1)}</td><td>${esc(f.description)}</td>
          </tr>`).join('')}</tbody></table></div>` : '<div class="meta-note">Foldseek 3D alignments precomputed for prioritized virulence/dark-matter targets.</div>';

    blocks.push(`<div class="grid-equal">
      <div><h3 style="font-size:0.88rem;margin:0 0 6px;">Experimental RCSB PDB Structures</h3>${pdbHtml}</div>
      <div><h3 style="font-size:0.88rem;margin:0 0 6px;">Foldseek 3D Structural Homologs</h3>${fsHtml}</div>
    </div>`);
  }

  // 3. Transcriptional Regulation (TFs) & Top Co-Expressed Partners
  const regs = det.regulators || [];
  const coTop = det.coexpr_top || [];
  const tfCnt = det.tf_target_count || 0;
  if (regs.length || coTop.length || tfCnt > 0) {
    const regHtml = `<div>
      <h3 style="font-size:0.88rem;margin:0 0 6px;">Transcriptional Regulation (${regs.length} Upstream TFs${tfCnt ? ` · Regulates ${tfCnt} Targets` : ''})</h3>
      ${tfCnt ? `<div class="notice-banner" style="padding:6px 10px;margin-bottom:6px;font-size:0.75rem;">This locus acts as a candidate <strong>transcription factor</strong> regulating <strong>${tfCnt}</strong> downstream K96243 target genes.</div>` : ''}
      ${regs.length ? `<div style="display:flex;gap:5px;flex-wrap:wrap;">${regs.map(r =>
        `<button class="chip" onclick="selectGene('${escAttr(r[0])}')">${esc(r[1])} (&rho;=${num(r[2],2)})</button>`
      ).join('')}</div>` : '<div class="meta-note">No inferred upstream TF regulator in the curated regulatory network.</div>'}
    </div>`;
    const coHtml = `<div>
      <h3 style="font-size:0.88rem;margin:0 0 6px;">Top Co-Expressed Loci Across 212 Libraries (Click for 212-Run Scatter)</h3>
      ${coTop.length ? `<div style="display:flex;gap:5px;flex-wrap:wrap;">${coTop.map(c =>
        `<button class="chip" onclick="openDeepExprSubtab('${escAttr(c[0])}')" title="Plot 212-run regression scatter against ${escAttr(c[1])}">${esc(c[1])} (r=${num(c[2],2)}) &nearr;</button>`
      ).join('')}</div>` : '<div class="meta-note">Not a high-degree hub in the Spearman |&rho;|&ge;0.85 backbone; open <strong>18-Study Expression &amp; Co-Expression Scatter</strong> above to test any partner locus.</div>'}
    </div>`;
    blocks.push(`<div class="grid-equal">${regHtml}${coHtml}</div>`);
  }

  // 4. GO Terms, KEGG Pathways, STRING PPIs & ChEMBL Bioactivities
  const goList = det.go_terms || [];
  const keggList = det.kegg_paths || [];
  const ppiList = det.ppi || [];
  const cbaList = det.chembl_hits || [];

  blocks.push(`<div class="grid-equal">
    <div>
      <h3 style="font-size:0.88rem;margin:0 0 6px;">Gene Ontology (${goList.length}) &amp; KEGG Pathways (${keggList.length})</h3>
      <div style="font-size:0.78rem;color:var(--ink-2);line-height:1.6;">
        ${keggList.length ? '<div><strong>KEGG:</strong> ' + keggList.map(k => `<span class="pill pill-info">${esc(k[0])}: ${esc(k[1])}</span>`).join(' ') + '</div>' : ''}
        ${goList.length ? '<div style="margin-top:6px;"><strong>GO:</strong> ' + goList.map(x => `<span class="pill pill-neutral">[${esc(x[1])}] ${esc(x[2])} (${esc(x[0])})</span>`).join(' ') + '</div>' : '<div class="meta-note">No curated GO/KEGG terms mapped.</div>'}
      </div>
    </div>
    <div>
      <h3 style="font-size:0.88rem;margin:0 0 6px;">STRING Physical/Functional Partners (${ppiList.length}) &amp; ChEMBL Hits (${cbaList.length})</h3>
      ${ppiList.length ? `<div style="margin-bottom:8px;display:flex;gap:5px;flex-wrap:wrap;">${ppiList.map(p =>
        `<button class="chip" onclick="selectGene('${escAttr(p.partner_gene)}')">${esc(p.partner_symbol)} (${num(p.score,2)}${p.same_operon ? ' · Operon' : ''}${p.coexpr ? ' · CoExpr' : ''})</button>`
      ).join('')}</div>` : '<div class="meta-note">No high-confidence STRING (>=0.70) edges for this locus.</div>'}
      ${cbaList.length ? `<div class="table-wrap" style="max-height:140px;"><table>
        <thead><tr><th>ChEMBL ID</th><th>Compound</th><th>Assay</th><th>Potency</th></tr></thead>
        <tbody>${cbaList.map(c => `<tr><td class="mono">${esc(c.molecule_chembl_id)}</td><td>${esc(c.compound_name)}</td><td>${esc(c.standard_type)}</td><td class="mono">${esc(c.standard_value)} ${esc(c.standard_units)}</td></tr>`).join('')}</tbody>
      </table></div>` : ''}
    </div>
  </div>`);

  card.innerHTML = `<div style="display:flex;flex-direction:column;gap:16px;">${blocks.join('')}</div>`;
}

/* 18-BioProject Study Distribution Boxplot & 212-Run Gene-vs-Gene Co-Expression Regression Scatter */
function renderGeneDeepExpression(autoPickPartner = false) {
  const g = currentGene;
  if (!g) return;
  const det = (D.details && D.details[g.Gene]) ? D.details[g.Gene] : {};
  const samples = (D.atlas && D.atlas.samples) ? D.atlas.samples : [];
  const studiesMeta = {};
  ((D.atlas && D.atlas.studies_meth) || []).forEach(s => { studiesMeta[s.study_accession] = s; });

  const scaleMode = (document.getElementById('deep-expr-scale') || {}).value || 'log2';
  document.getElementById('deep-study-title').textContent =
    `${g.Symbol || g.Gene} (${g.Gene}) — Expression Across All 18 SRA/ENA BioProjects (212 Runs)`;

  const sBoxWrap = document.getElementById('deep-study-boxplot-wrap');
  const vals = getGeneSampleValues(g.Gene, scaleMode);
  if (!vals || vals.length !== samples.length) {
    sBoxWrap.innerHTML = '<div style="padding:18px;color:var(--ink-2);">No quantified RNA-seq reads for this locus across the 212 libraries.</div>';
  } else {
    const byStudy = new Map();
    for (let i = 0; i < samples.length; i++) {
      const stId = samples[i].study_accession;
      if (!byStudy.has(stId)) byStudy.set(stId, []);
      byStudy.get(stId).push({ v: vals[i], s: samples[i] });
    }
    const groups = Array.from(byStudy.entries()).map(([stId, pts]) => {
      const st = computeBoxStats(pts.map(p => p.v));
      const domCond = pts[0].s.Study_Class;
      return { stId, pts, st, domCond, meta: studiesMeta[stId] || {} };
    }).sort((a, b) => (b.st.med - a.st.med) || (b.st.mean - a.st.mean));

    const xMax = scaleMode === 'log2'
      ? Math.max(4, Math.ceil(Math.max(...Array.from(vals), 1) * 1.08))
      : Math.max(10, Math.max(...groups.map(gr => gr.st.p90), 1) * 1.25);

    const W = 640, rH = 22, padL = 148, padR = 76, padT = 30, padB = 38;
    const pw = W - padL - padR, ph = groups.length * rH, H = padT + ph + padB;
    const xTicks = niceLinearTicks(0, xMax, 5);
    const { sx, bg, frame } = buildSvgAxes({
      padL, padT, pw, ph, xMin: 0, xMax, yMin: 0, yMax: 1,
      xTicks, yTicks: [],
      xLabel: scaleMode === 'log2' ? 'Expression log₂(TPM + 1) · Right: Median [IQR]' : 'Expression (Linear TPM) · Right: Median [IQR]',
      yLabel: ''
    });

    const rowsSvg = groups.map((gr, i) => {
      const cy = padT + (i + 0.5) * rH;
      const col = COND_COLORS[gr.domCond] || '#00709b';
      const st = gr.st;
      const x10 = sx(st.p10), x25 = sx(st.q25), xMed = sx(st.med), x75 = sx(st.q75), x90 = sx(st.p90);
      const dots = gr.pts.map((p, pi) => {
        const jx = sx(p.v);
        const jy = cy + (((pi * 17) % 9) - 4) * 0.9;
        return `<circle cx="${jx.toFixed(1)}" cy="${jy.toFixed(1)}" r="2.2" fill="${col}" fill-opacity="0.52"
          onmousemove="showPlotTip(event,'${escAttr(p.s.Sample_ID)} (${escAttr(gr.stId)})',['${escAttr(COND_LABELS[p.s.Study_Class] || p.s.Study_Class)} · QC ${escAttr(p.s.QC_Tier)}','Value: ${p.v.toFixed(2)} (${scaleMode})','Treatment: ${escAttr(gr.meta.treatment_condition || p.s.Perturbation || 'Baseline')}'])"
          onmouseleave="hidePlotTip()"/>`;
      }).join('');
      return `<g>
        <text x="${padL - 7}" y="${(cy + 3.2).toFixed(1)}" text-anchor="end" font-size="9.5" font-family="monospace" font-weight="600" fill="#334155">${esc(gr.stId)} <tspan font-weight="400" fill="#94a3b8">(n=${st.n})</tspan></text>
        ${dots}
        <line x1="${x10.toFixed(1)}" y1="${cy.toFixed(1)}" x2="${x25.toFixed(1)}" y2="${cy.toFixed(1)}" stroke="${col}" stroke-width="1.3"/>
        <line x1="${x75.toFixed(1)}" y1="${cy.toFixed(1)}" x2="${x90.toFixed(1)}" y2="${cy.toFixed(1)}" stroke="${col}" stroke-width="1.3"/>
        <rect x="${x25.toFixed(1)}" y="${(cy - 5.2).toFixed(1)}" width="${Math.max(2, x75 - x25).toFixed(1)}" height="10.4" rx="2" fill="${col}" fill-opacity="0.22" stroke="${col}" stroke-width="1.4"/>
        <line x1="${xMed.toFixed(1)}" y1="${(cy - 5.2).toFixed(1)}" x2="${xMed.toFixed(1)}" y2="${(cy + 5.2).toFixed(1)}" stroke="${col}" stroke-width="2.4"/>
        <text x="${padL + pw + 6}" y="${(cy + 3.2).toFixed(1)}" font-size="8.8" font-family="monospace" fill="#202124">${st.med.toFixed(1)} <tspan fill="#80868b">[${st.q25.toFixed(1)}–${st.q75.toFixed(1)}]</tspan></text>
      </g>`;
    }).join('');

    const legHtml = `<div class="plot-legend">` +
      Object.entries(COND_COLORS).map(([k, col]) => `<span class="leg-item"><i class="leg-box" style="background:${col};"></i>${esc(COND_LABELS[k] || k)}</span>`).join('') +
      `</div>`;
    sBoxWrap.innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
      <text x="${padL}" y="18" font-size="10.8" font-weight="600" fill="#202124">18 BioProjects Ranked by Median ${esc(g.Symbol || g.Gene)} Expression</text>
      ${bg}${rowsSvg}${frame}
    </svg>${legHtml}`;
    attachSvgHud('deep-study-boxplot-wrap', `BPS_${g.Gene}_18Studies_Boxplot`, `${g.Symbol || g.Gene} Expression Across 18 BioProjects`);
  }

  // Right card: 212-Run Gene-vs-Gene Co-Expression Regression Scatter
  const pInp = document.getElementById('coexpr-partner-input');
  const quickDiv = document.getElementById('coexpr-quick-partners');
  const coList = (det.coexpr_top || []).slice(0, 4).map(x => [x[0], `${x[1]} (r=${num(x[2],2)})`]);
  const opPeers = g.Operon_ID
    ? GENES.filter(x => x.Operon_ID === g.Operon_ID && x.Gene !== g.Gene).slice(0, 4).map(x => [x.Gene, `${x.Symbol || x.Gene} (Operon)`])
    : [];
  const sugg = [...coList, ...opPeers].filter((v, idx, arr) => arr.findIndex(t => t[0] === v[0]) === idx).slice(0, 5);

  if (quickDiv) {
    quickDiv.innerHTML = sugg.map(([gid, lbl]) =>
      `<button type="button" class="chip" style="padding:2px 8px;font-size:0.70rem;" onclick="document.getElementById('coexpr-partner-input').value='${escAttr(gid)}';renderGeneDeepExpression(false);">${esc(lbl)}</button>`
    ).join('');
  }
  if ((autoPickPartner || !pInp.value.trim() || pInp.value.trim().toUpperCase() === g.Gene) && sugg.length) {
    pInp.value = sugg[0][0];
  }
  const qPartner = (pInp.value || '').trim().toUpperCase();
  let partner = GENE_MAP.get(qPartner) || GENES.find(x => x.Gene !== g.Gene && x.Target_Tier === 'Top') || GENES[1];
  if (partner.Gene === g.Gene) partner = GENES.find(x => x.Gene !== g.Gene) || GENES[0];

  document.getElementById('deep-coexpr-title').textContent =
    `212-Run Co-Expression: ${g.Symbol || g.Gene} vs. ${partner.Symbol || partner.Gene}`;

  const xsArr = getGeneSampleLog2Tpm(g.Gene);
  const ysArr = getGeneSampleLog2Tpm(partner.Gene);
  const scWrap = document.getElementById('deep-coexpr-scatter-wrap');
  if (!xsArr || !ysArr) {
    scWrap.innerHTML = '<div style="padding:18px;color:var(--ink-2);">One of the selected loci has no quantified reads across the 212 runs.</div>';
    return;
  }

  const reg = computeRegressionStats(xsArr, ysArr);
  const xMax = Math.max(3, Math.ceil(Math.max(...Array.from(xsArr)) * 1.08));
  const yMax = Math.max(3, Math.ceil(Math.max(...Array.from(ysArr)) * 1.08));
  const W = 600, H = 400, padL = 56, padR = 24, padT = 32, padB = 44;
  const pw = W - padL - padR, ph = H - padT - padB;
  const { sx, sy, bg, frame } = buildSvgAxes({
    padL, padT, pw, ph, xMin: 0, xMax, yMin: 0, yMax,
    xLabel: `${g.Symbol || g.Gene} (${g.Gene}) log₂(TPM + 1)`,
    yLabel: `${partner.Symbol || partner.Gene} (${partner.Gene}) log₂(TPM + 1)`
  });

  // Exact geometric clipping of OLS regression line y = reg.slope * x + reg.intercept to [0, xMax] x [0, yMax]
  const clipPts = [];
  const addClipPt = (px, py) => {
    if (px >= -1e-6 && px <= xMax + 1e-6 && py >= -1e-6 && py <= yMax + 1e-6) {
      const cx = Math.max(0, Math.min(xMax, px)), cy = Math.max(0, Math.min(yMax, py));
      if (!clipPts.some(q => Math.hypot(q[0] - cx, q[1] - cy) < 1e-4)) clipPts.push([cx, cy]);
    }
  };
  addClipPt(0, reg.intercept);
  addClipPt(xMax, reg.slope * xMax + reg.intercept);
  if (Math.abs(reg.slope) > 1e-12) {
    addClipPt((0 - reg.intercept) / reg.slope, 0);
    addClipPt((yMax - reg.intercept) / reg.slope, yMax);
  }
  clipPts.sort((a, b) => a[0] - b[0]);
  const regLine = clipPts.length >= 2
    ? `<line x1="${sx(clipPts[0][0]).toFixed(1)}" y1="${sy(clipPts[0][1]).toFixed(1)}" x2="${sx(clipPts[clipPts.length - 1][0]).toFixed(1)}" y2="${sy(clipPts[clipPts.length - 1][1]).toFixed(1)}" stroke="#111315" stroke-width="1.8" stroke-dasharray="5,3"/>`
    : '';

  const dots = samples.map((s, i) => {
    const col = COND_COLORS[s.Study_Class] || '#00709b';
    return `<circle cx="${sx(xsArr[i]).toFixed(1)}" cy="${sy(ysArr[i]).toFixed(1)}" r="4.1" fill="${col}" fill-opacity="0.80" stroke="#ffffff" stroke-width="0.8" style="cursor:pointer;"
      onclick="switchTab('tab-atlases'); selectSampleOnUmap('${escAttr(s.Sample_ID)}');"
      onmousemove="showPlotTip(event,'${escAttr(s.Sample_ID)} · ${escAttr(s.study_accession)}',['${escAttr(COND_LABELS[s.Study_Class] || s.Study_Class)}','${escAttr(g.Symbol || g.Gene)}: ${xsArr[i].toFixed(2)} · ${escAttr(partner.Symbol || partner.Gene)}: ${ysArr[i].toFixed(2)}'])"
      onmouseleave="hidePlotTip()"/>`;
  }).join('');

  const statBox = `<rect x="${padL + 10}" y="${padT + 8}" width="218" height="44" rx="6" fill="rgba(255,255,255,0.93)" stroke="#cbd5e1"/>
    <text x="${padL + 18}" y="${padT + 24}" font-size="10" font-family="monospace" font-weight="700" fill="#111315">Pearson r = ${reg.r >= 0 ? '+' : ''}${reg.r.toFixed(3)} (R² = ${reg.r2.toFixed(3)})</text>
    <text x="${padL + 18}" y="${padT + 40}" font-size="9.8" font-family="monospace" fill="#00709b">Spearman ρ = ${reg.rho >= 0 ? '+' : ''}${reg.rho.toFixed(3)} · n = ${reg.n} runs</text>`;

  scWrap.innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
    ${bg}${regLine}${dots}${statBox}${frame}
  </svg>
  <div class="plot-legend">
    <span class="leg-item"><span class="leg-line" style="background:#111315;"></span>OLS Linear Fit (y = ${reg.slope.toFixed(2)}x ${reg.intercept >= 0 ? '+' : '−'} ${Math.abs(reg.intercept).toFixed(2)})</span>
    <span class="meta-note" style="margin-left:auto;">Click any sample circle to inspect on 212-Run UMAP</span>
  </div>`;
  attachSvgHud('deep-coexpr-scatter-wrap', `BPS_CoExpr_${g.Gene}_vs_${partner.Gene}`, `212-Run Co-Expression: ${g.Symbol || g.Gene} vs ${partner.Symbol || partner.Gene}`);
}

/* Multi-Gene Compare Heatmap (2-20 Genes) */
let lastCompareRows = [];
function loadComparePreset(kind) {
  const inp = document.getElementById('cmp-genes-input');
  if (kind === 'atpases') {
    inp.value = 'sctN, sctV, bsaS, bsaT, tssH, tssL, tssI, BPS_RS27075';
  } else if (kind === 'operon' && currentGene) {
    const op = currentGene.Operon_ID;
    const members = op ? GENES.filter(g => g.Operon_ID === op).map(g => g.Symbol || g.Gene) : [];
    if (members.length >= 2) inp.value = members.slice(0, 16).join(', ');
    else {
      const nbrs = [];
      for (let d = -3; d <= 3; d++) {
        const nb = ORDER_MAP.get(`${currentGene.Chr}:${(currentGene.Gene_order || 0) + d}`);
        if (nb) nbrs.push(nb.Symbol || nb.Gene);
      }
      inp.value = nbrs.join(', ');
    }
  } else if (kind === 'amr') {
    inp.value = 'penA, amrA, amrB, oprA, bpeA, bpeB, oprB, bpeE, bpeF, oprC, folA, gyrA';
  }
  renderCompareGenes();
}
function addActiveGeneToCompare() {
  if (!currentGene) return;
  const inp = document.getElementById('cmp-genes-input');
  const tag = currentGene.Symbol || currentGene.Gene;
  if (!inp.value.toUpperCase().includes(tag.toUpperCase())) {
    inp.value = inp.value ? `${inp.value}, ${tag}` : tag;
    renderCompareGenes();
  }
}

function renderCompareGenes() {
  const raw = (document.getElementById('cmp-genes-input').value || '');
  const scale = document.getElementById('cmp-scale').value;
  const tokens = Array.from(new Set(raw.split(/[\s,;]+/).map(s => s.trim()).filter(Boolean)));
  const matched = [];
  const seen = new Set();
  tokens.forEach(t => {
    const g = GENE_MAP.get(t.toUpperCase());
    if (g && !seen.has(g.Gene) && matched.length < 20) { seen.add(g.Gene); matched.push(g); }
  });
  const wrap = document.getElementById('cmp-heatmap-wrap');
  const tblWrap = document.getElementById('cmp-table-wrap');
  if (matched.length < 2) {
    wrap.innerHTML = '<div style="padding:18px;color:var(--ink-2);">Enter at least 2 valid K96243 locus tags or symbols to render the comparative condition heatmap.</div>';
    tblWrap.innerHTML = '';
    return;
  }
  const conds = OM.cond_names || ['Mouse_Infection','Human_Associated','Biofilm','Stress_Response','Mutant_Study','Pure_Bacterial'];
  const matrix = matched.map(g => {
    const arr = (OM.expr_by_gene && OM.expr_by_gene[g.Gene]) ? OM.expr_by_gene[g.Gene] : [0,0,0,0,0,0,0,0];
    const vals = conds.map((_, i) => arr[i] || 0);
    let disp = vals;
    if (scale === 'log2') disp = vals.map(v => Math.log2(v + 1));
    else if (scale === 'zscore') {
      const m = vals.reduce((a, b) => a + b, 0) / vals.length;
      const sd = Math.sqrt(vals.reduce((a, b) => a + (b - m) ** 2, 0) / vals.length) || 1;
      disp = vals.map(v => (v - m) / sd);
    }
    return { g, raw: vals, disp, bmCpm: arr[7] };
  });
  lastCompareRows = matrix;

  const allVals = matrix.flatMap(m => m.disp);
  const vMin = Math.min(...allVals), vMax = Math.max(...allVals, vMin + 0.01);

  const cellW = 112, cellH = 30, leftW = 195, topH = 56;
  const W = leftW + conds.length * cellW + 98;
  const H = topH + matrix.length * cellH + 22;

  function heatColor(v) {
    if (scale === 'zscore') {
      const z = Math.max(-2.2, Math.min(2.2, v));
      if (z >= 0) {
        const f = z / 2.2;
        return `rgb(${Math.round(255 - 58 * f)},${Math.round(255 - 221 * f)},${Math.round(255 - 224 * f)})`;
      }
      const f = (-z) / 2.2;
      return `rgb(${Math.round(255 - 255 * f)},${Math.round(255 - 143 * f)},${Math.round(255 - 100 * f)})`;
    }
    const f = (v - vMin) / (vMax - vMin);
    return `rgb(${Math.round(248 - 248 * f)},${Math.round(251 - 139 * f)},${Math.round(253 - 98 * f)})`;
  }

  const cbar = scale === 'zscore'
    ? buildSvgColorbar('cmp-z-grad', leftW, 8, 170, 9, [[0, '#00709b'], [50, '#ffffff'], [100, '#c5221f']], '−2.2 SD', '0', '+2.2 SD', 'Row Z-Score')
    : buildSvgColorbar('cmp-seq-grad', leftW, 8, 170, 9, [[0, '#f8fbfd'], [50, '#5ea8c4'], [100, '#00709b']], vMin.toFixed(1), ((vMin + vMax) / 2).toFixed(1), vMax.toFixed(1), scale === 'log2' ? 'log₂(TPM+1)' : 'Mean TPM');

  const condCounts = {};
  ((D.atlas && D.atlas.samples) || []).forEach(s => { condCounts[s.Study_Class] = (condCounts[s.Study_Class] || 0) + 1; });

  const colHeaders = conds.map((c, j) =>
    `<text x="${leftW + j * cellW + cellW / 2}" y="40" text-anchor="middle" font-size="10.2" font-weight="600" fill="#202124">${esc((COND_LABELS[c] || c).split(' (')[0])}</text>
     <text x="${leftW + j * cellW + cellW / 2}" y="51" text-anchor="middle" font-size="8.8" font-family="monospace" fill="#80868b">n=${condCounts[c] || 0}</text>`
  ).join('') + `<text x="${leftW + conds.length * cellW + 46}" y="44" text-anchor="middle" font-size="10.2" font-weight="600" fill="#5f6368">B. mallei CPM</text>`;

  const rowsSvg = matrix.map((m, i) => {
    const y = topH + i * cellH;
    const lbl = `${m.g.Symbol || m.g.Gene} (${m.g.Gene})`;
    const cells = m.disp.map((dv, j) => {
      const bg = heatColor(dv);
      const darkText = (scale === 'zscore' ? Math.abs(dv) < 1.3 : ((dv - vMin) / (vMax - vMin)) < 0.55);
      return `<g onmousemove="showPlotTip(event,'${escAttr(lbl)} · ${escAttr(COND_LABELS[conds[j]] || conds[j])}',['Raw Mean TPM: ${m.raw[j].toFixed(2)}','Displayed (${scale}): ${dv.toFixed(2)}'])" onmouseleave="hidePlotTip()">
        <rect x="${leftW + j * cellW}" y="${y}" width="${cellW - 2}" height="${cellH - 2}" rx="4" fill="${bg}" stroke="#ffffff" stroke-width="0.6"/>
        <text x="${leftW + j * cellW + (cellW - 2) / 2}" y="${y + 19}" text-anchor="middle" font-size="10.5" font-family="monospace" fill="${darkText ? '#202124' : '#ffffff'}">${dv.toFixed(2)}</text>
      </g>`;
    }).join('');
    return `<g>
      <text x="${leftW - 8}" y="${y + 19}" text-anchor="end" font-size="10.8" font-weight="600" fill="#00709b" style="cursor:pointer;" onclick="selectGene('${escAttr(m.g.Gene)}')">${esc(smartTrunc(lbl, 26))}</text>
      ${cells}
      <text x="${leftW + conds.length * cellW + 46}" y="${y + 19}" text-anchor="middle" font-size="10.5" font-family="monospace" fill="#475569">${m.bmCpm !== null && m.bmCpm !== undefined ? Math.round(m.bmCpm) : '—'}</text>
    </g>`;
  }).join('');

  wrap.innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">${cbar}${colHeaders}${rowsSvg}</svg>`;
  attachSvgHud('cmp-heatmap-wrap', 'BPS_MultiGene_Expression_Comparison', 'Multi-Gene Condition Expression Heatmap');

  tblWrap.innerHTML = `<table>
    <thead><tr><th>Gene</th><th>Symbol</th><th>Priority</th>${conds.map(c => `<th>${esc((COND_LABELS[c]||c).split(' (')[0])} TPM</th>`).join('')}<th>B. mallei CPM</th></tr></thead>
    <tbody>${matrix.map(m => `<tr class="clickable" onclick="selectGene('${escAttr(m.g.Gene)}')">
      <td class="mono">${esc(m.g.Gene)}</td><td><strong>${esc(m.g.Symbol)}</strong></td><td class="mono">${num(m.g.Target_Priority,1)}</td>
      ${m.raw.map(v => `<td class="mono">${v.toFixed(1)}</td>`).join('')}
      <td class="mono">${m.bmCpm !== null && m.bmCpm !== undefined ? m.bmCpm.toFixed(1) : '—'}</td>
    </tr>`).join('')}</tbody>
  </table>`;
}

function exportCompareCSV() {
  if (!lastCompareRows.length) return;
  const conds = OM.cond_names || [];
  const cols = ['Gene','Symbol','Target_Priority',...conds,'Bmallei_mean_CPM'];
  const rows = lastCompareRows.map(m => {
    const o = { Gene: m.g.Gene, Symbol: m.g.Symbol || '', Target_Priority: m.g.Target_Priority ?? '', Bmallei_mean_CPM: m.bmCpm ?? '' };
    conds.forEach((c, i) => { o[c] = m.raw[i]; });
    return o;
  });
  downloadBlob(rowsToCSV(cols, rows), 'bps_compare_genes_tpm.csv');
}

/* Expressed Coding Variants (2,558) */
let filteredVariantRows = [];
function renderCodingVariants() {
  const q = (document.getElementById('var-search').value || '').trim().toLowerCase();
  const ef = document.getElementById('var-effect-filter').value;
  const out = [];
  for (let i = 0; i < ALL_VARIANTS.length; i++) {
    const v = ALL_VARIANTS[i];
    if (ef === 'KNOWN' && !v.matches_known_mutation) continue;
    if (ef === 'missense' && v.effect !== 'missense') continue;
    if (ef === 'nonsense' && v.effect !== 'nonsense') continue;
    if (ef === 'AMR' && !v.is_amr_gene) continue;
    if (ef === 'ACTIVE' && (!currentGene || v.Gene !== currentGene.Gene)) continue;
    if (q) {
      const hay = `${v.Gene} ${v.Symbol||''} ${v.Product||''} ${v.aa_change||''} ${v.matches_known_mutation||''} ${v.matched_drug||''}`.toLowerCase();
      if (!hay.includes(q)) continue;
    }
    out.push(v);
  }
  filteredVariantRows = out;
  document.getElementById('var-count-note').textContent = `Showing ${Math.min(out.length, 250)} of ${out.length} matching variants`;
  document.getElementById('variants-tbody').innerHTML = out.slice(0, 250).map(v => {
    const amrBadge = v.matches_known_mutation
      ? `<span class="pill pill-bad">Clinical Match: ${esc(v.matches_known_mutation)} (${esc(v.matched_drug)})</span>`
      : (v.is_amr_gene ? '<span class="pill pill-warn">CARD AMR Locus</span>' : '—');
    return `<tr class="clickable" onclick="jumpToGene('${escAttr(v.Gene)}')">
      <td class="mono">${esc(v.Gene)}</td>
      <td><strong>${esc(v.Symbol)}</strong></td>
      <td class="mono">${esc(fmtChr(v.Chr))}:${v.POS} ${esc(v.REF)}&gt;${esc(v.ALT)}</td>
      <td class="mono"><strong>${esc(v.aa_change)}</strong></td>
      <td><span class="pill ${v.effect==='nonsense'?'pill-bad':(v.effect==='missense'?'pill-warn':'pill-neutral')}">${esc(v.effect)}</span></td>
      <td class="mono" data-sort="${v.AC || 0}">${v.AC}/${v.AN}</td>
      <td>${amrBadge}</td>
      <td>${esc(smartTrunc(v.Product || '', 50))}</td>
    </tr>`;
  }).join('');
}
function exportVariantsCSV() {
  if (!filteredVariantRows.length) return;
  downloadBlob(rowsToCSV(VARIANT_COLS, filteredVariantRows), 'bps_expressed_coding_variants.csv');
}

/* Full 6,425-Gene Catalogue */
let filteredCatGenes = [];
function renderFullGeneCatalogue() {
  const q = (document.getElementById('cat-search').value || '').trim().toLowerCase();
  const f = document.getElementById('cat-filter').value;
  const out = [];
  for (let i = 0; i < GENES.length; i++) {
    const g = GENES[i];
    if (f === 'Top' && g.Target_Tier !== 'Top') continue;
    if (f === 'Strong' && g.Target_Tier !== 'Strong') continue;
    if (f === 'Moderate' && g.Target_Tier !== 'Moderate') continue;
    if (f === 'ESS' && g.essential !== 1) continue;
    if (f === 'VIR' && g.Is_Virulence !== 1) continue;
    if (f === 'AMR' && g.Is_AMR !== 1) continue;
    if (f === 'PATH' && g.Pathogenicity_candidate !== 1) continue;
    if (f === 'PDB' && !g.PDB) continue;
    if (q) {
      const hay = `${g.Gene} ${g.Legacy||''} ${g.Symbol||''} ${g.Product||''} ${g.UniProt||''} ${g.PDB||''} ${g.EC_Number||''} ${g.Druggable_Family||''}`.toLowerCase();
      if (!hay.includes(q)) continue;
    }
    out.push(g);
  }
  filteredCatGenes = out;
  document.getElementById('cat-count-lbl').textContent = `${out.length.toLocaleString()} / ${GENES.length.toLocaleString()} loci`;
  document.getElementById('cat-tbody').innerHTML = out.slice(0, 200).map(g => {
    const expr = (OM.expr_by_gene && OM.expr_by_gene[g.Gene]) ? OM.expr_by_gene[g.Gene][0] : null;
    const flags = [
      g.essential === 1 ? '<span class="pill pill-ok">Ess</span>' : '',
      g.Is_Virulence === 1 ? '<span class="pill pill-warn">Vir</span>' : '',
      g.Is_AMR === 1 ? '<span class="pill pill-bad">AMR</span>' : '',
      g.PDB ? `<span class="pill pill-info">${esc(g.PDB.split(';')[0])}</span>` : '',
    ].filter(Boolean).join(' ');
    return `<tr class="clickable" onclick="selectGene('${escAttr(g.Gene)}'); window.scrollTo({top:0,behavior:'smooth'});">
      <td class="mono">${esc(g.Gene)}</td>
      <td class="mono">${esc(g.Legacy)}</td>
      <td><strong>${esc(g.Symbol)}</strong></td>
      <td>${esc(smartTrunc(g.Product || '', 58))}</td>
      <td class="mono" data-sort="${g.Target_Priority ?? -1}">${num(g.Target_Priority, 1)}</td>
      <td>${esc(g.Target_Tier)}</td>
      <td class="mono" data-sort="${g.host_log2FC ?? -99}">${num(g.host_log2FC, 2)}</td>
      <td class="mono" data-sort="${expr ?? -1}">${expr !== null ? expr.toFixed(1) : '—'}</td>
      <td>${flags || '—'}</td>
    </tr>`;
  }).join('');
}
function exportGeneCatalogueCSV() {
  if (!filteredCatGenes.length) renderFullGeneCatalogue();
  const cols = ['Gene','Legacy','Symbol','Product','Chr','Start','End','Strand','Target_Priority','Target_Tier','host_log2FC','essential','Is_Virulence','Is_AMR','UniProt','PDB'];
  downloadBlob(rowsToCSV(cols, filteredCatGenes), 'bps_k96243_genes_filtered.csv');
}

/* ============================================================================
   TAB 2: SAMPLE UMAP (212 RUNS) & GENE CO-EXPRESSION UMAP (12 CLUSTERS)
   ============================================================================ */
let selectedSampleId = null;

function renderSampleAtlas() {
  const samples = (D.atlas && D.atlas.samples) ? D.atlas.samples : [];
  if (!samples.length) return;
  if (!selectedSampleId) selectedSampleId = samples[0].Sample_ID;

  const coordMode = document.getElementById('sa-coords').value;
  const colBy = document.getElementById('sa-color').value;
  const tierFilt = document.getElementById('sa-tier-filter').value;

  const filt = samples.filter(s => {
    if (tierFilt === 'AB') return s.QC_Tier === 'A' || s.QC_Tier === 'B';
    if (tierFilt === 'D') return s.QC_Tier === 'D';
    return true;
  });

  const xKey = coordMode === 'umap' ? 'UMAP1' : 'PC1';
  const yKey = coordMode === 'umap' ? 'UMAP2' : (coordMode === 'pca12' ? 'PC2' : 'PC3');
  const xs = filt.map(s => Number(s[xKey] || 0));
  const ys = filt.map(s => Number(s[yKey] || 0));
  const xSpan = Math.max(0.5, Math.max(...xs) - Math.min(...xs));
  const ySpan = Math.max(0.5, Math.max(...ys) - Math.min(...ys));
  const xMin = Math.min(...xs) - xSpan * 0.07, xMax = Math.max(...xs) + xSpan * 0.07;
  const yMin = Math.min(...ys) - ySpan * 0.08, yMax = Math.max(...ys) + ySpan * 0.08;

  const W = 660, H = 452, padL = 54, padR = 24, padT = 36, padB = 44;
  const pw = W - padL - padR, ph = H - padT - padB;
  const { sx, sy, bg, frame } = buildSvgAxes({
    padL, padT, pw, ph, xMin, xMax, yMin, yMax,
    xLabel: coordMode === 'umap' ? 'UMAP Dimension 1 (Batch-Corrected VST)' : 'Principal Component 1 (Batch-Corrected VST)',
    yLabel: coordMode === 'umap' ? 'UMAP Dimension 2' : (yKey === 'PC2' ? 'Principal Component 2' : 'Principal Component 3')
  });

  // Support coloring by ANY gene's exact 212-sample log2(TPM+1)
  const sampleIdxById = new Map(samples.map((s, idx) => [s.Sample_ID, idx]));
  let overlayGene = null, overlayArr = null;
  if (colBy === 'GENE_TPM') {
    const qg = ((document.getElementById('sa-gene-overlay') || {}).value || (currentGene && currentGene.Gene) || 'sctN').trim().toUpperCase();
    overlayGene = GENE_MAP.get(qg) || currentGene || GENES[0];
    overlayArr = getGeneSampleLog2Tpm(overlayGene.Gene);
  }

  const isCont = ['Secretion','Stress','Transport','Membrane','Motility','Regulation'].includes(colBy) || (colBy === 'GENE_TPM' && Boolean(overlayArr));
  const unquantGeneOverlay = (colBy === 'GENE_TPM' && !overlayArr);
  let cMin = 0, cMax = 1;
  const catColors = {};
  if (colBy === 'GENE_TPM' && overlayArr) {
    const cv = filt.map(s => overlayArr[sampleIdxById.get(s.Sample_ID)] || 0);
    cMin = 0; cMax = Math.max(...cv, 1.0);
  } else if (isCont) {
    const cv = filt.map(s => Number(s[colBy] || 0));
    cMin = Math.min(...cv); cMax = Math.max(...cv, cMin + 0.01);
  } else if (!unquantGeneOverlay) {
    const cats = Array.from(new Set(filt.map(s => String(s[colBy] || 'Other')))).sort();
    cats.forEach((c, idx) => {
      catColors[c] = colBy === 'Study_Class' ? (COND_COLORS[c] || CLUSTER_PALETTE[idx % 12])
        : (colBy === 'QC_Tier' ? (QC_COLORS[c] || '#64748b') : CLUSTER_PALETTE[idx % CLUSTER_PALETTE.length]);
    });
  }

  const centroidAcc = {};
  const circles = filt.map(s => {
    const xv = Number(s[xKey] || 0), yv = Number(s[yKey] || 0);
    const cx = sx(xv), cy = sy(yv);
    let fill = '#00709b';
    let extraTip = '';
    if (colBy === 'GENE_TPM' && overlayArr) {
      const gv = overlayArr[sampleIdxById.get(s.Sample_ID)] || 0;
      fill = viridisColor((gv - cMin) / (cMax - cMin || 1));
      extraTip = `${overlayGene.Symbol || overlayGene.Gene} log₂(TPM+1): ${gv.toFixed(2)} (TPM ${(Math.pow(2, gv) - 1).toFixed(1)})`;
    } else if (unquantGeneOverlay) {
      fill = '#cbd5e1';
      extraTip = `${overlayGene ? overlayGene.Gene : 'Selected locus'}: unquantified non-coding locus`;
    } else if (isCont) {
      const f = (Number(s[colBy] || 0) - cMin) / (cMax - cMin);
      fill = viridisColor(f);
      extraTip = `${colBy} VST: ${num(s[colBy], 2)}`;
    } else {
      const grp = String(s[colBy] || 'Other');
      fill = catColors[grp] || '#00709b';
      if (!centroidAcc[grp]) centroidAcc[grp] = { sx: 0, sy: 0, n: 0, col: fill };
      centroidAcc[grp].sx += cx; centroidAcc[grp].sy += cy; centroidAcc[grp].n++;
    }
    const isSel = s.Sample_ID === selectedSampleId;
    return `<circle cx="${cx.toFixed(1)}" cy="${cy.toFixed(1)}" r="${isSel ? '7.5' : '5.0'}" fill="${fill}" fill-opacity="0.86" stroke="${isSel ? '#111315' : '#ffffff'}" stroke-width="${isSel ? '2.2' : '0.9'}" style="cursor:pointer;"
      onclick="selectSampleOnUmap('${escAttr(s.Sample_ID)}')"
      onmousemove="showPlotTip(event,'${escAttr(s.Sample_ID)} · ${escAttr(s.study_accession)}',['Condition: ${escAttr(COND_LABELS[s.Study_Class] || s.Study_Class)}','QC Tier ${escAttr(s.QC_Tier)} · Assigned ${num(s.Assignment_Rate,1)}% · Cluster ${escAttr(s.Atlas_Cluster)}','${xKey}=${num(xv,2)}, ${yKey}=${num(yv,2)}${extraTip ? ' · '+escAttr(extraTip) : ''}'])"
      onmouseleave="hidePlotTip()"/>`;
  }).join('');

  // On-manifold group centroid callouts for categorical views (with bounding-box repulsion so nearby labels never collide)
  let centroidsSvg = '';
  if (!isCont && (colBy === 'Study_Class' || colBy === 'Atlas_Cluster')) {
    const cList = [];
    Object.entries(centroidAcc).forEach(([grp, acc]) => {
      if (acc.n < 3) return;
      const mx = acc.sx / acc.n, my = acc.sy / acc.n;
      const txt = colBy === 'Study_Class' ? (COND_LABELS[grp] || grp).split(' (')[0] : `C${grp}`;
      const tw = txt.length * 5.6 + 10;
      cList.push({ ox: mx, oy: my, lx: mx, ly: my - 12, tw, th: 15, txt, col: acc.col });
    });
    for (let pass = 0; pass < 16; pass++) {
      for (let i = 0; i < cList.length; i++) {
        for (let j = i + 1; j < cList.length; j++) {
          const a = cList[i], b = cList[j];
          const overlapX = (a.tw + b.tw) / 2 + 4 - Math.abs(a.lx - b.lx);
          const overlapY = (a.th + b.th) / 2 + 3 - Math.abs(a.ly - b.ly);
          if (overlapX > 0 && overlapY > 0) {
            const dy = a.ly <= b.ly ? -overlapY * 0.55 : overlapY * 0.55;
            a.ly = Math.max(padT + 10, Math.min(padT + ph - 10, a.ly + dy));
            b.ly = Math.max(padT + 10, Math.min(padT + ph - 10, b.ly - dy));
          }
        }
      }
    }
    centroidsSvg = cList.map(c => {
      const moved = Math.hypot(c.lx - c.ox, c.ly - c.oy) > 15;
      const leader = moved ? `<line x1="${c.ox.toFixed(1)}" y1="${c.oy.toFixed(1)}" x2="${c.lx.toFixed(1)}" y2="${c.ly.toFixed(1)}" stroke="${c.col}" stroke-width="0.9" stroke-dasharray="2,2"/>` : '';
      return `<g pointer-events="none">
        ${leader}
        <rect x="${(c.lx - c.tw / 2).toFixed(1)}" y="${(c.ly - 7).toFixed(1)}" width="${c.tw.toFixed(1)}" height="14" rx="4" fill="rgba(255,255,255,0.91)" stroke="${c.col}" stroke-width="1"/>
        <text x="${c.lx.toFixed(1)}" y="${(c.ly + 3).toFixed(1)}" text-anchor="middle" font-size="8.8" font-weight="700" fill="#1e293b">${esc(c.txt)}</text>
      </g>`;
    }).join('');
  }

  let cbarSvg = '';
  if (isCont) {
    const title = (colBy === 'GENE_TPM' && overlayGene)
      ? `${overlayGene.Symbol || overlayGene.Gene} log₂(TPM+1)`
      : `${colBy} VST`;
    cbarSvg = buildSvgColorbar('sa-cont-grad', padL + 95, 8, 175, 9,
      [[0, '#e2e8f0'], [25, '#38bdf8'], [50, '#0d9488'], [75, '#f59e0b'], [100, '#c5221f']],
      cMin.toFixed(1), ((cMin + cMax) / 2).toFixed(1), cMax.toFixed(1), title);
  }

  document.getElementById('sample-umap-wrap').innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
    ${cbarSvg}${bg}${circles}${centroidsSvg}${frame}
  </svg>`;
  attachSvgHud('sample-umap-wrap', `BPS_Sample_${coordMode.toUpperCase()}`, '212-Run Sample Transcriptome Manifold');

  const legEl = document.getElementById('sample-umap-legend');
  if (colBy === 'GENE_TPM' && overlayGene && overlayArr) {
    legEl.innerHTML = `<span><strong>${esc(overlayGene.Symbol || overlayGene.Gene)} (${esc(overlayGene.Gene)}) Expression Overlay:</strong> 0.0 &rarr; ${cMax.toFixed(2)} log₂(TPM+1)</span><span class="meta-note">${filt.length} runs plotted</span>`;
  } else if (unquantGeneOverlay) {
    legEl.innerHTML = `<span><strong>${esc(overlayGene ? overlayGene.Gene : 'Locus')} Overlay:</strong> Selected non-coding/unquantified locus has no RNA-seq TPM vector</span><span class="meta-note">${filt.length} runs plotted</span>`;
  } else if (isCont) {
    legEl.innerHTML = `<span><strong>${esc(colBy)} VST Activity:</strong> ${cMin.toFixed(2)} &rarr; ${cMax.toFixed(2)}</span><span class="meta-note">${filt.length} runs plotted</span>`;
  } else {
    legEl.innerHTML = `<div style="display:flex;flex-wrap:wrap;gap:6px 12px;">` +
      Object.entries(catColors).slice(0, 12).map(([k, c]) =>
        `<span class="leg-item"><i class="leg-dot" style="background:${c};"></i>${esc(COND_LABELS[k] || k)}</span>`
      ).join('') + `</div><span class="meta-note">${filt.length} runs</span>`;
  }

  const selObj = samples.find(s => s.Sample_ID === selectedSampleId) || samples[0];
  renderSampleRadar(selObj);
  renderSampleTable();
}

function selectSampleOnUmap(sampleId) {
  selectedSampleId = sampleId;
  renderSampleAtlas();
}

function renderSampleRadar(s) {
  if (!s) return;
  document.getElementById('sa-detail-title').textContent = `${s.Sample_ID} (${s.study_accession})`;
  document.getElementById('sa-detail-sub').textContent = `${COND_LABELS[s.Study_Class] || s.Study_Class} · QC Tier ${s.QC_Tier} (${num(s.Assignment_Rate, 1)}% assigned) · ${s.Host_Organism || 'In vitro'} · ${s.Specimen_Context || 'Culture'}`;
  const axes = ['Transport','Secretion','Stress','Membrane','Motility','Regulation'];
  const vals = axes.map(a => Number(s[a] || 0));
  const pureRefRow = ((D.atlas && D.atlas.adaptive_class_means) || []).find(r => r.Study_Class === 'Pure_Bacterial') || {};
  const refVals = axes.map(a => Number(pureRefRow[a] || 7.5));
  const minV = 4, maxV = 12;
  const cx = 119, cy = 98, R = 56;
  const toPt = (v, i) => {
    const ang = -Math.PI / 2 + (i * 2 * Math.PI) / axes.length;
    const f = Math.max(0.10, Math.min(1, (v - minV) / (maxV - minV)));
    return [cx + R * f * Math.cos(ang), cy + R * f * Math.sin(ang)];
  };
  const pts = vals.map((v, i) => {
    const ang = -Math.PI / 2 + (i * 2 * Math.PI) / axes.length;
    const [px, py] = toPt(v, i);
    const lRad = (i === 0 || i === 3) ? (R + 15) : (R + 10);
    return [px, py, cx + lRad * Math.cos(ang), cy + lRad * Math.sin(ang)];
  });
  const poly = pts.map(p => `${p[0].toFixed(1)},${p[1].toFixed(1)}`).join(' ');
  const refPoly = refVals.map((v, i) => toPt(v, i).map(z => z.toFixed(1)).join(',')).join(' ');
  const spokes = axes.map((a, i) => {
    const ang = -Math.PI / 2 + (i * 2 * Math.PI) / axes.length;
    const anchor = (i === 0 || i === 3) ? 'middle' : (i < 3 ? 'start' : 'end');
    const dy = i === 0 ? -2 : (i === 3 ? 6 : 3);
    return `<line x1="${cx}" y1="${cy}" x2="${(cx + R * Math.cos(ang)).toFixed(1)}" y2="${(cy + R * Math.sin(ang)).toFixed(1)}" stroke="#e2e8f0"/>
      <text x="${pts[i][2].toFixed(1)}" y="${(pts[i][3] + dy).toFixed(1)}" text-anchor="${anchor}" font-size="9.6" font-weight="600" fill="#475569">${a}</text>`;
  }).join('');

  document.getElementById('sa-radar-wrap').innerHTML = `
    <svg width="238" height="198" viewBox="0 0 238 198" style="border:1px solid var(--line-soft);border-radius:10px;background:#fbfcfd;flex-shrink:0;">
      <circle cx="${cx}" cy="${cy}" r="${R}" fill="none" stroke="#e2e8f0"/>
      <circle cx="${cx}" cy="${cy}" r="${(R * 0.625).toFixed(1)}" fill="none" stroke="#ebeef2" stroke-dasharray="2,2"/>
      <circle cx="${cx}" cy="${cy}" r="${(R * 0.25).toFixed(1)}" fill="none" stroke="#f1f5f9"/>
      <text x="${cx + 3}" y="${(cy - R + 8).toFixed(1)}" font-size="7.8" font-family="monospace" fill="#94a3b8">12</text>
      <text x="${cx + 3}" y="${(cy - R * 0.625 + 8).toFixed(1)}" font-size="7.8" font-family="monospace" fill="#94a3b8">9</text>
      ${spokes}
      <polygon points="${refPoly}" fill="rgba(100,116,139,0.08)" stroke="#64748b" stroke-width="1.2" stroke-dasharray="3,2"/>
      <polygon points="${poly}" fill="rgba(0,112,155,0.22)" stroke="#00709b" stroke-width="2"/>
    </svg>
    <div style="flex:1;min-width:200px;font-size:0.76rem;color:var(--ink-2);display:grid;grid-template-columns:1fr 1fr;gap:6px;">
      ${axes.map((a, i) => {
        const delta = vals[i] - refVals[i];
        return `<div style="background:var(--canvas);padding:5px 8px;border-radius:6px;border:1px solid var(--line-soft);"><strong>${a}:</strong> <span class="mono">${vals[i].toFixed(2)}</span> <span class="mono" style="font-size:0.68rem;color:${delta >= 0.4 ? 'var(--crimson)' : (delta <= -0.4 ? 'var(--accent)' : 'var(--ink-3)')};">(${delta >= 0 ? '+' : ''}${delta.toFixed(1)})</span></div>`;
      }).join('')}
      <div style="grid-column:span 2;font-size:0.71rem;color:var(--ink-3);">Solid blue = Selected run &middot; Dashed grey = Pure-culture mean (&Delta; shown) &middot; Perturbation: <strong>${esc(s.Perturbation || 'Baseline')}</strong></div>
    </div>
  `;
}

function renderSampleTable() {
  const samples = (D.atlas && D.atlas.samples) ? D.atlas.samples : [];
  const q = (document.getElementById('sa-table-q').value || '').trim().toLowerCase();
  const filt = samples.filter(s => !q || `${s.Sample_ID} ${s.study_accession} ${s.Study_Class} ${s.Host_Organism||''} ${s.Perturbation||''} ${s.Antibiotic||''}`.toLowerCase().includes(q));
  document.getElementById('samples-tbody').innerHTML = filt.map(s => `<tr class="clickable" onclick="selectSampleOnUmap('${escAttr(s.Sample_ID)}')">
    <td class="mono"><strong>${esc(s.Sample_ID)}</strong></td>
    <td class="mono">${esc(s.study_accession)}</td>
    <td>${esc(COND_LABELS[s.Study_Class] || s.Study_Class)}</td>
    <td><span class="pill ${s.QC_Tier==='A'?'pill-ok':(s.QC_Tier==='B'?'pill-info':(s.QC_Tier==='D'?'pill-bad':'pill-warn'))}">${esc(s.QC_Tier)}</span></td>
    <td class="mono" data-sort="${s.Assignment_Rate || 0}">${num(s.Assignment_Rate, 1)}%</td>
    <td>${esc(s.Perturbation || s.Specimen_Context || '—')}${s.Antibiotic ? ' · '+esc(s.Antibiotic) : ''}</td>
  </tr>`).join('');
}
function exportSamplesCSV() {
  const samples = (D.atlas && D.atlas.samples) ? D.atlas.samples : [];
  const cols = ['Sample_ID','study_accession','Study_Class','QC_Tier','Assignment_Rate','Atlas_Cluster','UMAP1','UMAP2','Host_Organism','Specimen_Context','Perturbation','Antibiotic','Transport','Secretion','Stress','Membrane','Motility','Regulation'];
  downloadBlob(rowsToCSV(cols, samples), 'bps_212_samples_umap_metadata.csv');
}

/* Gene Co-Expression UMAP (3,000 HVGs · 12 Functional Clusters) */
let geneUmapScreenPts = [];
function renderGeneAtlas() {
  const gu = (D.atlas && D.atlas.gene_umap) ? D.atlas.gene_umap : null;
  const clusters = (D.atlas && D.atlas.gene_clusters) ? D.atlas.gene_clusters : [];
  if (!gu || !gu.rows) return;

  const selEl = document.getElementById('ga-cluster-sel');
  if (selEl && selEl.options.length <= 1 && clusters.length) {
    selEl.innerHTML = '<option value="ALL">All 12 Clusters (GC1–GC12)</option>' +
      clusters.map(c => `<option value="${escAttr(c.Gene_Cluster)}">${esc(c.Gene_Cluster)} — ${esc(c.label)} (${c.n_genes})</option>`).join('');
  }
  const hiCluster = selEl ? selEl.value : 'ALL';
  const colMode = document.getElementById('ga-color-mode').value;
  const locQ = (document.getElementById('ga-search').value || '').trim().toLowerCase();

  const c = document.getElementById('gene-umap-canvas');
  if (!c) return;
  const W = 680, H = 470, padL = 54, padR = 20, padT = 22, padB = 42;
  const pw = W - padL - padR, ph = H - padT - padB;
  const ctx = setupHiDpiCanvas(c, W, H);
  ctx.clearRect(0, 0, W, H);
  ctx.fillStyle = '#ffffff';
  ctx.fillRect(0, 0, W, H);

  const rows = gu.rows;
  let rxMin = Infinity, rxMax = -Infinity, ryMin = Infinity, ryMax = -Infinity;
  rows.forEach(r => {
    if (r[1] < rxMin) rxMin = r[1]; if (r[1] > rxMax) rxMax = r[1];
    if (r[2] < ryMin) ryMin = r[2]; if (r[2] > ryMax) ryMax = r[2];
  });
  const xMin = rxMin - (rxMax - rxMin) * 0.05, xMax = rxMax + (rxMax - rxMin) * 0.05;
  const yMin = ryMin - (ryMax - ryMin) * 0.06, yMax = ryMax + (ryMax - ryMin) * 0.06;
  const sx = v => padL + ((v - xMin) / (xMax - xMin || 1)) * pw;
  const sy = v => padT + ph - ((v - yMin) / (yMax - yMin || 1)) * ph;

  // Calibrated gridlines & ticks
  const xTicks = niceLinearTicks(xMin, xMax, 6);
  const yTicks = niceLinearTicks(yMin, yMax, 5);
  ctx.strokeStyle = '#eef1f5';
  ctx.lineWidth = 1;
  xTicks.forEach(tv => { const tx = sx(tv); ctx.beginPath(); ctx.moveTo(tx, padT); ctx.lineTo(tx, padT + ph); ctx.stroke(); });
  yTicks.forEach(tv => { const ty = sy(tv); ctx.beginPath(); ctx.moveTo(padL, ty); ctx.lineTo(padL + pw, ty); ctx.stroke(); });

  const cIdxMap = {};
  clusters.forEach((cl, i) => { cIdxMap[cl.Gene_Cluster] = i; });
  const cCentroids = {};

  geneUmapScreenPts = [];
  const hiPts = [];
  rows.forEach(r => {
    const geneId = r[0], u1 = r[1], u2 = r[2], gc = r[3];
    const g = GENE_MAP.get(String(geneId).toUpperCase());
    const px = sx(u1), py = sy(u2);
    let col = CLUSTER_PALETTE[(cIdxMap[gc] || 0) % CLUSTER_PALETTE.length];
    if (colMode === 'host_lfc') {
      const lfc = g && g.host_log2FC !== null ? g.host_log2FC : 0;
      col = lfc > 2.0 ? '#c5221f' : (lfc > 0.8 ? '#f59e0b' : (lfc < -1.0 ? '#00709b' : '#cbd5e1'));
    } else if (colMode === 'priority') {
      const p = g && g.Target_Priority ? g.Target_Priority : 0;
      col = p > 65 ? '#c5221f' : (p > 45 ? '#00709b' : (p > 25 ? '#0d9488' : '#cbd5e1'));
    } else if (colMode === 'essential') {
      col = (g && g.essential === 1) ? '#137333' : '#d1d5db';
    }
    if (!cCentroids[gc]) cCentroids[gc] = { sx: 0, sy: 0, n: 0, col: CLUSTER_PALETTE[(cIdxMap[gc] || 0) % 12] };
    cCentroids[gc].sx += px; cCentroids[gc].sy += py; cCentroids[gc].n++;

    const muted = (hiCluster !== 'ALL' && gc !== hiCluster);
    const matchesQ = locQ && g && (`${g.Gene} ${g.Symbol||''} ${g.Product||''}`.toLowerCase().includes(locQ));
    const pt = { px, py, geneId, gc, g };
    geneUmapScreenPts.push(pt);
    if (matchesQ) hiPts.push(pt);

    ctx.beginPath();
    ctx.arc(px, py, muted ? 1.9 : 2.9, 0, Math.PI * 2);
    ctx.fillStyle = muted ? 'rgba(203,213,225,0.35)' : col;
    ctx.fill();
  });

  // Draw cluster centroid badges in cluster mode
  if (colMode === 'cluster') {
    ctx.font = '700 9.5px ui-monospace, SFMono-Regular, Menlo, monospace';
    ctx.textAlign = 'center';
    Object.entries(cCentroids).forEach(([gc, acc]) => {
      if (!acc.n || (hiCluster !== 'ALL' && gc !== hiCluster)) return;
      const mx = acc.sx / acc.n, my = acc.sy / acc.n;
      const tw = ctx.measureText(gc).width + 8;
      ctx.fillStyle = 'rgba(255,255,255,0.90)';
      ctx.fillRect(mx - tw / 2, my - 7, tw, 13);
      ctx.strokeStyle = acc.col;
      ctx.lineWidth = 1.1;
      ctx.strokeRect(mx - tw / 2, my - 7, tw, 13);
      ctx.fillStyle = '#0f172a';
      ctx.fillText(gc, mx, my + 3);
    });
  }

  // Border + axis tick numbers & titles
  ctx.strokeStyle = '#dadce0';
  ctx.lineWidth = 1;
  ctx.strokeRect(padL, padT, pw, ph);
  ctx.fillStyle = '#5f6368';
  ctx.font = '500 9.8px ui-monospace, SFMono-Regular, Menlo, monospace';
  ctx.textAlign = 'center';
  xTicks.forEach(tv => {
    const tx = sx(tv);
    ctx.beginPath(); ctx.moveTo(tx, padT + ph); ctx.lineTo(tx, padT + ph + 4); ctx.strokeStyle = '#94a3b8'; ctx.stroke();
    ctx.fillText(fmtTickVal(tv), tx, padT + ph + 15);
  });
  ctx.textAlign = 'right';
  yTicks.forEach(tv => {
    const ty = sy(tv);
    ctx.beginPath(); ctx.moveTo(padL - 4, ty); ctx.lineTo(padL, ty); ctx.strokeStyle = '#94a3b8'; ctx.stroke();
    ctx.fillText(fmtTickVal(tv), padL - 7, ty + 3.3);
  });
  ctx.fillStyle = '#202124';
  ctx.font = '600 11px -apple-system, BlinkMacSystemFont, "Inter", sans-serif';
  ctx.textAlign = 'center';
  ctx.fillText('Gene Co-Expression UMAP1 (Pairwise VST Correlation Distance)', padL + pw / 2, H - 8);
  ctx.save();
  ctx.translate(16, padT + ph / 2);
  ctx.rotate(-Math.PI / 2);
  ctx.fillText('Gene Co-Expression UMAP2', 0, 0);
  ctx.restore();

  hiPts.slice(0, 25).forEach(pt => {
    ctx.beginPath();
    ctx.arc(pt.px, pt.py, 6.5, 0, Math.PI * 2);
    ctx.strokeStyle = '#111315';
    ctx.lineWidth = 2;
    ctx.fillStyle = '#ef4444';
    ctx.fill();
    ctx.stroke();
    ctx.fillStyle = '#111315';
    ctx.font = 'bold 11px sans-serif';
    ctx.fillText((pt.g && pt.g.Symbol) ? pt.g.Symbol : pt.geneId, pt.px + 8, pt.py + 4);
  });

  const banner = document.getElementById('ga-cluster-banner');
  if (hiCluster !== 'ALL') {
    const info = clusters.find(x => x.Gene_Cluster === hiCluster);
    banner.innerHTML = info
      ? `<span><strong>${esc(info.Gene_Cluster)} — ${esc(info.label)}</strong> (${info.n_genes} genes) · KEGG: ${esc(info.top_kegg || '—')} · Top products: ${esc((info.top_products || '').slice(0, 90))}</span>`
      : '';
  } else {
    banner.innerHTML = `<span><strong>3,000 most variable K96243 genes</strong> embedded by pairwise VST correlation · Click any cluster row on the right or point above to inspect</span>`;
  }

  document.getElementById('gc-clusters-tbody').innerHTML = clusters.map((cl, idx) => `<tr class="clickable" onclick="document.getElementById('ga-cluster-sel').value='${escAttr(cl.Gene_Cluster)}'; renderGeneAtlas();">
    <td><span class="pill" style="background:${CLUSTER_PALETTE[idx % 12]}1a;color:${CLUSTER_PALETTE[idx % 12]};">${esc(cl.Gene_Cluster)}</span></td>
    <td class="mono" data-sort="${cl.n_genes}">${cl.n_genes}</td>
    <td><strong>${esc(cl.label)}</strong><div class="meta-note">${esc((cl.top_products || '').slice(0, 65))}</div></td>
    <td style="font-size:0.74rem;">${esc(cl.top_kegg || cl.top_go || '—')}</td>
  </tr>`).join('');
}

function findNearestGeneUmapPt(e) {
  const c = document.getElementById('gene-umap-canvas');
  if (!c || !geneUmapScreenPts.length) return null;
  const r = c.getBoundingClientRect();
  const lw = parseFloat(c.dataset.logicalW || '680');
  const lh = parseFloat(c.dataset.logicalH || '470');
  const mx = ((e.clientX - r.left) / r.width) * lw;
  const my = ((e.clientY - r.top) / r.height) * lh;
  let best = null, bestD2 = 64;
  for (let i = 0; i < geneUmapScreenPts.length; i++) {
    const p = geneUmapScreenPts[i];
    const d2 = (p.px - mx) ** 2 + (p.py - my) ** 2;
    if (d2 < bestD2) { bestD2 = d2; best = p; }
  }
  return best;
}
function onGeneUmapHover(e) {
  const pt = findNearestGeneUmapPt(e);
  if (!pt) { hidePlotTip(); return; }
  const g = pt.g || {};
  showPlotTip(e, `${esc(g.Symbol || pt.geneId)} (${esc(pt.geneId)}) · ${esc(pt.gc)}`, [
    esc(g.Product || ''),
    `Target Priority: ${num(g.Target_Priority, 1)} · Host log₂FC: ${num(g.host_log2FC, 2)} · Click to open in 3D`
  ]);
}
function onGeneUmapClick(e) {
  const pt = findNearestGeneUmapPt(e);
  if (pt) jumpToGene(pt.geneId);
}

/* 6-Axis Adaptive States & 18 BioProjects / In-Host Programme */
function renderAdaptiveAxes() {
  const cm = (D.atlas && D.atlas.adaptive_class_means) ? D.atlas.adaptive_class_means : [];
  const st = (D.atlas && D.atlas.adaptive_stats) ? D.atlas.adaptive_stats : [];
  const axes = ['Transport','Secretion','Stress','Membrane','Motility','Regulation'];
  const condCounts = {};
  ((D.atlas && D.atlas.samples) || []).forEach(s => { condCounts[s.Study_Class] = (condCounts[s.Study_Class] || 0) + 1; });

  if (cm.length) {
    const vals = cm.flatMap(r => axes.map(a => Number(r[a] || 0)));
    const mn = Math.min(...vals), mx = Math.max(...vals, mn + 0.01);
    const cW = 78, cH = 32, lW = 195, tH = 52;
    const W = lW + axes.length * cW + 18, H = tH + cm.length * cH + 14;
    const cbar = buildSvgColorbar('adapt-cbar', lW, 8, 175, 9, [[0, '#f4f9fc'], [50, '#58a4c2'], [100, '#0e709b']], mn.toFixed(2), ((mn + mx) / 2).toFixed(2), mx.toFixed(2), 'Mean VST Score');
    const hdr = axes.map((a, j) => `<text x="${lW + j * cW + cW / 2}" y="40" text-anchor="middle" font-size="10.2" font-weight="600" fill="#202124" style="cursor:pointer;" onclick="document.getElementById('adaptive-axis-sel').value='${a}';renderAdaptiveAxisBoxplot();">${a}</text>`).join('');
    const rows = cm.map((r, i) => {
      const y = tH + i * cH;
      const cells = axes.map((a, j) => {
        const v = Number(r[a] || 0);
        const f = (v - mn) / (mx - mn);
        const bg = `rgb(${Math.round(244 - 230 * f)},${Math.round(249 - 137 * f)},${Math.round(252 - 97 * f)})`;
        return `<rect x="${lW + j * cW}" y="${y}" width="${cW - 3}" height="${cH - 3}" rx="4" fill="${bg}" style="cursor:pointer;"
          onclick="document.getElementById('adaptive-axis-sel').value='${a}';renderAdaptiveAxisBoxplot();"
          onmousemove="showPlotTip(event,'${escAttr(COND_LABELS[r.Study_Class] || r.Study_Class)} · ${a}',['Mean VST Activity: ${v.toFixed(2)} (n=${condCounts[r.Study_Class]||0} runs)','Click to view full 212-run distribution below'])" onmouseleave="hidePlotTip()"/>
          <text x="${lW + j * cW + (cW - 3) / 2}" y="${y + 19}" text-anchor="middle" font-size="10.2" font-family="monospace" pointer-events="none" fill="${f > 0.56 ? '#ffffff' : '#202124'}">${v.toFixed(2)}</text>`;
      }).join('');
      return `<text x="${lW - 8}" y="${y + 19}" text-anchor="end" font-size="10.2" font-weight="600" fill="#334155">${esc(COND_LABELS[r.Study_Class] || r.Study_Class)} <tspan fill="#94a3b8" font-family="monospace" font-size="8.8">(n=${condCounts[r.Study_Class]||0})</tspan></text>${cells}`;
    }).join('');
    document.getElementById('adaptive-heatmap-wrap').innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">${cbar}${hdr}${rows}</svg>`;
    attachSvgHud('adaptive-heatmap-wrap', 'BPS_Adaptive_Axes_Heatmap', '6-Axis Adaptive State Heatmap');
  }
  renderAdaptiveAxisBoxplot();

  document.getElementById('adaptive-stats-tbody').innerHTML = st.map(r => `<tr>
    <td>${esc(r.Comparison)}</td><td><strong>${esc(r.Axis)}</strong></td>
    <td class="mono">${num(r.Mean_A,2)}</td><td class="mono">${num(r.Mean_B,2)}</td>
    <td class="mono" data-sort="${r.Delta || 0}" style="color:${(r.Delta||0)>=0?'var(--crimson)':'var(--accent)'};font-weight:600;">${(r.Delta>=0?'+':'') + num(r.Delta,2)}</td>
    <td class="mono" data-sort="${r.FDR ?? 1}">${sci(r.FDR)}</td>
  </tr>`).join('');
}

function renderAdaptiveAxisBoxplot() {
  const wrap = document.getElementById('adaptive-boxplot-wrap');
  const axSel = document.getElementById('adaptive-axis-sel');
  if (!wrap || !axSel) return;
  const axis = axSel.value || 'Secretion';
  const samples = (D.atlas && D.atlas.samples) ? D.atlas.samples : [];
  const conds = OM.cond_names || ['Mouse_Infection','Human_Associated','Biofilm','Stress_Response','Mutant_Study','Pure_Bacterial'];
  const groups = conds.map(c => {
    const pts = samples.filter(s => s.Study_Class === c && s[axis] !== null && s[axis] !== undefined);
    return { cond: c, pts, st: computeBoxStats(pts.map(s => Number(s[axis]))) };
  });
  const allV = samples.map(s => Number(s[axis] || 7));
  const xMin = Math.floor(Math.min(...allV) * 2) / 2 - 0.3;
  const xMax = Math.ceil(Math.max(...allV) * 2) / 2 + 0.3;
  const W = 660, rH = 24, padL = 188, padR = 76, padT = 22, padB = 34;
  const pw = W - padL - padR, ph = groups.length * rH, H = padT + ph + padB;
  const { sx, bg, frame } = buildSvgAxes({
    padL, padT, pw, ph, xMin, xMax, yMin: 0, yMax: 1, yTicks: [],
    xLabel: `${axis} Adaptive Programme VST Activity Score (212 Runs · Boxes = IQR, Whiskers = P10–P90)`
  });
  const rows = groups.map((gr, i) => {
    const cy = padT + (i + 0.5) * rH;
    const col = COND_COLORS[gr.cond] || '#00709b';
    const st = gr.st;
    const dots = gr.pts.map((s, pi) => {
      const jx = sx(Number(s[axis]));
      const jy = cy + (((pi * 19) % 9) - 4) * 0.9;
      return `<circle cx="${jx.toFixed(1)}" cy="${jy.toFixed(1)}" r="2.2" fill="${col}" fill-opacity="0.50"
        onmousemove="showPlotTip(event,'${escAttr(s.Sample_ID)} (${escAttr(s.study_accession)})',['${escAttr(COND_LABELS[gr.cond])}','${axis} VST: ${num(s[axis],2)}'])" onmouseleave="hidePlotTip()"/>`;
    }).join('');
    return `<g>
      <text x="${padL - 7}" y="${(cy + 3.2).toFixed(1)}" text-anchor="end" font-size="9.8" font-weight="500" fill="#334155">${esc(COND_LABELS[gr.cond] || gr.cond)} <tspan fill="#94a3b8" font-family="monospace" font-size="8.6">(n=${st.n})</tspan></text>
      ${dots}
      <line x1="${sx(st.p10).toFixed(1)}" y1="${cy.toFixed(1)}" x2="${sx(st.q25).toFixed(1)}" y2="${cy.toFixed(1)}" stroke="${col}" stroke-width="1.4"/>
      <line x1="${sx(st.q75).toFixed(1)}" y1="${cy.toFixed(1)}" x2="${sx(st.p90).toFixed(1)}" y2="${cy.toFixed(1)}" stroke="${col}" stroke-width="1.4"/>
      <rect x="${sx(st.q25).toFixed(1)}" y="${(cy - 5.5).toFixed(1)}" width="${Math.max(2, sx(st.q75) - sx(st.q25)).toFixed(1)}" height="11" rx="2" fill="${col}" fill-opacity="0.22" stroke="${col}" stroke-width="1.4"/>
      <line x1="${sx(st.med).toFixed(1)}" y1="${(cy - 5.5).toFixed(1)}" x2="${sx(st.med).toFixed(1)}" y2="${(cy + 5.5).toFixed(1)}" stroke="${col}" stroke-width="2.4"/>
      <text x="${padL + pw + 6}" y="${(cy + 3.2).toFixed(1)}" font-size="9" font-family="monospace" fill="#202124">${st.med.toFixed(2)} <tspan fill="#80868b">&plusmn;${st.sd.toFixed(2)}</tspan></text>
    </g>`;
  }).join('');
  wrap.innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">${bg}${rows}${frame}</svg>`;
  attachSvgHud('adaptive-boxplot-wrap', `BPS_Adaptive_${axis}_Boxplot`, `${axis} Axis Distribution Across 212 Runs`);
}

function renderStudiesAndInHost() {
  const sm = (D.atlas && D.atlas.studies_meth) ? D.atlas.studies_meth : [];
  const sdMap = {};
  ((D.atlas && D.atlas.study_design) || []).forEach(d => { sdMap[d.study_accession] = d; });

  // Render 18-Study Sample Size & Control/Case Design Overview SVG
  const ctxWrap = document.getElementById('studies-context-svg-wrap');
  if (ctxWrap && sm.length) {
    const W = 1040, H = 195, padL = 105, padR = 45, padT = 30, padB = 46;
    const pw = W - padL - padR, ph = H - padT - padB;
    const maxN = Math.max(...sm.map(s => s.n_samples || 1), 35);
    const colW = pw / sm.length;
    const sy = v => padT + ph - (v / maxN) * ph;
    let grid = `<rect x="${padL}" y="${padT}" width="${pw}" height="${ph}" fill="#ffffff"/>`;
    [0, 10, 20, 30].filter(v => v <= maxN).forEach(v => {
      const y = sy(v);
      grid += `<line x1="${padL}" y1="${y.toFixed(1)}" x2="${padL + pw}" y2="${y.toFixed(1)}" stroke="#eef1f5"/>`;
      grid += `<text x="${padL - 7}" y="${(y + 3.2).toFixed(1)}" text-anchor="end" font-size="9.2" font-family="monospace" fill="#5f6368">${v}</text>`;
    });
    const bars = sm.map((r, i) => {
      const d = sdMap[r.study_accession] || {};
      const nTot = r.n_samples || 0;
      const nCtrl = Math.min(nTot, d.n_control || 0);
      const nCase = Math.max(0, nTot - nCtrl);
      const bx = padL + i * colW + colW * 0.18, bw = colW * 0.64;
      const col = COND_COLORS[r.study_class] || '#00709b';
      const yTop = sy(nTot), yCtrlTop = sy(nCtrl);
      return `<g onmousemove="showPlotTip(event,'${escAttr(r.study_accession)} (${nTot} runs · ${d.comparable ? 'Controlled Design' : 'Observational/Panel'})',['Class: ${escAttr(COND_LABELS[r.study_class] || r.study_class)}','Control runs: ${nCtrl} · Case/Perturbed runs: ${nCase}','Treatment: ${escAttr(r.treatment_condition || '—')}'])" onmouseleave="hidePlotTip()">
        <rect x="${bx.toFixed(1)}" y="${yTop.toFixed(1)}" width="${bw.toFixed(1)}" height="${(padT + ph - yTop).toFixed(1)}" rx="2.5" fill="${col}" fill-opacity="0.85"/>
        ${nCtrl > 0 ? `<rect x="${bx.toFixed(1)}" y="${yCtrlTop.toFixed(1)}" width="${bw.toFixed(1)}" height="${(padT + ph - yCtrlTop).toFixed(1)}" rx="2" fill="#1e293b" fill-opacity="0.32"/>` : ''}
        <text x="${(bx + bw / 2).toFixed(1)}" y="${(yTop - 4).toFixed(1)}" text-anchor="middle" font-size="8.6" font-family="monospace" fill="#334155">${nTot}</text>
        <text x="${(bx + bw / 2).toFixed(1)}" y="${padT + ph + 12}" text-anchor="end" font-size="8.6" font-family="monospace" fill="#475569" transform="rotate(-28 ${(bx + bw / 2).toFixed(1)} ${padT + ph + 12})">${esc(r.study_accession)}</text>
      </g>`;
    }).join('');
    ctxWrap.innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
      <text x="${padL}" y="18" font-size="11" font-weight="600" fill="#202124">Library Cohort Size &amp; Control/Perturbation Architecture Across 18 BioProjects (Dark Base = Matched Internal Control Runs)</text>
      ${grid}${bars}
      <rect x="${padL}" y="${padT}" width="${pw}" height="${ph}" fill="none" stroke="#dadce0"/>
      <text x="20" y="${(padT + ph / 2).toFixed(1)}" text-anchor="middle" font-size="10.2" font-weight="600" fill="#202124" transform="rotate(-90 20 ${(padT + ph / 2).toFixed(1)})">RNA-seq Runs</text>
    </svg>`;
    attachSvgHud('studies-context-svg-wrap', 'BPS_18_BioProjects_Design', '18 BioProjects Cohort & Control Design');
  }

  document.getElementById('studies-meth-tbody').innerHTML = sm.map(r => {
    const d = sdMap[r.study_accession] || {};
    const ctrlTag = d.comparable ? `<span class="pill pill-ok" style="margin-left:4px;">${d.n_control}c/${d.n_case}t</span>` : '';
    return `<tr>
      <td class="mono"><a href="${escAttr(r.ena_url || 'https://www.ebi.ac.uk/ena/browser/view/'+r.study_accession)}" target="_blank" rel="noopener"><strong>${esc(r.study_accession)}</strong></a></td>
      <td>${esc(COND_LABELS[r.study_class] || r.study_class)}</td>
      <td class="mono" data-sort="${r.n_samples}">${r.n_samples}${ctrlTag}</td>
      <td>${esc(r.strain)}</td>
      <td>${esc(r.treatment_condition || '')}${r.exposure_timing ? ' <span class="meta-note">('+esc(r.exposure_timing)+')</span>' : ''}</td>
      <td style="font-size:0.74rem;">${esc(r.instrument_model || r.platform)} · ${esc(r.layout)} · ${esc(r.strandedness)}</td>
      <td class="mono" data-sort="${r.median_assignment_pct || 0}">${num(r.median_assignment_pct, 1)}%</td>
      <td>${r.paper_pmid ? `<a href="https://pubmed.ncbi.nlm.nih.gov/${encodeURIComponent(r.paper_pmid)}/" target="_blank" rel="noopener">PMID ${esc(r.paper_pmid)}</a>` : esc(r.paper_reference || 'ENA record')}</td>
    </tr>`;
  }).join('');

  const virOnly = document.getElementById('inhost-vir-only').checked;
  const ih = ((D.atlas && D.atlas.in_host_top) ? D.atlas.in_host_top : []).filter(r => !virOnly || r.Is_Virulence == 1);
  if (!ih.length) return;
  const W = 960, H = 370, padL = 62, padR = 26, padT = 34, padB = 44;
  const pw = W - padL - padR, ph = H - padT - padB;
  const maxX = Math.ceil(Math.max(...ih.map(r => r.log2FoldChange || 1), 4) * 1.05);
  const maxY = Math.round(Math.max(...ih.map(r => r.Centrality || 0.01), 0.1) * 1.12 * 100) / 100;
  const { sx, sy, bg, frame } = buildSvgAxes({
    padL, padT, pw, ph, xMin: 0.8, xMax: maxX, yMin: 0, yMax: maxY,
    xLabel: 'In-Host Transcriptional Induction (DESeq2 log₂ Fold-Change, padj < 0.05)',
    yLabel: 'Core Co-Expression Network Centrality'
  });

  const sub = ih.slice(0, 280);
  const dots = sub.map(r => {
    const cx = sx(r.log2FoldChange || 1), cy = sy(r.Centrality || 0);
    const rad = Math.max(3.5, Math.min(11.5, (r.Target_Priority || 25) / 7.8));
    const col = r.Is_Virulence ? '#c5221f' : '#00709b';
    return `<circle cx="${cx.toFixed(1)}" cy="${cy.toFixed(1)}" r="${rad.toFixed(1)}" fill="${col}" fill-opacity="0.72" stroke="#ffffff" stroke-width="0.9" style="cursor:pointer;"
      onclick="jumpToGene('${escAttr(r.Gene)}')"
      onmousemove="showPlotTip(event,'${escAttr(r.Gene_Name || r.Gene)} (${escAttr(r.Gene)})',['${escAttr(r.Product || '')}','Host log₂FC: +${num(r.log2FoldChange,2)} · Centrality: ${num(r.Centrality,3)} · Priority: ${num(r.Target_Priority,1)}'])"
      onmouseleave="hidePlotTip()"/>`;
  }).join('');

  // Label top prioritized / central named virulence hubs without overlap
  const topNamed = [...sub].filter(r => r.Gene_Name).sort((a, b) => ((b.Target_Priority || 0) + (b.Centrality || 0) * 80) - ((a.Target_Priority || 0) + (a.Centrality || 0) * 80));
  const placed = [];
  let callouts = '';
  for (const r of topNamed) {
    if (placed.length >= 14) break;
    const cx = sx(r.log2FoldChange || 1), cy = sy(r.Centrality || 0);
    const lbl = r.Gene_Name;
    const tw = lbl.length * 6.0;
    const lx = cx > padL + pw - 90 ? (cx - tw - 7) : (cx + 8);
    const ly = Math.max(padT + 13, Math.min(padT + ph - 7, cy - 4));
    if (placed.some(p => Math.abs(p.x - lx) < (tw + p.w) * 0.6 && Math.abs(p.y - ly) < 13)) continue;
    placed.push({ x: lx, y: ly, w: tw });
    callouts += `<text x="${lx.toFixed(1)}" y="${ly.toFixed(1)}" font-size="9.8" font-weight="700" fill="#0f172a" pointer-events="none">${esc(lbl)}</text>`;
  }

  document.getElementById('inhost-bubble-wrap').innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
    ${bg}${dots}${callouts}${frame}
  </svg>
  <div class="plot-legend">
    <span class="leg-item"><i class="leg-dot" style="background:#c5221f;"></i>VFDB Virulence Determinant</span>
    <span class="leg-item"><i class="leg-dot" style="background:#00709b;"></i>Non-VFDB Host-Induced Locus</span>
    <span class="leg-item"><i class="leg-dot" style="width:5px;height:5px;background:#64748b;"></i>Priority ~30</span>
    <span class="leg-item"><i class="leg-dot" style="width:11px;height:11px;background:#64748b;"></i>Priority &ge;70 (Bubble Radius = Target Priority)</span>
    <span class="meta-note" style="margin-left:auto;">Click any bubble to load 3D receptor &amp; operon track</span>
  </div>`;
  attachSvgHud('inhost-bubble-wrap', 'BPS_InHost_Centrality_Bubbles', 'Pathogen-in-Host Induction vs Network Centrality');
}

/* ============================================================================
   TAB 3: 6-CONTRAST VOLCANO / MA PLOTTER, GSEA & ssGSEA
   ============================================================================ */
const CONTRAST_DESCRIPTIONS = [
  'host_vs_nonhost — Pathogen inside host (mouse tissue & human serum) vs non-host conditions',
  'mouse_vs_pure — Direct in-vivo mouse tissue infection vs pure exponential/stationary culture',
  'host_vs_pure — Ex-vivo human serum exposure vs pure laboratory culture',
  'stress_vs_pure — Nutrient, oxidative, antibiotic, or environmental stress vs pure culture',
  'biofilm_vs_pure — Biofilm matrix growth vs planktonic pure culture',
  'mouse_vs_human — In-vivo mouse tissue infection vs ex-vivo human serum exposure'
];

let deCanvasPts = [];
let currentSigDegs = [];

function renderDePlot() {
  const cIdx = parseInt(document.getElementById('de-contrast-sel').value || '0', 10);
  const mode = document.getElementById('de-plot-mode').value;
  const lfcCut = parseFloat(document.getElementById('de-lfc-cut').value || '1');
  const fdrCut = parseFloat(document.getElementById('de-fdr-cut').value || '0.05');
  const hiGrp = document.getElementById('de-hi-group').value;
  document.getElementById('de-lfc-val').textContent = lfcCut.toFixed(2);
  document.getElementById('de-contrast-desc').textContent = CONTRAST_DESCRIPTIONS[cIdx] || '';

  const nlpCut = -Math.log10(fdrCut);
  const c = document.getElementById('de-canvas');
  if (!c || !OM.de_by_gene) return;
  const W = 700, H = 460, padL = 64, padR = 24, padT = 26, padB = 46;
  const ctx = setupHiDpiCanvas(c, W, H);
  ctx.clearRect(0, 0, W, H);
  ctx.fillStyle = '#ffffff';
  ctx.fillRect(0, 0, W, H);

  const pts = [];
  let nUp = 0, nDown = 0;
  for (let i = 0; i < GENES.length; i++) {
    const g = GENES[i];
    const arr = OM.de_by_gene[g.Gene];
    if (!arr) continue;
    const bmArr = OM.de_bm_by_gene && OM.de_bm_by_gene[g.Gene];
    const bm = (bmArr && bmArr[cIdx] !== null && bmArr[cIdx] !== undefined) ? bmArr[cIdx] : (arr[0] || 1);
    const lfc = arr[1 + cIdx * 2];
    const nlp = arr[2 + cIdx * 2];
    if (lfc === null || nlp === null) continue;
    const isUp = lfc >= lfcCut && nlp >= nlpCut;
    const isDown = lfc <= -lfcCut && nlp >= nlpCut;
    if (isUp) nUp++; else if (isDown) nDown++;
    const xVal = mode === 'volcano' ? Math.max(-10, Math.min(10, lfc)) : Math.log10(Math.max(1, bm));
    const yVal = mode === 'volcano' ? Math.min(60, nlp) : Math.max(-10, Math.min(10, lfc));
    pts.push({ g, lfc, nlp, bm, xVal, yVal, isUp, isDown });
  }

  const xMin = mode === 'volcano' ? -9.5 : 0;
  const xMax = mode === 'volcano' ? 9.5 : 5.6;
  const yMin = mode === 'volcano' ? 0 : -9.5;
  const yMax = mode === 'volcano' ? Math.max(15, Math.min(60, Math.max(...pts.map(p => p.yVal), 12))) : 9.5;

  const sx = v => padL + ((v - xMin) / (xMax - xMin)) * (W - padL - padR);
  const sy = v => H - padB - ((v - yMin) / (yMax - yMin)) * (H - padT - padB);
  const pw = W - padL - padR, ph = H - padT - padB;

  // Shaded significance quadrants + subtle background gridlines
  if (mode === 'volcano') {
    const yh = sy(nlpCut);
    const xL = sx(-lfcCut), xR = sx(lfcCut);
    ctx.fillStyle = 'rgba(0, 112, 155, 0.035)';
    ctx.fillRect(padL, padT, Math.max(0, xL - padL), Math.max(0, yh - padT));
    ctx.fillStyle = 'rgba(197, 34, 31, 0.038)';
    ctx.fillRect(xR, padT, Math.max(0, padL + pw - xR), Math.max(0, yh - padT));
  }
  const xTicks = mode === 'volcano' ? [-8, -6, -4, -2, 0, 2, 4, 6, 8] : [0, 1, 2, 3, 4, 5];
  const yStep = mode === 'volcano' ? (yMax > 35 ? 10 : 5) : 4;
  ctx.strokeStyle = '#eef1f5';
  ctx.lineWidth = 1;
  xTicks.forEach(tv => { const tx = sx(tv); ctx.beginPath(); ctx.moveTo(tx, padT); ctx.lineTo(tx, padT + ph); ctx.stroke(); });
  for (let tv = Math.ceil(yMin / yStep) * yStep; tv <= yMax; tv += yStep) {
    const ty = sy(tv); ctx.beginPath(); ctx.moveTo(padL, ty); ctx.lineTo(padL + pw, ty); ctx.stroke();
  }

  // Outer frame & threshold guide lines
  ctx.strokeStyle = '#dadce0';
  ctx.strokeRect(padL, padT, pw, ph);
  ctx.setLineDash([4, 4]);
  ctx.strokeStyle = '#64748b';
  if (mode === 'volcano') {
    [sx(-lfcCut), sx(lfcCut)].forEach(x => { ctx.beginPath(); ctx.moveTo(x, padT); ctx.lineTo(x, H - padB); ctx.stroke(); });
    const yh = sy(nlpCut); ctx.beginPath(); ctx.moveTo(padL, yh); ctx.lineTo(W - padR, yh); ctx.stroke();
  } else {
    [sy(lfcCut), sy(-lfcCut), sy(0)].forEach(y => { ctx.beginPath(); ctx.moveTo(padL, y); ctx.lineTo(W - padR, y); ctx.stroke(); });
  }
  ctx.setLineDash([]);

  deCanvasPts = [];
  const topLabeled = [];
  let activePt = null;
  pts.forEach(p => {
    const px = sx(p.xVal), py = sy(p.yVal);
    p.px = px; p.py = py;
    deCanvasPts.push(p);
    if (currentGene && p.g.Gene === currentGene.Gene) activePt = p;

    let hi = false;
    if (hiGrp === 'TOP') hi = (p.g.Target_Tier === 'Top' || p.g.Target_Tier === 'Strong') && (p.isUp || p.isDown);
    else if (hiGrp === 'ESS') hi = p.g.essential === 1 && (p.isUp || p.isDown);
    else if (hiGrp === 'VIR') hi = p.g.Is_Virulence === 1 && (p.isUp || p.isDown);
    else if (hiGrp === 'AMR') hi = p.g.Is_AMR === 1 && (p.isUp || p.isDown);

    ctx.beginPath();
    ctx.arc(px, py, hi ? 4.4 : ((p.isUp || p.isDown) ? 2.8 : 1.9), 0, Math.PI * 2);
    if (hi) ctx.fillStyle = '#111315';
    else if (p.isUp) ctx.fillStyle = 'rgba(197, 34, 31, 0.78)';
    else if (p.isDown) ctx.fillStyle = 'rgba(0, 112, 155, 0.78)';
    else ctx.fillStyle = 'rgba(203, 213, 225, 0.42)';
    ctx.fill();

    if ((p.isUp || p.isDown) && (hi || (p.g.Symbol && Math.abs(p.lfc) >= 2.8 && p.nlp >= 6))) {
      topLabeled.push(p);
    }
  });

  // Highlight active Explorer gene with a gold bullseye
  if (activePt) {
    ctx.beginPath();
    ctx.arc(activePt.px, activePt.py, 6.8, 0, Math.PI * 2);
    ctx.fillStyle = '#f59e0b';
    ctx.fill();
    ctx.lineWidth = 2;
    ctx.strokeStyle = '#111315';
    ctx.stroke();
    topLabeled.unshift(activePt);
  }

  topLabeled.sort((a, b) => (currentGene && a.g.Gene === currentGene.Gene ? -1 : (currentGene && b.g.Gene === currentGene.Gene ? 1 : ((Math.abs(b.lfc) * b.nlp) - (Math.abs(a.lfc) * a.nlp)))));
  ctx.font = '600 10.2px -apple-system, BlinkMacSystemFont, "Inter", sans-serif';
  ctx.textAlign = 'left';
  const placedBoxes = [];
  for (const p of topLabeled) {
    if (placedBoxes.length >= 15) break;
    const lbl = p.g.Symbol || p.g.Gene;
    const tw = ctx.measureText(lbl).width;
    let lx = p.px > padL + pw - tw - 18 ? (p.px - tw - 7) : (p.px + 7);
    let ly = p.py - 6;
    const candidates = [0, -13, 13, -24, 24];
    let placedOk = false;
    for (const dy of candidates) {
      const cyTest = Math.max(padT + 13, Math.min(padT + ph - 10, ly + dy));
      const cxTest = Math.max(padL + 4, Math.min(padL + pw - tw - 4, lx));
      const hit = placedBoxes.some(b => cxTest < b.x + b.w + 5 && cxTest + tw + 5 > b.x && Math.abs(cyTest - b.y) < 12.5);
      if (!hit) { lx = cxTest; ly = cyTest; placedOk = true; break; }
    }
    if (!placedOk) continue;
    placedBoxes.push({ x: lx, y: ly, w: tw });
    ctx.strokeStyle = 'rgba(100,116,139,0.45)';
    ctx.lineWidth = 0.8;
    ctx.beginPath();
    ctx.moveTo(p.px, p.py);
    ctx.lineTo(lx < p.px ? lx + tw : lx, ly - 3);
    ctx.stroke();
    ctx.fillStyle = 'rgba(255,255,255,0.86)';
    ctx.fillRect(lx - 2, ly - 10, tw + 4, 12);
    ctx.fillStyle = (currentGene && p.g.Gene === currentGene.Gene) ? '#b45309' : '#0f172a';
    ctx.fillText(lbl, lx, ly);
  }

  // Axis tick marks & values
  ctx.fillStyle = '#5f6368';
  ctx.font = '500 9.8px ui-monospace, SFMono-Regular, Menlo, monospace';
  ctx.textAlign = 'center';
  xTicks.forEach(tv => {
    const tx = sx(tv);
    if (tx >= padL && tx <= W - padR) {
      ctx.beginPath(); ctx.moveTo(tx, H - padB); ctx.lineTo(tx, H - padB + 4); ctx.strokeStyle = '#94a3b8'; ctx.stroke();
      ctx.fillText(tv > 0 && mode === 'volcano' ? '+' + tv : String(tv), tx, H - padB + 15);
    }
  });
  ctx.textAlign = 'right';
  for (let tv = Math.ceil(yMin / yStep) * yStep; tv <= yMax; tv += yStep) {
    const ty = sy(tv);
    if (ty >= padT && ty <= H - padB) {
      ctx.beginPath(); ctx.moveTo(padL - 4, ty); ctx.lineTo(padL, ty); ctx.strokeStyle = '#94a3b8'; ctx.stroke();
      ctx.fillText(String(tv), padL - 7, ty + 3.5);
    }
  }

  // Axis labels
  ctx.fillStyle = '#202124';
  ctx.font = '600 11.2px -apple-system, BlinkMacSystemFont, "Inter", sans-serif';
  ctx.textAlign = 'center';
  ctx.fillText(mode === 'volcano' ? 'DESeq2 log₂ Fold-Change' : 'log₁₀ Mean Expression (DESeq2 baseMean)', (padL + W - padR) / 2, H - 8);
  ctx.save();
  ctx.translate(18, (padT + H - padB) / 2);
  ctx.rotate(-Math.PI / 2);
  ctx.fillText(mode === 'volcano' ? '−log₁₀ (BH padj, capped at 60)' : 'DESeq2 log₂ Fold-Change', 0, 0);
  ctx.restore();

  document.getElementById('de-quadrant-summary').innerHTML = `
    <span><strong>Tested:</strong> ${pts.length.toLocaleString()} loci &middot; <span style="color:var(--crimson);font-weight:700;">Up (&ge;+${lfcCut}): ${nUp.toLocaleString()}</span> &middot; <span style="color:var(--accent);font-weight:700;">Down (&le;&minus;${lfcCut}): ${nDown.toLocaleString()}</span> &middot; <span style="color:#b45309;font-weight:600;">&#9679; Active Gene (${esc(currentGene ? (currentGene.Symbol || currentGene.Gene) : '')})</span></span>
    <span class="meta-note">Click any locus to open 3D Explorer</span>
  `;

  // Render 6-Contrast Cross-Atlas DEG Burden Overview Bar Strip
  const ovWrap = document.getElementById('de-contrast-overview-svg');
  if (ovWrap && OM.de_contrast_summary) {
    const cNames = OM.contrasts || [];
    const W2 = 660, rH2 = 19, padL2 = 128, padR2 = 52, padT2 = 22, padB2 = 22;
    const pw2 = W2 - padL2 - padR2, ph2 = cNames.length * rH2, H2 = padT2 + ph2 + padB2;
    const maxCnt = Math.max(...cNames.map(cn => Math.max((OM.de_contrast_summary[cn]||{}).up||0, (OM.de_contrast_summary[cn]||{}).down||0)), 500);
    const mid = padL2 + pw2 / 2;
    const rows2 = cNames.map((cn, idx) => {
      const rec = OM.de_contrast_summary[cn] || { up: 0, down: 0 };
      const y = padT2 + idx * rH2;
      const wUp = (rec.up / maxCnt) * (pw2 / 2 - 8);
      const wDn = (rec.down / maxCnt) * (pw2 / 2 - 8);
      const isAct = idx === cIdx;
      return `<g style="cursor:pointer;" onclick="document.getElementById('de-contrast-sel').value='${idx}';renderDePlot();">
        ${isAct ? `<rect x="4" y="${y}" width="${W2 - 8}" height="${rH2 - 1}" rx="4" fill="rgba(0,112,155,0.08)"/>` : ''}
        <text x="${padL2 - 6}" y="${y + 13}" text-anchor="end" font-size="9.4" font-weight="${isAct ? '700' : '500'}" fill="${isAct ? '#00709b' : '#334155'}">${esc(cn)}</text>
        <rect x="${(mid - wDn).toFixed(1)}" y="${y + 3}" width="${wDn.toFixed(1)}" height="12" rx="2" fill="#00709b" fill-opacity="0.82"/>
        <rect x="${mid.toFixed(1)}" y="${y + 3}" width="${wUp.toFixed(1)}" height="12" rx="2" fill="#c5221f" fill-opacity="0.85"/>
        <text x="${(mid - wDn - 4).toFixed(1)}" y="${y + 12.5}" text-anchor="end" font-size="8.5" font-family="monospace" fill="#00709b">${rec.down}</text>
        <text x="${(mid + wUp + 4).toFixed(1)}" y="${y + 12.5}" text-anchor="start" font-size="8.5" font-family="monospace" fill="#c5221f">+${rec.up}</text>
      </g>`;
    }).join('');
    ovWrap.innerHTML = `<svg viewBox="0 0 ${W2} ${H2}" width="100%" height="${H2}">
      <text x="${padL2}" y="14" font-size="9.8" font-weight="600" fill="#202124">Cross-Contrast DEG Burden (|log₂FC| &ge; 1, padj &lt; 0.05 &middot; Click Row to Switch Contrast)</text>
      <line x1="${mid}" y1="${padT2}" x2="${mid}" y2="${padT2 + ph2}" stroke="#64748b"/>
      ${rows2}
      <text x="${mid}" y="${H2 - 5}" text-anchor="middle" font-size="8.8" fill="#5f6368">&larr; Down-Regulated Loci &nbsp;|&nbsp; Up-Regulated Loci &rarr;</text>
    </svg>`;
  }

  currentSigDegs = pts.filter(p => p.isUp || p.isDown).sort((a, b) => b.lfc - a.lfc);
  renderDeTableOnly();
}

function renderDeTableOnly() {
  const q = (document.getElementById('de-table-q').value || '').trim().toLowerCase();
  const dir = document.getElementById('de-dir-filter').value;
  const filt = currentSigDegs.filter(p => {
    if (dir === 'UP' && !p.isUp) return false;
    if (dir === 'DOWN' && !p.isDown) return false;
    if (q && !`${p.g.Gene} ${p.g.Symbol||''} ${p.g.Product||''}`.toLowerCase().includes(q)) return false;
    return true;
  });
  document.getElementById('de-sig-count').textContent = `${filt.length.toLocaleString()} significant DEGs matching filter`;
  document.getElementById('de-tbody').innerHTML = filt.slice(0, 220).map(p => `<tr class="clickable" onclick="jumpToGene('${escAttr(p.g.Gene)}')">
    <td class="mono">${esc(p.g.Gene)}</td>
    <td><strong>${esc(p.g.Symbol)}</strong></td>
    <td>${esc(smartTrunc(p.g.Product || '', 50))}</td>
    <td class="mono" data-sort="${p.lfc}" style="color:${p.lfc >= 0 ? 'var(--crimson)' : 'var(--accent)'};font-weight:600;">${(p.lfc >= 0 ? '+' : '') + p.lfc.toFixed(2)}</td>
    <td class="mono" data-sort="${p.nlp}">${p.nlp.toFixed(2)}</td>
    <td class="mono" data-sort="${p.g.Target_Priority ?? -1}">${num(p.g.Target_Priority, 1)}</td>
  </tr>`).join('');
}

function findNearestDePt(e) {
  const c = document.getElementById('de-canvas');
  if (!c || !deCanvasPts.length) return null;
  const r = c.getBoundingClientRect();
  const lw = parseFloat(c.dataset.logicalW || '700');
  const lh = parseFloat(c.dataset.logicalH || '460');
  const mx = ((e.clientX - r.left) / r.width) * lw;
  const my = ((e.clientY - r.top) / r.height) * lh;
  let best = null, bestD2 = 64;
  for (let i = 0; i < deCanvasPts.length; i++) {
    const p = deCanvasPts[i];
    const d2 = (p.px - mx) ** 2 + (p.py - my) ** 2;
    if (d2 < bestD2) { bestD2 = d2; best = p; }
  }
  return best;
}
function onDeCanvasHover(e) {
  const p = findNearestDePt(e);
  if (!p) { hidePlotTip(); return; }
  showPlotTip(e, `${esc(p.g.Symbol || p.g.Gene)} (${esc(p.g.Gene)})`, [
    esc(p.g.Product || ''),
    `log₂FC: ${p.lfc >= 0 ? '+' : ''}${p.lfc.toFixed(2)} · −log₁₀(padj): ${p.nlp.toFixed(2)} · Priority: ${num(p.g.Target_Priority, 1)}`
  ]);
}
function onDeCanvasClick(e) {
  const p = findNearestDePt(e);
  if (p) jumpToGene(p.g.Gene);
}
function sendTopDegsToOra() {
  const topUp = currentSigDegs.filter(p => p.isUp).slice(0, 60).map(p => p.g.Gene);
  if (!topUp.length) return;
  document.getElementById('batch-input').value = topUp.join('\n');
  switchTab('tab-clinical');
  switchSub('clin-sub', 'clin-batch', document.getElementById('seg-clin-batch'));
  runBatchTriageAndOra();
}
function exportDeCSV() {
  if (!currentSigDegs.length) return;
  const cols = ['Gene','Symbol','Product','log2FC','neglog10_padj','baseMean','Target_Priority','Target_Tier'];
  const rows = currentSigDegs.map(p => ({
    Gene: p.g.Gene, Symbol: p.g.Symbol || '', Product: p.g.Product || '',
    log2FC: p.lfc, neglog10_padj: p.nlp, baseMean: p.bm,
    Target_Priority: p.g.Target_Priority ?? '', Target_Tier: p.g.Target_Tier ?? ''
  }));
  downloadBlob(rowsToCSV(cols, rows), 'bps_significant_degs.csv');
}

/* GSEA (2,904) & Leading-Edge Inspector */
let currentGseaRows = [];
let activeLeadingEdgeRows = [];

function renderGseaExplorer() {
  const gsea = OM.gsea;
  if (!gsea || !gsea.rows) return;
  const cSel = document.getElementById('gsea-contrast-sel').value;
  const collEl = document.getElementById('gsea-coll-sel');
  const colls = Array.from(new Set(gsea.rows.map(r => r[1]))).sort();
  if (collEl.options.length === 0) {
    collEl.innerHTML = colls.map(c => `<option value="${escAttr(c)}">Collection: ${esc(c)}</option>`).join('');
  }
  const coll = collEl.value || colls[0];

  const rows = gsea.rows
    .filter(r => r[0] === cSel && r[1] === coll && r[4] !== null)
    .map(r => ({ contrast: r[0], collection: r[1], term: r[2], ES: r[3], NES: r[4], pval: r[5], FDR: r[6], leading_edge: r[7] }))
    .sort((a, b) => b.NES - a.NES);
  currentGseaRows = rows;

  const topPos = rows.filter(r => r.NES > 0).slice(0, 10);
  const topNeg = rows.filter(r => r.NES < 0).slice(-10).reverse();
  const plotRows = [...topPos, ...topNeg];

  if (plotRows.length) {
    const maxAbs = Math.ceil(Math.max(...plotRows.map(r => Math.abs(r.NES)), 2.2) * 1.15 * 2) / 2;
    const bH = 21, lW = 265, pw = 345, padT = 26, padB = 38;
    const W = lW + pw + 32, ph = plotRows.length * bH, H = padT + ph + padB;
    const ticks = [-3, -2, -1, 0, 1, 2, 3].filter(t => Math.abs(t) <= maxAbs);
    const { sx, bg, frame } = buildSvgAxes({
      padL: lW, padT, pw, ph, xMin: -maxAbs, xMax: maxAbs, yMin: 0, yMax: 1,
      xTicks: ticks, yTicks: [],
      xLabel: 'Normalized Enrichment Score (NES · Colored = BH FDR < 0.25)'
    });
    const midX = sx(0);
    const bars = plotRows.map((r, i) => {
      const y = padT + i * bH;
      const xVal = sx(r.NES);
      const bx = Math.min(midX, xVal), bw = Math.max(2, Math.abs(xVal - midX));
      const col = (r.FDR !== null && r.FDR !== undefined && r.FDR < 0.25) ? (r.NES >= 0 ? '#c5221f' : '#00709b') : '#94a3b8';
      const idx = rows.indexOf(r);
      const valX = r.NES >= 0 ? (xVal + 4) : (xVal - 4);
      const valAnc = r.NES >= 0 ? 'start' : 'end';
      return `<g style="cursor:pointer;" onclick="inspectGseaPathway(${idx})" onmousemove="showPlotTip(event,'${escAttr(r.term)}',['NES: ${num(r.NES,2)} · p=${sci(r.pval)} · BH FDR: ${sci(r.FDR)}','Click to plot &amp; extract leading-edge driver genes'])" onmouseleave="hidePlotTip()">
        <text x="${lW - 7}" y="${y + 14}" text-anchor="end" font-size="9.8" fill="#202124">${esc(smartTrunc(r.term, 40))}</text>
        <rect x="${bx.toFixed(1)}" y="${y + 3}" width="${bw.toFixed(1)}" height="13" rx="2.5" fill="${col}"/>
        <text x="${valX.toFixed(1)}" y="${y + 13}" text-anchor="${valAnc}" font-size="8.6" font-family="monospace" fill="#475569">${(r.NES>=0?'+':'')+r.NES.toFixed(2)}</text>
      </g>`;
    }).join('');
    document.getElementById('gsea-bar-wrap').innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
      ${bg}
      <line x1="${midX.toFixed(1)}" y1="${padT}" x2="${midX.toFixed(1)}" y2="${padT + ph}" stroke="#334155" stroke-width="1.2"/>
      ${bars}${frame}
    </svg>
    <div class="plot-legend">
      <span class="leg-item"><i class="leg-box" style="background:#c5221f;"></i>Enriched in ${esc(cSel.split('_vs_')[0])} (FDR &lt; 0.25)</span>
      <span class="leg-item"><i class="leg-box" style="background:#00709b;"></i>Enriched in ${esc(cSel.split('_vs_').slice(-1)[0])} (FDR &lt; 0.25)</span>
      <span class="leg-item"><i class="leg-box" style="background:#94a3b8;"></i>FDR &ge; 0.25</span>
    </div>`;
    attachSvgHud('gsea-bar-wrap', `BPS_GSEA_${cSel}_${coll}`, `GSEA NES (${cSel} · ${coll})`);
  }

  document.getElementById('gsea-tbody').innerHTML = rows.slice(0, 120).map((r, idx) => {
    const leCnt = (r.leading_edge || '').split(/[;,]/).filter(Boolean).length;
    return `<tr class="clickable" onclick="inspectGseaPathway(${idx})">
      <td><strong>${esc(r.term)}</strong></td>
      <td class="mono" data-sort="${r.NES}" style="color:${r.NES >= 0 ? 'var(--crimson)' : 'var(--accent)'};font-weight:600;">${num(r.NES, 2)}</td>
      <td class="mono" data-sort="${r.pval ?? 1}">${sci(r.pval)}</td>
      <td class="mono" data-sort="${r.FDR ?? 1}">${sci(r.FDR)}</td>
      <td class="mono">${leCnt} genes</td>
    </tr>`;
  }).join('');

  if (rows.length) inspectGseaPathway(0);
}

function inspectGseaPathway(idx) {
  const r = currentGseaRows[idx];
  if (!r) return;
  const cList = OM.contrasts || [];
  const cIdx = Math.max(0, cList.indexOf(r.contrast));
  const ids = (r.leading_edge || '').split(/[;,]/).map(s => s.trim()).filter(Boolean);
  document.getElementById('gsea-le-title').textContent = `Leading Edge: ${r.term}`;
  document.getElementById('gsea-le-sub').textContent = `${r.contrast} · NES ${num(r.NES, 2)} · FDR ${sci(r.FDR)} · ${ids.length} driver loci`;

  const leRows = ids.map(id => {
    const g = GENE_MAP.get(id.toUpperCase());
    if (!g) return null;
    const de = OM.de_by_gene ? OM.de_by_gene[g.Gene] : null;
    const lfc = de ? de[1 + cIdx * 2] : g.host_log2FC;
    return { g, lfc };
  }).filter(Boolean).sort((a, b) => (r.NES >= 0 ? ((b.lfc || 0) - (a.lfc || 0)) : ((a.lfc || 0) - (b.lfc || 0))));
  activeLeadingEdgeRows = leRows;

  // Render Top 12 Leading-Edge Driver Lollipop SVG
  const leWrap = document.getElementById('gsea-le-lollipop-wrap');
  if (leWrap) {
    const topLe = leRows.filter(x => x.lfc !== null && x.lfc !== undefined).slice(0, 12);
    if (topLe.length) {
      const vals = topLe.map(x => x.lfc);
      const xMin = Math.min(0, Math.floor(Math.min(...vals) * 1.15));
      const xMax = Math.max(0, Math.ceil(Math.max(...vals) * 1.15));
      const span = Math.max(1, xMax - xMin);
      const W = 560, rH = 19, padL = 135, padR = 52, padT = 24, padB = 34;
      const pw = W - padL - padR, ph = topLe.length * rH, H = padT + ph + padB;
      const { sx, bg, frame } = buildSvgAxes({
        padL, padT, pw, ph, xMin: xMin === xMax ? xMin - 1 : xMin, xMax: xMin === xMax ? xMax + 1 : xMax,
        yMin: 0, yMax: 1, yTicks: [],
        xLabel: `Top Leading-Edge Driver Loci (${r.contrast} DESeq2 log₂FC)`
      });
      const x0 = sx(0);
      const stems = topLe.map((x, i) => {
        const cy = padT + (i + 0.5) * rH;
        const xp = sx(x.lfc);
        const col = x.lfc >= 0 ? '#c5221f' : '#00709b';
        return `<g style="cursor:pointer;" onclick="jumpToGene('${escAttr(x.g.Gene)}')"
          onmousemove="showPlotTip(event,'${escAttr(x.g.Symbol || x.g.Gene)} (${escAttr(x.g.Gene)})',['${escAttr(x.g.Product || '')}','log₂FC: ${(x.lfc>=0?'+':'')+x.lfc.toFixed(2)} · Priority: ${num(x.g.Target_Priority,1)}'])" onmouseleave="hidePlotTip()">
          <text x="${padL - 7}" y="${(cy + 3.2).toFixed(1)}" text-anchor="end" font-size="9.5" font-weight="600" fill="#202124">${esc(x.g.Symbol || x.g.Gene)}</text>
          <line x1="${x0.toFixed(1)}" y1="${cy.toFixed(1)}" x2="${xp.toFixed(1)}" y2="${cy.toFixed(1)}" stroke="${col}" stroke-width="2"/>
          <circle cx="${xp.toFixed(1)}" cy="${cy.toFixed(1)}" r="4" fill="${col}" stroke="#ffffff" stroke-width="1"/>
          <text x="${(padL + pw + 6).toFixed(1)}" y="${(cy + 3.2).toFixed(1)}" font-size="8.8" font-family="monospace" fill="${col}">${(x.lfc>=0?'+':'')+x.lfc.toFixed(2)}</text>
        </g>`;
      }).join('');
      leWrap.innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
        ${bg}<line x1="${x0.toFixed(1)}" y1="${padT}" x2="${x0.toFixed(1)}" y2="${padT + ph}" stroke="#475569"/>${stems}${frame}
      </svg>`;
      attachSvgHud('gsea-le-lollipop-wrap', `BPS_LeadingEdge_${r.contrast}`, `Leading-Edge Drivers: ${r.term}`);
    } else {
      leWrap.innerHTML = '';
    }
  }

  document.getElementById('gsea-le-tbody').innerHTML = leRows.map(x => `<tr class="clickable" onclick="jumpToGene('${escAttr(x.g.Gene)}')">
    <td class="mono">${esc(x.g.Gene)}</td>
    <td><strong>${esc(x.g.Symbol)}</strong></td>
    <td>${esc(smartTrunc(x.g.Product || '', 44))}</td>
    <td class="mono" data-sort="${x.lfc ?? 0}">${x.lfc !== null && x.lfc !== undefined ? (x.lfc >= 0 ? '+' : '') + x.lfc.toFixed(2) : '—'}</td>
    <td class="mono" data-sort="${x.g.Target_Priority ?? -1}">${num(x.g.Target_Priority, 1)}</td>
    <td>${x.g.essential === 1 ? '<span class="pill pill-ok">Ess</span> ' : ''}${x.g.Is_Virulence === 1 ? '<span class="pill pill-warn">Vir</span>' : ''}</td>
  </tr>`).join('');
}
function exportLeadingEdgeCSV() {
  if (!activeLeadingEdgeRows.length) return;
  const cols = ['Gene','Symbol','Product','Contrast_log2FC','Target_Priority','essential','Is_Virulence'];
  const rows = activeLeadingEdgeRows.map(x => ({
    Gene: x.g.Gene, Symbol: x.g.Symbol || '', Product: x.g.Product || '',
    Contrast_log2FC: x.lfc ?? '', Target_Priority: x.g.Target_Priority ?? '',
    essential: x.g.essential, Is_Virulence: x.g.Is_Virulence
  }));
  downloadBlob(rowsToCSV(cols, rows), 'bps_gsea_leading_edge.csv');
}

/* ssGSEA Condition Activity Heatmap & Precomputed Module ORA */
function renderSsgseaAndModuleOra() {
  const ss = OM.ssgsea;
  if (ss && ss.pathways && ss.conditions) {
    const topN = parseInt(document.getElementById('ssgsea-topn').value || '32', 10);
    const pws = ss.pathways.slice(0, topN);
    const conds = ss.conditions;
    const allV = pws.flatMap(p => p[1]);
    const meanV = allV.reduce((a, b) => a + b, 0) / (allV.length || 1);
    const maxDev = Math.max(...allV.map(v => Math.abs(v - meanV)), 0.1);

    const cW = 78, cH = 19, lW = 248, tH = 52;
    const W = lW + conds.length * cW + 16, H = tH + pws.length * cH + 14;
    const cbar = buildSvgColorbar('ssgsea-cbar', lW, 8, 180, 9, [[0, '#1478ff'], [50, '#ffffff'], [100, '#ff4137']], `−${maxDev.toFixed(2)}`, 'Mean', `+${maxDev.toFixed(2)}`, 'Centered ssGSEA NES');
    const shortHdr = {
      Mouse_Infection: 'Mouse in vivo',
      Human_Associated: 'Human serum',
      Biofilm: 'Biofilm',
      Stress_Response: 'Stress',
      Mutant_Study: 'Mutant panel',
      Pure_Bacterial: 'Pure culture',
    };
    const hdr = conds.map((c, j) => `<text x="${lW + j * cW + cW / 2}" y="40" text-anchor="middle" font-size="9.5" font-weight="600" fill="#202124">${esc(shortHdr[c] || c)}</text>`).join('');
    const rows = pws.map(([term, arr], i) => {
      const y = tH + i * cH;
      const cells = arr.map((v, j) => {
        const d = Math.max(-1, Math.min(1, (v - meanV) / maxDev));
        const bg = d >= 0
          ? `rgb(255,${Math.round(255 - 190 * d)},${Math.round(255 - 200 * d)})`
          : `rgb(${Math.round(255 - 235 * (-d))},${Math.round(255 - 135 * (-d))},255)`;
        return `<rect x="${lW + j * cW}" y="${y}" width="${cW - 2}" height="${cH - 2}" rx="2.5" fill="${bg}" onmousemove="showPlotTip(event,'${escAttr(term)}',['Condition: ${escAttr(COND_LABELS[conds[j]]||conds[j])}','Mean ssGSEA NES: ${v.toFixed(3)} (Δ vs grand mean: ${(v - meanV >= 0 ? '+' : '') + (v - meanV).toFixed(3)})'])" onmouseleave="hidePlotTip()"/>`;
      }).join('');
      return `<text x="${lW - 6}" y="${y + 13}" text-anchor="end" font-size="9.6" fill="#334155">${esc(smartTrunc(term, 38))}</text>${cells}`;
    }).join('');
    document.getElementById('ssgsea-heatmap-wrap').innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">${cbar}${hdr}${rows}</svg>`;
    attachSvgHud('ssgsea-heatmap-wrap', 'BPS_ssGSEA_Condition_Heatmap', 'ssGSEA Pathway Activity Across Conditions');
  }

  const mo = OM.mod_ora || { kegg: [], go: [] };
  const setSel = document.getElementById('mod-ora-set');
  if (setSel && setSel.options.length === 0) {
    const sets = Array.from(new Set([...mo.kegg.map(r => r.gene_set), ...mo.go.map(r => r.gene_set)])).sort();
    setSel.innerHTML = sets.map(s => `<option value="${escAttr(s)}">Gene Group: ${esc(s)}</option>`).join('');
    if (sets.includes('in_host_upregulated')) setSel.value = 'in_host_upregulated';
  }
  renderModuleOraTable();
}

function renderModuleOraTable() {
  const mo = OM.mod_ora || { kegg: [], go: [] };
  const gs = document.getElementById('mod-ora-set').value;
  const kRows = mo.kegg.filter(r => r.gene_set === gs).map(r => ({ db: 'KEGG', name: `${r.pathway_id}: ${r.pathway_name}`, short: r.pathway_name, k: r.k_overlap, M: r.n_term, fdr: r.FDR }));
  const gRows = mo.go.filter(r => r.gene_set === gs).map(r => ({ db: `GO:${r.aspect}`, name: `${r.GO_ID}: ${r.GO_term}`, short: r.GO_term, k: r.k_overlap, M: r.n_term, fdr: r.FDR }));
  const all = [...kRows, ...gRows].sort((a, b) => (a.fdr ?? 1) - (b.fdr ?? 1));

  // Render Top 10 Enriched Terms ORA Dot-Plot SVG
  const dpWrap = document.getElementById('mod-ora-dotplot-wrap');
  if (dpWrap) {
    const top10 = all.slice(0, 10);
    if (top10.length) {
      const nlps = top10.map(r => -Math.log10(Math.max(1e-30, r.fdr ?? 1)));
      const xMax = Math.max(3, Math.ceil(Math.max(...nlps) * 1.12));
      const W = 580, rH = 22, padL = 225, padR = 26, padT = 24, padB = 36;
      const pw = W - padL - padR, ph = top10.length * rH, H = padT + ph + padB;
      const { sx, bg, frame } = buildSvgAxes({
        padL, padT, pw, ph, xMin: 0, xMax, yMin: 0, yMax: 1, yTicks: [],
        xLabel: '−log₁₀ (BH-Adjusted Hypergeometric FDR) · Circle Size = Overlap Genes k'
      });
      const xSig = sx(1.301);
      const dots = top10.map((r, i) => {
        const cy = padT + (i + 0.5) * rH;
        const nlp = -Math.log10(Math.max(1e-30, r.fdr ?? 1));
        const cx = sx(nlp);
        const rad = Math.max(4, Math.min(9.5, 2.5 + Math.sqrt(r.k || 1) * 1.1));
        const col = r.db === 'KEGG' ? '#00709b' : '#c5221f';
        return `<g onmousemove="showPlotTip(event,'${escAttr(r.name)}',['Overlap: ${r.k} / ${r.M} pathway genes (${((r.k / Math.max(1, r.M)) * 100).toFixed(1)}%)','BH FDR: ${sci(r.fdr)} (−log₁₀ FDR = ${nlp.toFixed(2)})'])" onmouseleave="hidePlotTip()">
          <line x1="${padL}" y1="${cy.toFixed(1)}" x2="${cx.toFixed(1)}" y2="${cy.toFixed(1)}" stroke="#cbd5e1" stroke-dasharray="2,2"/>
          <text x="${padL - 7}" y="${(cy + 3.2).toFixed(1)}" text-anchor="end" font-size="9.4" fill="#202124">${esc(smartTrunc(r.short || r.name, 34))}</text>
          <circle cx="${cx.toFixed(1)}" cy="${cy.toFixed(1)}" r="${rad.toFixed(1)}" fill="${col}" fill-opacity="0.84" stroke="#ffffff" stroke-width="1"/>
        </g>`;
      }).join('');
      dpWrap.innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
        ${bg}
        <line x1="${xSig.toFixed(1)}" y1="${padT}" x2="${xSig.toFixed(1)}" y2="${padT + ph}" stroke="#137333" stroke-dasharray="4,3"/>
        ${dots}${frame}
      </svg>
      <div class="plot-legend">
        <span class="leg-item"><i class="leg-dot" style="background:#00709b;"></i>KEGG Pathway</span>
        <span class="leg-item"><i class="leg-dot" style="background:#c5221f;"></i>Gene Ontology (GO)</span>
        <span class="leg-item"><span class="leg-line" style="background:#137333;"></span>FDR = 0.05</span>
      </div>`;
      attachSvgHud('mod-ora-dotplot-wrap', `BPS_Module_ORA_${gs}`, `Module ORA Enrichment (${gs})`);
    } else {
      dpWrap.innerHTML = '';
    }
  }

  document.getElementById('mod-ora-tbody').innerHTML = all.slice(0, 100).map(r => `<tr>
    <td><span class="pill ${r.db==='KEGG'?'pill-info':'pill-neutral'}">${esc(r.db)}</span></td>
    <td>${esc(r.name)}</td>
    <td class="mono" data-sort="${r.k}">${r.k} / ${r.M}</td>
    <td class="mono" data-sort="${r.fdr ?? 1}">${sci(r.fdr)}</td>
  </tr>`).join('');
}
"""
