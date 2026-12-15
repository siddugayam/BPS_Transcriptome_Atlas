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
  sel.innerHTML = list.map(g =>
    `<option value="${escAttr(g.Gene)}">${esc(g.Symbol || g.Gene)} (${esc(g.Gene)}) · P=${num(g.Target_Priority,1)} · ${esc(smartTrunc(g.Product || '', 36))}</option>`
  ).join('');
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
function renderGeneScorecardPanel(g, det) {
  const panel = document.getElementById('gene-scorecard-panel');
  if (!panel) return;

  const exprArr = (OM.expr_by_gene && OM.expr_by_gene[g.Gene]) ? OM.expr_by_gene[g.Gene] : null;
  const condNames = OM.cond_names || ['Mouse_Infection','Human_Associated','Biofilm','Stress_Response','Mutant_Study','Pure_Bacterial'];
  const bpsCpm = exprArr ? exprArr[6] : null;
  const bmCpm = exprArr ? exprArr[7] : null;

  const sm0 = (det.sitemap && det.sitemap[0]) ? det.sitemap[0] : null;
  const structMetric = sm0 ? `Dscore ${sm0.Dscore}` : (g.PDB ? `PDB ${g.PDB.split(';')[0]}` : (g.UniProt ? `AF-${g.UniProt.split(';')[0]}` : 'Sequence'));

  let exprSvg = '<div class="meta-note">No quantified reads for this locus.</div>';
  if (exprArr) {
    const pairs = condNames.map((c, i) => [c, exprArr[i] || 0]);
    const maxTpm = Math.max(...pairs.map(p => p[1]), 1);
    const bars = pairs.map(([c, val], i) => {
      const y = 4 + i * 21;
      const w = Math.max(3, (val / maxTpm) * 204);
      const col = COND_COLORS[c] || '#00709b';
      return `<text x="158" y="${y + 12}" text-anchor="end" font-size="10.2" fill="#5f6368">${esc(COND_LABELS[c] || c)}</text>
        <rect x="166" y="${y + 1}" width="${w.toFixed(1)}" height="14" rx="3.5" fill="${col}" fill-opacity="0.88"/>
        <text x="${(172 + w).toFixed(1)}" y="${y + 12}" font-size="10" font-family="monospace" fill="#202124">${val.toFixed(1)}</text>`;
    }).join('');
    exprSvg = `<svg viewBox="0 0 432 ${pairs.length * 21 + 8}" width="100%" height="${pairs.length * 21 + 8}">${bars}</svg>`;
  }

  // Full-genome 6-contrast DESeq2 strip
  const deArr = (OM.de_by_gene && OM.de_by_gene[g.Gene]) ? OM.de_by_gene[g.Gene] : null;
  const cList = OM.contrasts || ['host_vs_nonhost','mouse_vs_pure','host_vs_pure','stress_vs_pure','biofilm_vs_pure','mouse_vs_human'];
  let deStripHtml = '';
  if (deArr) {
    const cells = cList.map((cn, i) => {
      const lfc = deArr[1 + i * 2];
      const nlp = deArr[2 + i * 2];
      const sig = (lfc !== null && nlp !== null && Math.abs(lfc) >= 1 && nlp >= 1.301);
      const bg = lfc === null ? '#f1f3f5' : (lfc >= 1 && sig ? 'rgba(197,34,31,0.14)' : (lfc <= -1 && sig ? 'rgba(0,112,155,0.14)' : '#f8f9fa'));
      const fg = lfc === null ? '#80868b' : (lfc >= 1 && sig ? '#c5221f' : (lfc <= -1 && sig ? '#00709b' : '#475569'));
      const shortLbl = cn.replace('_vs_', '/').replace('nonhost', 'nonH').replace('pure', 'pure');
      return `<div style="background:${bg};border:1px solid var(--line-soft);border-radius:6px;padding:4px 6px;text-align:center;" title="${escAttr(cn)}: log2FC=${num(lfc,2)}, -log10(padj)=${num(nlp,2)}">
        <div style="font-size:9.5px;color:var(--ink-3);white-space:nowrap;overflow:hidden;text-overflow:ellipsis;">${esc(shortLbl)}</div>
        <div class="mono" style="font-size:11px;font-weight:700;color:${fg};">${lfc !== null ? (lfc >= 0 ? '+' : '') + lfc.toFixed(2) : '—'}</div>
      </div>`;
    }).join('');
    deStripHtml = `<div>
      <div style="font-size:0.74rem;font-weight:650;margin-bottom:5px;color:var(--ink-2);">6-Contrast DESeq2 Fold-Change (log₂FC · bold = padj &lt; 0.05)</div>
      <div style="display:grid;grid-template-columns:repeat(3,1fr);gap:5px;">${cells}</div>
    </div>`;
  }

  // Function, Predicted dark-matter function, Protein features & Linked Drugs
  const notes = [];
  if (det.function_text) {
    notes.push(`<div><strong>UniProt Function:</strong> ${esc(smartTrunc(det.function_text, 260))}</div>`);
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
  if (featBits.length) notes.push(`<div><strong>Localization &amp; Topology:</strong> ${featBits.join(' · ')}</div>`);

  if (det.gene_drugs && det.gene_drugs.length) {
    const d0 = det.gene_drugs[0].drug;
    const svgThumb = CHEM2D[d0] ? `<div style="width:84px;height:54px;border:1px solid var(--line-soft);border-radius:6px;padding:2px;background:#fff;flex-shrink:0;cursor:pointer;" onclick="openDrugFromSearch('${escAttr(d0)}')" title="Inspect ${escAttr(d0)} in Clinical &amp; MedChem">${CHEM2D[d0]}</div>` : '';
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
        <h3 style="margin:0;font-size:1.08rem;font-weight:700;">${esc(g.Symbol || g.Gene)} <span class="mono" style="font-size:0.82rem;color:var(--ink-2);font-weight:500;">${esc(g.Gene)}${g.Legacy ? ' · '+esc(g.Legacy) : ''}</span></h3>
        <span class="mono" style="font-size:0.72rem;color:var(--ink-3);">${esc(modTags)}</span>
      </div>
      <div style="font-size:0.81rem;color:var(--ink-2);margin-top:2px;">${esc(g.Product || 'Uncharacterized protein')}</div>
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
        <div class="m-val" style="font-size:0.88rem;">${esc(structMetric)}</div>
        <div class="m-sub">${esc(pocketSub)}</div>
      </div>
      <div class="m-tile">
        <span class="m-lbl" data-term="kpi_essential">TraDIS K96243</span>
        <div class="m-val" style="color:${g.essential === 1 ? 'var(--emerald)' : 'var(--ink-2)'};">${g.essential === 1 ? 'Essential' : 'Non-Ess.'}</div>
        <div class="m-sub">PMC3950516 (+10)</div>
      </div>
      <div class="m-tile">
        <span class="m-lbl">B.ps / B.mallei</span>
        <div class="m-val" style="font-size:0.9rem;">${bpsCpm !== null ? Math.round(bpsCpm) : '—'} / ${bmCpm !== null ? Math.round(bmCpm) : '—'}</div>
        <div class="m-sub">Mean CPM</div>
      </div>
      <div class="m-tile">
        <span class="m-lbl">Orthology</span>
        <div class="m-val">${g.Conservation_breadth !== null && g.Conservation_breadth !== undefined ? g.Conservation_breadth + '/4 spp' : '—'}</div>
        <div class="m-sub">${g.Broad_Spectrum ? 'Broad-spectrum' : 'Genus-restricted'}</div>
      </div>
    </div>

    <div>
      <div style="font-size:0.74rem;font-weight:650;margin-bottom:4px;color:var(--ink-2);" data-term="tpm_norm">Condition Expression Profile (Mean TPM Across 212 Runs)</div>
      ${exprSvg}
    </div>

    ${deStripHtml}

    <div style="font-size:0.77rem;color:var(--ink-2);display:flex;flex-direction:column;gap:6px;border-top:1px solid var(--line-soft);padding-top:9px;">
      ${notes.join('') || '<div>Standard K96243 annotated coding sequence.</div>'}
    </div>
  `;
}

function renderGeneEvidenceCard(g, det) {
  const card = document.getElementById('exp-evidence-card');
  if (!card) return;
  const blocks = [];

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

  // 3. GO Terms, KEGG Pathways, STRING PPIs & ChEMBL Bioactivities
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

  const cellW = 112, cellH = 30, leftW = 190, topH = 44;
  const W = leftW + conds.length * cellW + 95;
  const H = topH + matrix.length * cellH + 18;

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

  const colHeaders = conds.map((c, j) =>
    `<text x="${leftW + j * cellW + cellW / 2}" y="26" text-anchor="middle" font-size="10.5" font-weight="600" fill="#202124">${esc((COND_LABELS[c] || c).split(' (')[0])}</text>`
  ).join('') + `<text x="${leftW + conds.length * cellW + 45}" y="26" text-anchor="middle" font-size="10.5" font-weight="600" fill="#5f6368">B. mallei CPM</text>`;

  const rowsSvg = matrix.map((m, i) => {
    const y = topH + i * cellH;
    const lbl = `${m.g.Symbol || m.g.Gene} (${m.g.Gene})`;
    const cells = m.disp.map((dv, j) => {
      const bg = heatColor(dv);
      const darkText = (scale === 'zscore' ? Math.abs(dv) < 1.3 : ((dv - vMin) / (vMax - vMin)) < 0.55);
      return `<g onmousemove="showPlotTip(event,'${escAttr(lbl)} · ${escAttr(COND_LABELS[conds[j]] || conds[j])}',['Raw Mean TPM: ${m.raw[j].toFixed(2)}','Displayed (${scale}): ${dv.toFixed(2)}'])" onmouseleave="hidePlotTip()">
        <rect x="${leftW + j * cellW}" y="${y}" width="${cellW - 2}" height="${cellH - 2}" rx="4" fill="${bg}"/>
        <text x="${leftW + j * cellW + (cellW - 2) / 2}" y="${y + 19}" text-anchor="middle" font-size="10.5" font-family="monospace" fill="${darkText ? '#202124' : '#ffffff'}">${dv.toFixed(2)}</text>
      </g>`;
    }).join('');
    return `<g>
      <text x="${leftW - 8}" y="${y + 19}" text-anchor="end" font-size="11" font-weight="600" fill="#00709b" style="cursor:pointer;" onclick="selectGene('${escAttr(m.g.Gene)}')">${esc(lbl.slice(0, 25))}</text>
      ${cells}
      <text x="${leftW + conds.length * cellW + 45}" y="${y + 19}" text-anchor="middle" font-size="10.5" font-family="monospace" fill="#475569">${m.bmCpm !== null && m.bmCpm !== undefined ? Math.round(m.bmCpm) : '—'}</text>
    </g>`;
  }).join('');

  wrap.innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">${colHeaders}${rowsSvg}</svg>`;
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
  const xMin = Math.min(...xs), xMax = Math.max(...xs, xMin + 0.1);
  const yMin = Math.min(...ys), yMax = Math.max(...ys, yMin + 0.1);

  const W = 660, H = 438, padL = 50, padR = 22, padT = 32, padB = 40;
  const sx = v => padL + ((v - xMin) / (xMax - xMin)) * (W - padL - padR);
  const sy = v => H - padB - ((v - yMin) / (yMax - yMin)) * (H - padT - padB);

  const isCont = ['Secretion','Stress','Transport','Motility'].includes(colBy);
  let cMin = 0, cMax = 1;
  const catColors = {};
  if (isCont) {
    const cv = filt.map(s => Number(s[colBy] || 0));
    cMin = Math.min(...cv); cMax = Math.max(...cv, cMin + 0.01);
  } else {
    const cats = Array.from(new Set(filt.map(s => String(s[colBy] || 'Other')))).sort();
    cats.forEach((c, idx) => {
      catColors[c] = colBy === 'Study_Class' ? (COND_COLORS[c] || CLUSTER_PALETTE[idx % 12])
        : (colBy === 'QC_Tier' ? (QC_COLORS[c] || '#64748b') : CLUSTER_PALETTE[idx % CLUSTER_PALETTE.length]);
    });
  }

  const circles = filt.map(s => {
    const cx = sx(Number(s[xKey] || 0)), cy = sy(Number(s[yKey] || 0));
    let fill = '#00709b';
    if (isCont) {
      const f = (Number(s[colBy] || 0) - cMin) / (cMax - cMin);
      fill = `rgb(${Math.round(30 + 185 * f)},${Math.round(120 - 85 * f)},${Math.round(180 - 140 * f)})`;
    } else {
      fill = catColors[String(s[colBy] || 'Other')] || '#00709b';
    }
    const isSel = s.Sample_ID === selectedSampleId;
    return `<circle cx="${cx.toFixed(1)}" cy="${cy.toFixed(1)}" r="${isSel ? '7.5' : '5.1'}" fill="${fill}" fill-opacity="0.86" stroke="${isSel ? '#111315' : '#ffffff'}" stroke-width="${isSel ? '2.2' : '0.9'}" style="cursor:pointer;"
      onclick="selectSampleOnUmap('${escAttr(s.Sample_ID)}')"
      onmousemove="showPlotTip(event,'${escAttr(s.Sample_ID)} · ${escAttr(s.study_accession)}',['Condition: ${escAttr(COND_LABELS[s.Study_Class] || s.Study_Class)}','QC Tier ${escAttr(s.QC_Tier)} · Assigned ${num(s.Assignment_Rate,1)}% · Cluster ${escAttr(s.Atlas_Cluster)}','${xKey}=${num(s[xKey],2)}, ${yKey}=${num(s[yKey],2)}'])"
      onmouseleave="hidePlotTip()"/>`;
  }).join('');

  document.getElementById('sample-umap-wrap').innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
    <rect x="${padL}" y="${padT}" width="${W - padL - padR}" height="${H - padT - padB}" fill="#ffffff" stroke="#e2e8f0" rx="6"/>
    <text x="${(padL + W - padR) / 2}" y="${H - 9}" text-anchor="middle" font-size="11" font-weight="600" fill="#475569">${xKey}</text>
    <text x="15" y="${(padT + H - padB) / 2}" text-anchor="middle" font-size="11" font-weight="600" fill="#475569" transform="rotate(-90 15 ${(padT + H - padB) / 2})">${yKey}</text>
    ${circles}
  </svg>`;
  attachSvgHud('sample-umap-wrap', `BPS_Sample_${coordMode.toUpperCase()}`, '212-Run Sample Transcriptome Manifold');

  const legEl = document.getElementById('sample-umap-legend');
  if (isCont) {
    legEl.innerHTML = `<span><strong>${esc(colBy)} VST Score:</strong> Low (${cMin.toFixed(2)}) &rarr; High (${cMax.toFixed(2)})</span><span class="meta-note">${filt.length} runs plotted</span>`;
  } else {
    legEl.innerHTML = `<div style="display:flex;flex-wrap:wrap;gap:6px 12px;">` +
      Object.entries(catColors).slice(0, 12).map(([k, c]) =>
        `<span><i class="swatch" style="background:${c};"></i>${esc(COND_LABELS[k] || k)}</span>`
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
  const minV = 4, maxV = 12;
  const cx = 119, cy = 98, R = 56;
  const pts = vals.map((v, i) => {
    const ang = -Math.PI / 2 + (i * 2 * Math.PI) / axes.length;
    const f = Math.max(0.12, Math.min(1, (v - minV) / (maxV - minV)));
    const lRad = (i === 0 || i === 3) ? (R + 15) : (R + 10);
    return [cx + R * f * Math.cos(ang), cy + R * f * Math.sin(ang), cx + lRad * Math.cos(ang), cy + lRad * Math.sin(ang)];
  });
  const poly = pts.map(p => `${p[0].toFixed(1)},${p[1].toFixed(1)}`).join(' ');
  const spokes = axes.map((a, i) => {
    const ang = -Math.PI / 2 + (i * 2 * Math.PI) / axes.length;
    const anchor = (i === 0 || i === 3) ? 'middle' : (i < 3 ? 'start' : 'end');
    const dy = i === 0 ? -2 : (i === 3 ? 6 : 3);
    return `<line x1="${cx}" y1="${cy}" x2="${(cx + R * Math.cos(ang)).toFixed(1)}" y2="${(cy + R * Math.sin(ang)).toFixed(1)}" stroke="#e2e8f0"/>
      <text x="${pts[i][2].toFixed(1)}" y="${(pts[i][3] + dy).toFixed(1)}" text-anchor="${anchor}" font-size="9.8" font-weight="600" fill="#475569">${a}</text>`;
  }).join('');

  document.getElementById('sa-radar-wrap').innerHTML = `
    <svg width="238" height="196" viewBox="0 0 238 196" style="border:1px solid var(--line-soft);border-radius:10px;background:#fbfcfd;flex-shrink:0;">
      <circle cx="${cx}" cy="${cy}" r="${R}" fill="none" stroke="#e2e8f0"/>
      <circle cx="${cx}" cy="${cy}" r="${(R * 0.6).toFixed(1)}" fill="none" stroke="#ebeef2" stroke-dasharray="2,2"/>
      ${spokes}
      <polygon points="${poly}" fill="rgba(0,112,155,0.22)" stroke="#00709b" stroke-width="1.8"/>
    </svg>
    <div style="flex:1;min-width:200px;font-size:0.77rem;color:var(--ink-2);display:grid;grid-template-columns:1fr 1fr;gap:6px;">
      ${axes.map((a, i) => `<div style="background:var(--canvas);padding:5px 8px;border-radius:6px;border:1px solid var(--line-soft);"><strong>${a}:</strong> <span class="mono">${vals[i].toFixed(2)}</span></div>`).join('')}
      <div style="grid-column:span 2;font-size:0.73rem;color:var(--ink-3);">Perturbation: <strong>${esc(s.Perturbation || 'Baseline')}</strong> · Antibiotic: <strong>${esc(s.Antibiotic || 'None')}</strong></div>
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
  const W = 680, H = 470, pad = 28;
  const ctx = setupHiDpiCanvas(c, W, H);
  ctx.clearRect(0, 0, W, H);
  ctx.fillStyle = '#ffffff';
  ctx.fillRect(0, 0, W, H);

  const rows = gu.rows;
  let xMin = Infinity, xMax = -Infinity, yMin = Infinity, yMax = -Infinity;
  rows.forEach(r => {
    if (r[1] < xMin) xMin = r[1]; if (r[1] > xMax) xMax = r[1];
    if (r[2] < yMin) yMin = r[2]; if (r[2] > yMax) yMax = r[2];
  });
  const sx = v => pad + ((v - xMin) / (xMax - xMin || 1)) * (W - 2 * pad);
  const sy = v => H - pad - ((v - yMin) / (yMax - yMin || 1)) * (H - 2 * pad);

  const cIdxMap = {};
  clusters.forEach((cl, i) => { cIdxMap[cl.Gene_Cluster] = i; });

  geneUmapScreenPts = [];
  const hiPts = [];
  rows.forEach(r => {
    const geneId = r[0], u1 = r[1], u2 = r[2], gc = r[3];
    const g = GENE_MAP.get(String(geneId).toUpperCase());
    const px = sx(u1), py = sy(u2);
    let col = CLUSTER_PALETTE[(cIdxMap[gc] || 0) % CLUSTER_PALETTE.length];
    if (colMode === 'host_lfc') {
      const lfc = g && g.host_log2FC !== null ? g.host_log2FC : 0;
      col = lfc > 1.5 ? '#c5221f' : (lfc > 0.5 ? '#f59e0b' : (lfc < -1 ? '#00709b' : '#cbd5e1'));
    } else if (colMode === 'priority') {
      const p = g && g.Target_Priority ? g.Target_Priority : 0;
      col = p >= 65 ? '#c5221f' : (p >= 50 ? '#00709b' : (p >= 35 ? '#0d9488' : '#cbd5e1'));
    } else if (colMode === 'essential') {
      col = (g && g.essential === 1) ? '#137333' : '#d1d5db';
    }
    const muted = (hiCluster !== 'ALL' && gc !== hiCluster);
    const matchesQ = locQ && g && (`${g.Gene} ${g.Symbol||''} ${g.Product||''}`.toLowerCase().includes(locQ));
    const pt = { px, py, geneId, gc, g };
    geneUmapScreenPts.push(pt);
    if (matchesQ) hiPts.push(pt);

    ctx.beginPath();
    ctx.arc(px, py, muted ? 2.1 : 3.2, 0, Math.PI * 2);
    ctx.fillStyle = muted ? 'rgba(203,213,225,0.38)' : col;
    ctx.fill();
  });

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
  if (cm.length) {
    const vals = cm.flatMap(r => axes.map(a => Number(r[a] || 0)));
    const mn = Math.min(...vals), mx = Math.max(...vals, mn + 0.01);
    const cW = 82, cH = 34, lW = 165, tH = 38;
    const W = lW + axes.length * cW + 16, H = tH + cm.length * cH + 14;
    const hdr = axes.map((a, j) => `<text x="${lW + j * cW + cW / 2}" y="24" text-anchor="middle" font-size="10.5" font-weight="600" fill="#202124">${a}</text>`).join('');
    const rows = cm.map((r, i) => {
      const y = tH + i * cH;
      const cells = axes.map((a, j) => {
        const v = Number(r[a] || 0);
        const f = (v - mn) / (mx - mn);
        const bg = `rgb(${Math.round(244 - 230 * f)},${Math.round(249 - 137 * f)},${Math.round(252 - 97 * f)})`;
        return `<rect x="${lW + j * cW}" y="${y}" width="${cW - 3}" height="${cH - 3}" rx="4" fill="${bg}"/>
          <text x="${lW + j * cW + (cW - 3) / 2}" y="${y + 20}" text-anchor="middle" font-size="10.5" font-family="monospace" fill="${f > 0.56 ? '#ffffff' : '#202124'}">${v.toFixed(2)}</text>`;
      }).join('');
      return `<text x="${lW - 8}" y="${y + 20}" text-anchor="end" font-size="10.8" font-weight="600" fill="#334155">${esc((COND_LABELS[r.Study_Class] || r.Study_Class).split(' (')[0])}</text>${cells}`;
    }).join('');
    document.getElementById('adaptive-heatmap-wrap').innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">${hdr}${rows}</svg>`;
    attachSvgHud('adaptive-heatmap-wrap', 'BPS_Adaptive_Axes_Heatmap', '6-Axis Adaptive State Heatmap');
  }
  document.getElementById('adaptive-stats-tbody').innerHTML = st.map(r => `<tr>
    <td>${esc(r.Comparison)}</td><td><strong>${esc(r.Axis)}</strong></td>
    <td class="mono">${num(r.Mean_A,2)}</td><td class="mono">${num(r.Mean_B,2)}</td>
    <td class="mono" data-sort="${r.Delta || 0}" style="color:${(r.Delta||0)>=0?'var(--crimson)':'var(--accent)'};">${(r.Delta>=0?'+':'') + num(r.Delta,2)}</td>
    <td class="mono" data-sort="${r.FDR || 1}">${sci(r.FDR)}</td>
  </tr>`).join('');
}

function renderStudiesAndInHost() {
  const sm = (D.atlas && D.atlas.studies_meth) ? D.atlas.studies_meth : [];
  document.getElementById('studies-meth-tbody').innerHTML = sm.map(r => `<tr>
    <td class="mono"><a href="${escAttr(r.ena_url || 'https://www.ebi.ac.uk/ena/browser/view/'+r.study_accession)}" target="_blank" rel="noopener"><strong>${esc(r.study_accession)}</strong></a></td>
    <td>${esc(COND_LABELS[r.study_class] || r.study_class)}</td>
    <td class="mono" data-sort="${r.n_samples}">${r.n_samples}</td>
    <td>${esc(r.strain)}</td>
    <td>${esc(r.treatment_condition || '')}${r.exposure_timing ? ' <span class="meta-note">('+esc(r.exposure_timing)+')</span>' : ''}</td>
    <td style="font-size:0.74rem;">${esc(r.instrument_model || r.platform)} · ${esc(r.layout)} · ${esc(r.strandedness)}</td>
    <td class="mono" data-sort="${r.median_assignment_pct || 0}">${num(r.median_assignment_pct, 1)}%</td>
    <td>${r.paper_pmid ? `<a href="https://pubmed.ncbi.nlm.nih.gov/${encodeURIComponent(r.paper_pmid)}/" target="_blank" rel="noopener">PMID ${esc(r.paper_pmid)}</a>` : esc(r.paper_reference || 'ENA record')}</td>
  </tr>`).join('');

  const virOnly = document.getElementById('inhost-vir-only').checked;
  const ih = ((D.atlas && D.atlas.in_host_top) ? D.atlas.in_host_top : []).filter(r => !virOnly || r.Is_Virulence == 1);
  if (!ih.length) return;
  const W = 920, H = 350, padL = 58, padR = 24, padT = 32, padB = 38;
  const maxX = Math.max(...ih.map(r => r.log2FoldChange || 1), 4);
  const maxY = Math.max(...ih.map(r => r.Centrality || 0.01), 0.1);
  const sx = v => padL + (Math.max(0, v) / maxX) * (W - padL - padR);
  const sy = v => H - padB - (Math.max(0, v) / maxY) * (H - padT - padB);

  const dots = ih.slice(0, 260).map(r => {
    const cx = sx(r.log2FoldChange || 0), cy = sy(r.Centrality || 0);
    const rad = Math.max(3.5, Math.min(11, (r.Target_Priority || 25) / 8.5));
    const col = r.Is_Virulence ? '#c5221f' : '#00709b';
    return `<circle cx="${cx.toFixed(1)}" cy="${cy.toFixed(1)}" r="${rad.toFixed(1)}" fill="${col}" fill-opacity="0.72" stroke="#ffffff" stroke-width="0.9" style="cursor:pointer;"
      onclick="jumpToGene('${escAttr(r.Gene)}')"
      onmousemove="showPlotTip(event,'${escAttr(r.Gene_Name || r.Gene)} (${escAttr(r.Gene)})',['${escAttr(r.Product || '')}','Host log₂FC: +${num(r.log2FoldChange,2)} · Centrality: ${num(r.Centrality,3)} · Priority: ${num(r.Target_Priority,1)}'])"
      onmouseleave="hidePlotTip()"/>`;
  }).join('');

  document.getElementById('inhost-bubble-wrap').innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
    <rect x="${padL}" y="${padT}" width="${W - padL - padR}" height="${H - padT - padB}" fill="#ffffff" stroke="#e2e8f0" rx="6"/>
    <text x="${(padL + W - padR) / 2}" y="${H - 8}" text-anchor="middle" font-size="11" font-weight="600" fill="#475569">In-Host Transcriptional Induction (log₂FC)</text>
    <text x="16" y="${(padT + H - padB) / 2}" text-anchor="middle" font-size="11" font-weight="600" fill="#475569" transform="rotate(-90 16 ${(padT + H - padB) / 2})">Core Network Centrality</text>
    ${dots}
  </svg>`;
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
    const bm = arr[0] || 1;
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

  // Axes & Threshold guide lines
  ctx.strokeStyle = '#e2e8f0';
  ctx.lineWidth = 1;
  ctx.strokeRect(padL, padT, W - padL - padR, H - padT - padB);
  ctx.setLineDash([4, 4]);
  ctx.strokeStyle = '#94a3b8';
  if (mode === 'volcano') {
    [sx(-lfcCut), sx(lfcCut)].forEach(x => { ctx.beginPath(); ctx.moveTo(x, padT); ctx.lineTo(x, H - padB); ctx.stroke(); });
    const yh = sy(nlpCut); ctx.beginPath(); ctx.moveTo(padL, yh); ctx.lineTo(W - padR, yh); ctx.stroke();
  } else {
    [sy(lfcCut), sy(-lfcCut), sy(0)].forEach(y => { ctx.beginPath(); ctx.moveTo(padL, y); ctx.lineTo(W - padR, y); ctx.stroke(); });
  }
  ctx.setLineDash([]);

  deCanvasPts = [];
  const topLabeled = [];
  pts.forEach(p => {
    const px = sx(p.xVal), py = sy(p.yVal);
    p.px = px; p.py = py;
    deCanvasPts.push(p);

    let hi = false;
    if (hiGrp === 'TOP') hi = (p.g.Target_Tier === 'Top' || p.g.Target_Tier === 'Strong') && (p.isUp || p.isDown);
    else if (hiGrp === 'ESS') hi = p.g.essential === 1 && (p.isUp || p.isDown);
    else if (hiGrp === 'VIR') hi = p.g.Is_Virulence === 1 && (p.isUp || p.isDown);
    else if (hiGrp === 'AMR') hi = p.g.Is_AMR === 1 && (p.isUp || p.isDown);

    ctx.beginPath();
    ctx.arc(px, py, hi ? 4.4 : ((p.isUp || p.isDown) ? 2.9 : 2.0), 0, Math.PI * 2);
    if (hi) ctx.fillStyle = '#111315';
    else if (p.isUp) ctx.fillStyle = 'rgba(197, 34, 31, 0.78)';
    else if (p.isDown) ctx.fillStyle = 'rgba(0, 112, 155, 0.78)';
    else ctx.fillStyle = 'rgba(203, 213, 225, 0.45)';
    ctx.fill();

    if ((p.isUp || p.isDown) && (hi || (p.g.Symbol && Math.abs(p.lfc) >= 3.2 && p.nlp >= 8))) {
      topLabeled.push(p);
    }
  });

  topLabeled.sort((a, b) => (Math.abs(b.lfc) * b.nlp) - (Math.abs(a.lfc) * a.nlp));
  ctx.fillStyle = '#0f172a';
  ctx.font = '600 10.5px -apple-system, BlinkMacSystemFont, "Inter", sans-serif';
  ctx.textAlign = 'left';
  const placedBoxes = [];
  for (const p of topLabeled) {
    if (placedBoxes.length >= 14) break;
    const lbl = p.g.Symbol || p.g.Gene;
    const tw = ctx.measureText(lbl).width;
    const lx = Math.max(padL + 4, Math.min(W - padR - tw - 4, p.px + 6));
    const ly = Math.max(padT + 12, Math.min(H - padB - 6, p.py - 5));
    const collides = placedBoxes.some(b => Math.abs(lx - b.x) < (tw + b.w) * 0.55 && Math.abs(ly - b.y) < 13);
    if (collides) continue;
    placedBoxes.push({ x: lx, y: ly, w: tw });
    ctx.fillText(lbl, lx, ly);
  }

  // Axis tick marks & values
  ctx.fillStyle = '#64748b';
  ctx.font = '500 10px ui-monospace, SFMono-Regular, Menlo, monospace';
  ctx.textAlign = 'center';
  const xTicks = mode === 'volcano' ? [-8, -4, -2, 0, 2, 4, 8] : [0, 1, 2, 3, 4, 5];
  xTicks.forEach(tv => {
    const tx = sx(tv);
    if (tx >= padL && tx <= W - padR) {
      ctx.beginPath(); ctx.moveTo(tx, H - padB); ctx.lineTo(tx, H - padB + 4); ctx.strokeStyle = '#94a3b8'; ctx.stroke();
      ctx.fillText(String(tv), tx, H - padB + 15);
    }
  });
  ctx.textAlign = 'right';
  const yStep = mode === 'volcano' ? (yMax > 35 ? 15 : 5) : 4;
  for (let tv = Math.ceil(yMin / yStep) * yStep; tv <= yMax; tv += yStep) {
    const ty = sy(tv);
    if (ty >= padT && ty <= H - padB) {
      ctx.beginPath(); ctx.moveTo(padL - 4, ty); ctx.lineTo(padL, ty); ctx.strokeStyle = '#94a3b8'; ctx.stroke();
      ctx.fillText(String(tv), padL - 7, ty + 3.5);
    }
  }

  // Axis labels
  ctx.fillStyle = '#334155';
  ctx.font = '600 11.5px -apple-system, BlinkMacSystemFont, "Inter", sans-serif';
  ctx.textAlign = 'center';
  ctx.fillText(mode === 'volcano' ? 'log₂ Fold-Change' : 'log₁₀ Mean Expression (baseMean)', (padL + W - padR) / 2, H - 8);
  ctx.save();
  ctx.translate(18, (padT + H - padB) / 2);
  ctx.rotate(-Math.PI / 2);
  ctx.fillText(mode === 'volcano' ? '−log₁₀ (BH padj, capped at 60)' : 'log₂ Fold-Change', 0, 0);
  ctx.restore();

  document.getElementById('de-quadrant-summary').innerHTML = `
    <span><strong>Tested:</strong> ${pts.length.toLocaleString()} loci &middot; <span style="color:var(--crimson);font-weight:700;">Up: ${nUp.toLocaleString()}</span> &middot; <span style="color:var(--accent);font-weight:700;">Down: ${nDown.toLocaleString()}</span></span>
    <span class="meta-note">Click any point to inspect in 3D Explorer</span>
  `;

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
    const maxAbs = Math.max(...plotRows.map(r => Math.abs(r.NES)), 2.0);
    const bH = 21, lW = 245, rW = 360;
    const W = lW + rW + 30, H = plotRows.length * bH + 28;
    const midX = lW + rW / 2;
    const bars = plotRows.map((r, i) => {
      const y = 10 + i * bH;
      const w = (Math.abs(r.NES) / maxAbs) * (rW / 2 - 12);
      const bx = r.NES >= 0 ? midX : (midX - w);
      const col = r.FDR < 0.25 ? (r.NES >= 0 ? '#c5221f' : '#00709b') : '#cbd5e1';
      const idx = rows.indexOf(r);
      return `<g style="cursor:pointer;" onclick="inspectGseaPathway(${idx})" onmousemove="showPlotTip(event,'${escAttr(r.term)}',['NES: ${num(r.NES,2)} · FDR: ${sci(r.FDR)}','Click to extract leading-edge genes'])" onmouseleave="hidePlotTip()">
        <text x="${lW - 8}" y="${y + 14}" text-anchor="end" font-size="10.2" fill="#202124">${esc(r.term.slice(0, 36))}</text>
        <rect x="${bx.toFixed(1)}" y="${y + 2}" width="${Math.max(2, w).toFixed(1)}" height="14" rx="3" fill="${col}"/>
      </g>`;
    }).join('');
    document.getElementById('gsea-bar-wrap').innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
      <line x1="${midX}" y1="6" x2="${midX}" y2="${H - 16}" stroke="#64748b"/>
      ${bars}
      <text x="${midX}" y="${H - 3}" text-anchor="middle" font-size="10" fill="#5f6368">NES = 0 (Crimson/Blue = FDR &lt; 0.25)</text>
    </svg>`;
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

  document.getElementById('gsea-le-tbody').innerHTML = leRows.map(x => `<tr class="clickable" onclick="jumpToGene('${escAttr(x.g.Gene)}')">
    <td class="mono">${esc(x.g.Gene)}</td>
    <td><strong>${esc(x.g.Symbol)}</strong></td>
    <td>${esc((x.g.Product || '').slice(0, 44))}</td>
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

    const cW = 74, cH = 19, lW = 240, tH = 34;
    const W = lW + conds.length * cW + 14, H = tH + pws.length * cH + 14;
    const hdr = conds.map((c, j) => `<text x="${lW + j * cW + cW / 2}" y="22" text-anchor="middle" font-size="9.8" font-weight="600" fill="#202124">${esc((COND_LABELS[c]||c).split(' ')[0])}</text>`).join('');
    const rows = pws.map(([term, arr], i) => {
      const y = tH + i * cH;
      const cells = arr.map((v, j) => {
        const d = (v - meanV) / maxDev;
        const bg = d >= 0
          ? `rgb(255,${Math.round(255 - 190 * d)},${Math.round(255 - 200 * d)})`
          : `rgb(${Math.round(255 - 235 * (-d))},${Math.round(255 - 135 * (-d))},255)`;
        return `<rect x="${lW + j * cW}" y="${y}" width="${cW - 2}" height="${cH - 2}" rx="2.5" fill="${bg}" onmousemove="showPlotTip(event,'${escAttr(term)}',['Condition: ${escAttr(COND_LABELS[conds[j]]||conds[j])}','Mean ssGSEA NES: ${v.toFixed(3)}'])" onmouseleave="hidePlotTip()"/>`;
      }).join('');
      return `<text x="${lW - 6}" y="${y + 13}" text-anchor="end" font-size="9.8" fill="#334155">${esc(term.slice(0, 36))}</text>${cells}`;
    }).join('');
    document.getElementById('ssgsea-heatmap-wrap').innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">${hdr}${rows}</svg>`;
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
  const kRows = mo.kegg.filter(r => r.gene_set === gs).map(r => ({ db: 'KEGG', name: `${r.pathway_id}: ${r.pathway_name}`, k: r.k_overlap, M: r.n_term, fdr: r.FDR }));
  const gRows = mo.go.filter(r => r.gene_set === gs).map(r => ({ db: `GO:${r.aspect}`, name: `${r.GO_ID}: ${r.GO_term}`, k: r.k_overlap, M: r.n_term, fdr: r.FDR }));
  const all = [...kRows, ...gRows].sort((a, b) => (a.fdr || 1) - (b.fdr || 1));
  document.getElementById('mod-ora-tbody').innerHTML = all.slice(0, 100).map(r => `<tr>
    <td><span class="pill ${r.db==='KEGG'?'pill-info':'pill-neutral'}">${esc(r.db)}</span></td>
    <td>${esc(r.name)}</td>
    <td class="mono" data-sort="${r.k}">${r.k} / ${r.M}</td>
    <td class="mono" data-sort="${r.fdr}">${sci(r.fdr)}</td>
  </tr>`).join('');
}
"""
