#!/usr/bin/env python3
"""portal_ui_js_views_b.py — Interactive renderers for Tabs 4-7 + Startup & Router:
  - Tab 4: Physics-Stabilized 3-Layer Network (STRING PPI / Co-Expr / TF Regulatory),
           145 Genomic Islands Karyotype, AMR Dual-Role & Clinical Resistance Workbench
  - Tab 5: Prime MM-GBSA vs. Human ATP5F1B Selectivity Scatter, Sensitivity-Tunable
           6,425-Gene Target Scorecard, ChEMBL QSAR Parity + SALI/MMPA 2D RDKit Cliffs,
           333 Experimental RCSB PDB Catalogue
  - Tab 6: 2D RDKit Chemical Gallery & Integrated Drug Monograph, ClinicalTrials.gov +
           Europe PMC Literature, Dual-RNA-seq Host HDT, Drag-and-Drop Batch Triage +
           Exact Log-Factorial Hypergeometric ORA + Jupyter .ipynb Exporter
  - Tab 7: KaTeX Equations (F1-F18), In-Browser SQL SELECT Console, 86-Table & REST API
"""

PORTAL_JS_VIEWS_B = r"""
/* ============================================================================
   TAB 4: 3-LAYER NETWORKS, 145 GENOMIC ISLANDS & AMR DUAL-ROLE WORKBENCH
   ============================================================================ */
let netNodes = [];
let netEdges = [];
let netDragNode = null;

function getEdgesForActiveLayer() {
  const layer = document.getElementById('net-layer-sel').value;
  const nw = OM.networks || {};
  if (layer === 'string') {
    return (nw.string_edges || []).map(e => ({ a: e[0], b: e[1], w: e[2], coexpr: e[3], operon: e[4], directed: false }));
  }
  if (layer === 'reg') {
    return (nw.reg_edges || []).map(e => ({ a: e[0], b: e[1], w: e[2], coexpr: 0, operon: 0, directed: true }));
  }
  return (nw.coexpr_edges || []).map(e => ({ a: e[0], b: e[1], w: e[2], coexpr: 1, operon: 0, directed: false }));
}

function onNetworkLayerChange() {
  const sel = document.getElementById('net-focal-sel');
  const edges = getEdgesForActiveLayer();
  const deg = new Map();
  edges.forEach(e => {
    deg.set(e.a, (deg.get(e.a) || 0) + 1);
    deg.set(e.b, (deg.get(e.b) || 0) + 1);
  });
  const hubs = Array.from(deg.entries()).sort((x, y) => y[1] - x[1]).slice(0, 140);
  const curFocal = currentGene && deg.has(currentGene.Gene) ? currentGene.Gene : (hubs[0] ? hubs[0][0] : '');
  sel.innerHTML = hubs.map(([gid, cnt]) => {
    const g = GENE_MAP.get(String(gid).toUpperCase());
    const lbl = g ? (g.Symbol ? `${g.Symbol} (${g.Gene})` : g.Gene) : gid;
    return `<option value="${escAttr(gid)}">${esc(lbl)} · ${cnt}</option>`;
  }).join('');
  if (curFocal && Array.from(sel.options).some(o => o.value === curFocal)) sel.value = curFocal;
  renderNetworkGraph();
}

function renderNetworkGraph() {
  const sel = document.getElementById('net-focal-sel');
  if (!sel || sel.options.length === 0) {
    onNetworkLayerChange();
    return;
  }
  const focal = sel.value;
  const maxN = parseInt(document.getElementById('net-max-nodes').value || '40', 10);
  const allEdges = getEdgesForActiveLayer();

  // Collect direct neighbors of focal sorted by |weight|
  const incident = allEdges
    .filter(e => e.a === focal || e.b === focal)
    .sort((x, y) => Math.abs(y.w) - Math.abs(x.w));
  const nodeSet = new Set([focal]);
  incident.forEach(e => {
    if (nodeSet.size < maxN) { nodeSet.add(e.a); nodeSet.add(e.b); }
  });
  // If ego graph is small, expand 2nd-hop high-weight neighbors up to maxN
  if (nodeSet.size < Math.min(18, maxN)) {
    const hop2 = allEdges.filter(e => nodeSet.has(e.a) || nodeSet.has(e.b)).sort((x, y) => Math.abs(y.w) - Math.abs(x.w));
    hop2.forEach(e => { if (nodeSet.size < maxN) { nodeSet.add(e.a); nodeSet.add(e.b); } });
  }

  const subEdges = allEdges
    .filter(e => nodeSet.has(e.a) && nodeSet.has(e.b))
    .sort((x, y) => Math.abs(y.w) - Math.abs(x.w))
    .slice(0, 160);

  const degMap = new Map();
  subEdges.forEach(e => {
    degMap.set(e.a, (degMap.get(e.a) || 0) + 1);
    degMap.set(e.b, (degMap.get(e.b) || 0) + 1);
  });

  const W = 700, H = 480;
  const ids = Array.from(nodeSet);
  netNodes = ids.map((id, i) => {
    const g = GENE_MAP.get(String(id).toUpperCase()) || { Gene: id, Symbol: id };
    const isCenter = id === focal;
    const ang = (2 * Math.PI * i) / Math.max(1, ids.length);
    const rad = isCenter ? 0 : (105 + (i % 4) * 34);
    return {
      id, g, isCenter,
      deg: degMap.get(id) || 1,
      x: W / 2 + rad * Math.cos(ang),
      y: H / 2 + rad * Math.sin(ang),
      vx: 0, vy: 0
    };
  });
  const idxById = new Map(netNodes.map((n, i) => [n.id, i]));
  netEdges = subEdges.map(e => ({
    ...e,
    si: idxById.get(e.a),
    ti: idxById.get(e.b)
  })).filter(e => e.si !== undefined && e.ti !== undefined);

  stabilizeForceLayout(W, H, 140);
  drawNetworkCanvas();

  // Render edge & module tables
  document.getElementById('net-graph-summary').innerHTML =
    `<span><strong>${netNodes.length} loci &middot; ${netEdges.length} edges</strong> centered on <code>${esc(focal)}</code> &middot; Drag nodes to inspect topology; double-click node for 3D structure</span>`;

  document.getElementById('net-edges-tbody').innerHTML = netEdges.slice(0, 120).map(e => {
    const ga = netNodes[e.si].g, gb = netNodes[e.ti].g;
    const sup = [
      e.operon ? '<span class="pill pill-info">Same Operon</span>' : '',
      e.coexpr ? '<span class="pill pill-ok">RNA Co-Expr</span>' : '',
      e.directed ? '<span class="pill pill-warn">TF &rarr; Target</span>' : ''
    ].filter(Boolean).join(' ') || 'STRING PPI';
    return `<tr>
      <td><a href="#gene=${escAttr(ga.Gene)}" onclick="jumpToGene('${escAttr(ga.Gene)}');return false;"><strong>${esc(ga.Symbol || ga.Gene)}</strong></a></td>
      <td><a href="#gene=${escAttr(gb.Gene)}" onclick="jumpToGene('${escAttr(gb.Gene)}');return false;"><strong>${esc(gb.Symbol || gb.Gene)}</strong></a></td>
      <td class="mono" data-sort="${Math.abs(e.w)}">${num(e.w, 3)}</td>
      <td>${sup}</td>
    </tr>`;
  }).join('');

  const msum = (OM.networks && OM.networks.module_summary) ? OM.networks.module_summary : [];
  document.getElementById('mod-summary-tbody').innerHTML = msum.map(m => `<tr>
    <td class="mono"><strong>${esc(m.Module)}</strong></td>
    <td class="mono">${m.n_genes}</td>
    <td>${esc(m.label)}</td>
    <td style="font-size:0.73rem;">${esc(m.top_kegg || m.top_go || '—')}</td>
  </tr>`).join('');
}

function stabilizeForceLayout(W, H, iters = 150) {
  const N = netNodes.length;
  if (N <= 1) return;
  const k = Math.sqrt((W * H) / (N * 1.65));
  const cx = W / 2, cy = H / 2;
  const maxRx = W * 0.43, maxRy = H * 0.41;

  for (let it = 0; it < iters; it++) {
    const temp = (1 - it / iters) * 13 + 0.4;
    for (let i = 0; i < N; i++) { netNodes[i].vx = 0; netNodes[i].vy = 0; }
    for (let i = 0; i < N; i++) {
      for (let j = i + 1; j < N; j++) {
        const dx = netNodes[i].x - netNodes[j].x;
        const dy = netNodes[i].y - netNodes[j].y;
        const d = Math.sqrt(dx * dx + dy * dy) || 0.5;
        const rep = (k * k) / d;
        const fx = (dx / d) * rep, fy = (dy / d) * rep;
        netNodes[i].vx += fx; netNodes[i].vy += fy;
        netNodes[j].vx -= fx; netNodes[j].vy -= fy;
      }
    }
    for (let e = 0; e < netEdges.length; e++) {
      const s = netNodes[netEdges[e].si], t = netNodes[netEdges[e].ti];
      const dx = s.x - t.x, dy = s.y - t.y;
      const d = Math.sqrt(dx * dx + dy * dy) || 0.5;
      const att = (d * d) / (k * 1.1);
      const fx = (dx / d) * att, fy = (dy / d) * att;
      s.vx -= fx; s.vy -= fy;
      t.vx += fx; t.vy += fy;
    }
    for (let i = 0; i < N; i++) {
      const n = netNodes[i];
      if (n.isCenter) { n.x = cx; n.y = cy; continue; }
      n.vx += (cx - n.x) * 0.16;
      n.vy += (cy - n.y) * 0.18;
      const vLen = Math.sqrt(n.vx * n.vx + n.vy * n.vy) || 1;
      n.x += (n.vx / vLen) * Math.min(vLen, temp);
      n.y += (n.vy / vLen) * Math.min(vLen, temp);

      const ex = (n.x - cx) / maxRx, ey = (n.y - cy) / maxRy;
      const er = Math.sqrt(ex * ex + ey * ey);
      if (er > 1) {
        n.x = cx + (n.x - cx) / er;
        n.y = cy + (n.y - cy) / er;
      }
    }
  }

  const minSep = N > 45 ? 36 : 44;
  for (let pass = 0; pass < 28; pass++) {
    for (let i = 0; i < N; i++) {
      for (let j = i + 1; j < N; j++) {
        const a = netNodes[i], b = netNodes[j];
        const dx = a.x - b.x, dy = a.y - b.y;
        const d = Math.sqrt(dx * dx + dy * dy) || 0.1;
        if (d < minSep) {
          const push = (minSep - d) * 0.5;
          const ux = dx / d, uy = dy / d;
          if (!a.isCenter) { a.x += ux * push; a.y += uy * push; }
          if (!b.isCenter) { b.x -= ux * push; b.y -= uy * push; }
        }
      }
    }
    for (let i = 0; i < N; i++) {
      const n = netNodes[i];
      if (n.isCenter) { n.x = cx; n.y = cy; continue; }
      n.x = Math.max(44, Math.min(W - 44, n.x));
      n.y = Math.max(32, Math.min(H - 26, n.y));
    }
  }
}

function relayoutNetwork() {
  const W = 700, H = 480;
  netNodes.forEach(n => {
    if (!n.isCenter) {
      n.x = W / 2 + (Math.random() - 0.5) * 320;
      n.y = H / 2 + (Math.random() - 0.5) * 260;
    }
  });
  stabilizeForceLayout(W, H, 150);
  drawNetworkCanvas();
}

function drawNetworkCanvas() {
  const c = document.getElementById('net-canvas');
  if (!c) return;
  const W = 700, H = 480;
  const ctx = setupHiDpiCanvas(c, W, H);
  const colMode = document.getElementById('net-node-color').value;
  ctx.clearRect(0, 0, W, H);
  ctx.fillStyle = '#ffffff';
  ctx.fillRect(0, 0, W, H);

  // Draw edges
  netEdges.forEach(e => {
    const s = netNodes[e.si], t = netNodes[e.ti];
    ctx.beginPath();
    ctx.moveTo(s.x, s.y);
    ctx.lineTo(t.x, t.y);
    if (e.operon && e.coexpr) { ctx.strokeStyle = 'rgba(19,115,51,0.65)'; ctx.lineWidth = 2.2; }
    else if (e.operon) { ctx.strokeStyle = 'rgba(0,112,155,0.55)'; ctx.lineWidth = 1.8; }
    else if (e.w < 0) { ctx.strokeStyle = 'rgba(197,34,31,0.38)'; ctx.lineWidth = 1.2; }
    else { ctx.strokeStyle = 'rgba(148,163,184,0.45)'; ctx.lineWidth = 1.2; }
    ctx.stroke();

    if (e.directed) {
      const ang = Math.atan2(t.y - s.y, t.x - s.x);
      const rT = 8 + Math.min(8, t.deg * 0.7);
      const ax = t.x - rT * Math.cos(ang), ay = t.y - rT * Math.sin(ang);
      ctx.beginPath();
      ctx.moveTo(ax, ay);
      ctx.lineTo(ax - 7 * Math.cos(ang - 0.4), ay - 7 * Math.sin(ang - 0.4));
      ctx.lineTo(ax - 7 * Math.cos(ang + 0.4), ay - 7 * Math.sin(ang + 0.4));
      ctx.closePath();
      ctx.fillStyle = '#64748b';
      ctx.fill();
    }
  });

  // Draw nodes
  netNodes.forEach(n => {
    const g = n.g;
    let fill = '#64748b';
    if (n.isCenter) fill = '#c5221f';
    else if (colMode === 'tier') {
      fill = g.Target_Tier === 'Top' ? '#d97706' : (g.Target_Tier === 'Strong' ? '#00709b' : (g.essential === 1 ? '#137333' : '#64748b'));
    } else if (colMode === 'host') {
      const lfc = g.host_log2FC || 0;
      fill = lfc > 1.5 ? '#c5221f' : (lfc > 0.5 ? '#f59e0b' : (lfc < -1 ? '#00709b' : '#94a3b8'));
    } else {
      const h = String(g.Module || '').split('').reduce((a, ch) => a + ch.charCodeAt(0), 0);
      fill = CLUSTER_PALETTE[h % CLUSTER_PALETTE.length];
    }
    const rad = n.isCenter ? 13 : (6.5 + Math.min(7.5, n.deg * 0.65));
    n.rad = rad;
    ctx.beginPath();
    ctx.arc(n.x, n.y, rad, 0, Math.PI * 2);
    ctx.fillStyle = fill;
    ctx.fill();
    ctx.lineWidth = n.isCenter ? 2.6 : 1.4;
    ctx.strokeStyle = '#ffffff';
    ctx.stroke();

    ctx.font = n.isCenter ? '700 11.5px -apple-system, BlinkMacSystemFont, "Inter", sans-serif' : '600 10px -apple-system, BlinkMacSystemFont, "Inter", sans-serif';
    const lbl = g.Symbol || g.Gene;
    const tw = ctx.measureText(lbl).width;
    const ly = n.y - rad - 5;
    ctx.fillStyle = 'rgba(255, 255, 255, 0.84)';
    ctx.fillRect(n.x - tw / 2 - 2.5, ly - 10, tw + 5, 12.5);
    ctx.fillStyle = '#0f172a';
    ctx.textAlign = 'center';
    ctx.fillText(lbl, n.x, ly);
  });
}

function hitTestNetNode(e) {
  const c = document.getElementById('net-canvas');
  if (!c) return null;
  const r = c.getBoundingClientRect();
  const lw = parseFloat(c.dataset.logicalW || '700');
  const lh = parseFloat(c.dataset.logicalH || '480');
  const mx = ((e.clientX - r.left) / r.width) * lw;
  const my = ((e.clientY - r.top) / r.height) * lh;
  for (let i = netNodes.length - 1; i >= 0; i--) {
    const n = netNodes[i];
    if ((n.x - mx) ** 2 + (n.y - my) ** 2 <= ((n.rad || 10) + 4) ** 2) return { n, mx, my };
  }
  return null;
}
function onNetMouseDown(e) {
  const hit = hitTestNetNode(e);
  if (hit) netDragNode = hit.n;
}
function onNetMouseMove(e) {
  const c = document.getElementById('net-canvas');
  if (!c) return;
  if (netDragNode) {
    const r = c.getBoundingClientRect();
    const lw = parseFloat(c.dataset.logicalW || '700');
    const lh = parseFloat(c.dataset.logicalH || '480');
    netDragNode.x = Math.max(28, Math.min(lw - 28, ((e.clientX - r.left) / r.width) * lw));
    netDragNode.y = Math.max(28, Math.min(lh - 24, ((e.clientY - r.top) / r.height) * lh));
    drawNetworkCanvas();
    return;
  }
  const hit = hitTestNetNode(e);
  if (hit) {
    const g = hit.n.g;
    showPlotTip(e, `${esc(g.Symbol || g.Gene)} (${esc(g.Gene)})`, [
      esc(g.Product || ''),
      `Degree in view: ${hit.n.deg} · Priority: ${num(g.Target_Priority,1)} · Host log₂FC: ${num(g.host_log2FC,2)}`,
      'Drag to move · Double-click to open 3D Explorer'
    ]);
  } else {
    hidePlotTip();
  }
}
function onNetMouseUp() { netDragNode = null; }
function onNetDblClick(e) {
  const hit = hitTestNetNode(e);
  if (hit) jumpToGene(hit.n.id);
}
function exportNetworkEdgesCSV() {
  if (!netEdges.length) return;
  const cols = ['Source_Gene','Source_Symbol','Target_Gene','Target_Symbol','Score_or_Corr','Coexpressed','Same_Operon'];
  const rows = netEdges.map(e => ({
    Source_Gene: netNodes[e.si].id, Source_Symbol: netNodes[e.si].g.Symbol || '',
    Target_Gene: netNodes[e.ti].id, Target_Symbol: netNodes[e.ti].g.Symbol || '',
    Score_or_Corr: e.w, Coexpressed: e.coexpr, Same_Operon: e.operon
  }));
  downloadBlob(rowsToCSV(cols, rows), 'bps_subnetwork_edges.csv');
}

/* 145 Genomic Islands Karyotype & Species Orthology */
function renderIslandsAndSpecies() {
  const islands = (D.atlas && D.atlas.islands) ? D.atlas.islands : [];
  if (!islands.length) return;
  const W = 980, H = 148;
  const chr1Len = 4074542, chr2Len = 3173005;
  const x0 = 105, span1 = 830, span2 = Math.round((chr2Len / chr1Len) * span1);

  const drawIsl = (r) => {
    const isC2 = String(r.Chr).includes('2');
    const y = isC2 ? 88 : 34;
    const maxBp = isC2 ? chr2Len : chr1Len;
    const sp = isC2 ? span2 : span1;
    const sx = x0 + ((r.Start || 0) / maxBp) * sp;
    const w = Math.max(3.5, (((r.End || r.Start) - (r.Start || 0)) / maxBp) * sp);
    const col = r.pathogenicity_island ? '#c5221f' : '#00709b';
    const firstGene = (r.members || '').split(/[;, ]+/)[0] || '';
    return `<rect x="${sx.toFixed(1)}" y="${y}" width="${w.toFixed(1)}" height="22" rx="3" fill="${col}" fill-opacity="0.86" style="cursor:pointer;"
      onclick="${firstGene ? `jumpToGene('${escAttr(firstGene)}')` : ''}"
      onmousemove="showPlotTip(event,'Island ${escAttr(r.Island_ID)} (Chr ${escAttr(r.Chr)})',['${r.Start}–${r.End} bp · ${r.n_genes} genes · Mean GC ${num(r.mean_GC,1)}%','${r.pathogenicity_island ? 'Candidate Pathogenicity Island ('+r.n_virulence+' virulence loci)' : 'Horizontally acquired genomic island'}'])"
      onmouseleave="hidePlotTip()"/>`;
  };

  document.getElementById('islands-karyotype-wrap').innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
    <text x="12" y="49" font-size="11.5" font-weight="700" fill="#202124">Chr 1 (4.07 Mb)</text>
    <rect x="${x0}" y="40" width="${span1}" height="10" rx="5" fill="#e2e8f0"/>
    <text x="12" y="103" font-size="11.5" font-weight="700" fill="#202124">Chr 2 (3.17 Mb)</text>
    <rect x="${x0}" y="94" width="${span2}" height="10" rx="5" fill="#e2e8f0"/>
    ${islands.map(drawIsl).join('')}
    <text x="${x0}" y="136" font-size="10" fill="#5f6368"><tspan fill="#c5221f" font-weight="700">&#9632;</tspan> Candidate Pathogenicity Island (Virulence + Absent in B. thailandensis) &nbsp;&middot;&nbsp; <tspan fill="#00709b" font-weight="700">&#9632;</tspan> Genomic Island (Click block to inspect locus)</text>
  </svg>`;
  attachSvgHud('islands-karyotype-wrap', 'BPS_145_Genomic_Islands_Karyotype', 'K96243 Genomic & Pathogenicity Islands');
  renderIslandsTable();
}

function renderIslandsTable() {
  const islands = (D.atlas && D.atlas.islands) ? D.atlas.islands : [];
  const cf = document.getElementById('isl-chr-filter').value;
  const q = (document.getElementById('isl-search').value || '').trim().toLowerCase();
  const filt = islands.filter(r => {
    if (cf === 'PAI' && !r.pathogenicity_island) return false;
    if (cf === '1' && String(r.Chr).includes('2')) return false;
    if (cf === '2' && !String(r.Chr).includes('2')) return false;
    if (q && !`${r.Island_ID} ${r.members||''}`.toLowerCase().includes(q)) return false;
    return true;
  });
  document.getElementById('islands-tbody').innerHTML = filt.map(r => {
    const first = (r.members || '').split(/[;, ]+/)[0] || '';
    return `<tr class="clickable" onclick="${first ? `jumpToGene('${escAttr(first)}')` : ''}">
      <td class="mono"><strong>${esc(r.Island_ID)}</strong></td>
      <td class="mono">${esc(fmtChr(r.Chr))}</td>
      <td class="mono" data-sort="${r.Start}">${(r.Start||0).toLocaleString()}&ndash;${(r.End||0).toLocaleString()}</td>
      <td class="mono" data-sort="${r.n_genes}">${r.n_genes}</td>
      <td class="mono" data-sort="${r.mean_GC}">${num(r.mean_GC, 1)}%</td>
      <td class="mono" data-sort="${r.n_virulence}">${r.n_virulence}</td>
      <td>${r.pathogenicity_island ? '<span class="pill pill-bad">Pathogenicity Island</span> ' : '<span class="pill pill-info">Genomic Island</span> '} <span class="mono" style="font-size:0.72rem;">${esc(smartTrunc(r.members||'', 56))}</span></td>
    </tr>`;
  }).join('');
}

/* Resistance (AMR) & Dual-Role Workbench */
function renderAmrWorkbench() {
  const amr = D.amr || {};
  const f = document.getElementById('amr-filter').value;
  const prof = (amr.profile || []).filter(r => {
    if (f === 'DUAL') return r.dual_role == 1;
    if (f === 'MECH') return r.has_curated_mechanism == 1;
    return true;
  });

  // Top 14 AMR genes condition expression SVG heatmap
  const topAmr = prof.slice(0, 14);
  const conds = OM.cond_names || ['Mouse_Infection','Human_Associated','Biofilm','Stress_Response','Mutant_Study','Pure_Bacterial'];
  if (topAmr.length && OM.expr_by_gene) {
    const cW = 68, cH = 21, lW = 140, tH = 28;
    const W = lW + conds.length * cW + 12, H = tH + topAmr.length * cH + 10;
    const hdr = conds.map((c, j) => `<text x="${lW + j * cW + cW / 2}" y="18" text-anchor="middle" font-size="9.5" font-weight="600" fill="#202124">${esc((COND_LABELS[c]||c).split(' ')[0])}</text>`).join('');
    const rows = topAmr.map((r, i) => {
      const y = tH + i * cH;
      const arr = OM.expr_by_gene[r.Gene] || [0,0,0,0,0,0];
      const cells = conds.map((c, j) => {
        const lv = Math.min(10, Math.log2((arr[j] || 0) + 1));
        const frac = lv / 10;
        const bg = `rgb(${Math.round(248 - 220 * frac)},${Math.round(250 - 140 * frac)},${Math.round(252 - 110 * frac)})`;
        return `<rect x="${lW + j * cW}" y="${y}" width="${cW - 2}" height="${cH - 2}" rx="2.5" fill="${bg}" onmousemove="showPlotTip(event,'${escAttr(r.Symbol || r.Gene)} · ${escAttr(c)}',['Mean TPM: ${(arr[j]||0).toFixed(1)}'])" onmouseleave="hidePlotTip()"/>`;
      }).join('');
      return `<text x="${lW - 6}" y="${y + 14}" text-anchor="end" font-size="10" font-weight="600" fill="#00709b" style="cursor:pointer;" onclick="jumpToGene('${escAttr(r.Gene)}')">${esc((r.Symbol || r.Gene).slice(0, 18))}</text>${cells}`;
    }).join('');
    document.getElementById('amr-heatmap-wrap').innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">${hdr}${rows}</svg>`;
    attachSvgHud('amr-heatmap-wrap', 'BPS_AMR_Condition_Expression', 'AMR Determinant Expression Across Conditions');
  }

  document.getElementById('amr-profile-tbody').innerHTML = prof.map(r => `<tr class="clickable" onclick="jumpToGene('${escAttr(r.Gene)}')">
    <td class="mono">${esc(r.Gene)}</td>
    <td><strong>${esc(r.Symbol || r.amrfinder_symbol)}</strong></td>
    <td class="mono" data-sort="${r.host_lfc ?? -99}" style="color:${(r.host_lfc||0)>1?'var(--crimson)':'var(--ink)'};">${num(r.host_lfc, 2)}</td>
    <td>${r.dual_role == 1 ? '<span class="pill pill-bad">Dual-Role</span>' : '—'}</td>
    <td class="mono" data-sort="${r.n_variants || 0}">${r.n_variants || 0} (${r.n_missense || 0} mis)</td>
    <td style="font-size:0.74rem;">${esc(r.resistance_mechanism || r.amrfinder_class || r.Product || '')}${r.resistance_drugs ? ' · <strong>'+esc(r.resistance_drugs)+'</strong>' : ''}</td>
  </tr>`).join('');

  document.getElementById('rm-tbody').innerHTML = (amr.resistance_mutations || []).map(r => `<tr class="clickable" onclick="jumpToGene('${escAttr(r.locus_tag)}')">
    <td><strong>${esc(r.drug)}</strong></td>
    <td class="mono">${esc(r.gene)} (${esc(r.locus_tag)})</td>
    <td><strong>${esc(r.change)}</strong> <span class="meta-note">(${esc(r.mechanism_type)})</span></td>
    <td style="font-size:0.74rem;">${esc(r.effect)}</td>
    <td class="mono">${r.pmid ? `<a href="https://pubmed.ncbi.nlm.nih.gov/${encodeURIComponent(r.pmid)}/" target="_blank" rel="noopener" onclick="event.stopPropagation()">${esc(r.pmid)}</a>` : '—'}</td>
  </tr>`).join('');

  document.getElementById('amrfinder-tbody').innerHTML = (amr.amrfinder || []).map(r => `<tr class="clickable" onclick="jumpToGene('${escAttr(r.locus_tag)}')">
    <td><strong>${esc(r.symbol)}</strong></td>
    <td class="mono">${esc(r.locus_tag)}</td>
    <td>${esc(r.cls)} / ${esc(r.subcls)}</td>
    <td class="mono">${esc(r.ident)}% / ${esc(r.cov)}%</td>
    <td>${r.already_in_card ? 'Yes' : 'Novel'}</td>
  </tr>`).join('');
}

/* ============================================================================
   TAB 5: PRIME MM-GBSA SELECTIVITY, TUNABLE SCORECARD, QSAR/SALI 2D & PDBs
   ============================================================================ */
function openDockedPose3D(targetSym, cmpdName) {
  const targetToGene = { sctN: 'BPS_RS26365', bsaS: 'BPS_RS27110', tssH: 'BPS_RS19195', penA: 'BPS_RS23870' };
  if (targetSym === 'ATP5F1B_human') {
    switchTab('tab-explorer', document.getElementById('btn-tab-explorer'));
    setTimeout(() => {
      const sSel = document.getElementById('mol3d-struct-sel');
      sSel.dataset.prefLig = cmpdName;
      sSel.value = 'bundled:ATP5F1B_human';
      onChange3DStructure();
    }, 60);
    return;
  }
  jumpToGene(targetToGene[targetSym] || 'BPS_RS26365', cmpdName);
}

function renderSelectivityView() {
  const tf = document.getElementById('sel-target-filter').value;
  const allRows = (D.selectivity && D.selectivity.mmgbsa) ? D.selectivity.mmgbsa : [];
  const filt = allRows.filter(r => tf === 'ALL' ? true : r.Target_Symbol === tf);

  // 2D Scatter: Bacterial MM-GBSA dG (X) vs Human ATP5F1B dG (Y)
  const pairs = allRows.filter(r => r.Target_Symbol !== 'ATP5F1B_human' && r.MMGBSA_dG_Bind_kcal_mol !== null && r.Human_ATP5F1B_dG_Bind_kcal_mol !== null && (tf === 'ALL' || r.Target_Symbol === tf));
  if (pairs.length) {
    const W = 620, H = 338, padL = 56, padR = 22, padT = 32, padB = 40;
    const allDg = pairs.flatMap(r => [r.MMGBSA_dG_Bind_kcal_mol, r.Human_ATP5F1B_dG_Bind_kcal_mol]);
    const mn = Math.min(...allDg, -75) - 3, mx = Math.max(...allDg, -10) + 3;
    const sx = v => padL + ((v - mn) / (mx - mn)) * (W - padL - padR);
    const sy = v => H - padB - ((v - mn) / (mx - mn)) * (H - padT - padB);

    const dots = pairs.map(r => {
      const ddg = r.ddG_Selectivity_vs_ATP5F1B || 0;
      const col = ddg >= 3 ? '#137333' : (ddg >= 0 ? '#b06000' : '#c5221f');
      return `<circle cx="${sx(r.MMGBSA_dG_Bind_kcal_mol).toFixed(1)}" cy="${sy(r.Human_ATP5F1B_dG_Bind_kcal_mol).toFixed(1)}" r="5.2" fill="${col}" fill-opacity="0.84" stroke="#ffffff" stroke-width="1" style="cursor:pointer;"
        onclick="openDockedPose3D('${escAttr(r.Target_Symbol)}','${escAttr(r.Compound)}')"
        onmousemove="showPlotTip(event,'${escAttr(r.Target_Symbol)} + ${escAttr(r.Compound)}',['Bacterial ΔG: ${num(r.MMGBSA_dG_Bind_kcal_mol,2)} kcal/mol · Human ATP5F1B ΔG: ${num(r.Human_ATP5F1B_dG_Bind_kcal_mol,2)}','ΔΔG Selectivity: ${ddg>=0?'+':''}${num(ddg,2)} kcal/mol (Click for 3D Pose)'])"
        onmouseleave="hidePlotTip()"/>`;
    }).join('');

    document.getElementById('mmgbsa-scatter-wrap').innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
      <rect x="${padL}" y="${padT}" width="${W - padL - padR}" height="${H - padT - padB}" fill="#ffffff" stroke="#e2e8f0" rx="6"/>
      <line x1="${sx(mn)}" y1="${sy(mn)}" x2="${sx(mx)}" y2="${sy(mx)}" stroke="#94a3b8" stroke-dasharray="4,3"/>
      <line x1="${sx(mn)}" y1="${sy(mn + 3)}" x2="${sx(mx - 3)}" y2="${sy(mx)}" stroke="#137333" stroke-dasharray="3,3"/>
      <text x="${padL + 10}" y="${padT + 17}" font-size="10" font-weight="600" fill="#137333">Upper-Left: Bacterial-Selective (&Delta;&Delta;G &ge; +3 kcal/mol)</text>
      <text x="${(padL + W - padR) / 2}" y="${H - 8}" text-anchor="middle" font-size="10.8" font-weight="600" fill="#475569">Bacterial Prime MM-GBSA &Delta;G_bind (kcal/mol, more negative = stronger)</text>
      <text x="16" y="${(padT + H - padB) / 2}" text-anchor="middle" font-size="10.8" font-weight="600" fill="#475569" transform="rotate(-90 16 ${(padT + H - padB) / 2})">Human ATP5F1B &Delta;G_bind</text>
      ${dots}
    </svg>`;
    attachSvgHud('mmgbsa-scatter-wrap', 'BPS_MMGBSA_Human_ATP5F1B_Selectivity', 'Bacterial vs Human ATP5F1B MM-GBSA Selectivity');
  }

  document.getElementById('mmgbsa-tbody').innerHTML = filt.map(r => {
    const cls = (r.Selectivity_Window || '').startsWith('Selective') ? 'pill-ok'
      : ((r.Selectivity_Window || '').startsWith('Moderate') ? 'pill-warn'
      : ((r.Selectivity_Window || '').startsWith('Off-target') ? 'pill-bad' : 'pill-neutral'));
    return `<tr>
      <td><button class="btn-subtle" style="height:23px;padding:0 7px;font-size:0.71rem;" onclick="openDockedPose3D('${escAttr(r.Target_Symbol)}','${escAttr(r.Compound)}')">Pose</button></td>
      <td><strong>${esc(r.Target_Symbol)}</strong></td>
      <td>${esc(r.Compound)}</td>
      <td class="mono" data-sort="${r.Docking_Score_kcal_mol ?? 0}">${num(r.Docking_Score_kcal_mol, 2)}</td>
      <td class="mono" data-sort="${r.MMGBSA_dG_Bind_kcal_mol ?? 0}">${num(r.MMGBSA_dG_Bind_kcal_mol, 2)}</td>
      <td class="mono" data-sort="${r.Human_ATP5F1B_dG_Bind_kcal_mol ?? 0}">${num(r.Human_ATP5F1B_dG_Bind_kcal_mol, 2)}</td>
      <td class="mono" data-sort="${r.ddG_Selectivity_vs_ATP5F1B ?? -999}"><strong>${r.ddG_Selectivity_vs_ATP5F1B !== null && r.ddG_Selectivity_vs_ATP5F1B !== undefined ? (r.ddG_Selectivity_vs_ATP5F1B >= 0 ? '+' : '') + num(r.ddG_Selectivity_vs_ATP5F1B, 2) : '—'}</strong></td>
      <td><span class="pill ${cls}" title="${escAttr(r.Selectivity_Window)}">${esc(shortWindowLbl(r.Selectivity_Window))}</span></td>
    </tr>`;
  }).join('');

  const smRows = ((D.selectivity && D.selectivity.sitemap_all) || []).filter(s => s.Site_Rank === 1);
  document.getElementById('sitemap-tbody').innerHTML = smRows.map(s => `<tr>
    <td><strong>${esc(s.Symbol)}</strong> <span class="mono" style="font-size:0.7rem;">(${esc(s.Gene)})</span></td>
    <td class="mono">${esc(s.Structure_Source)}</td>
    <td class="mono"><strong>${num(s.Dscore, 3)}</strong></td>
    <td class="mono">${num(s.SiteScore, 3)}</td>
    <td class="mono">${num(s.Volume_A3, 1)}</td>
    <td><span class="pill ${(s.Dscore || 0) >= 0.98 ? 'pill-ok' : 'pill-warn'}" title="${escAttr(s.Druggability_Class)}">${(s.Dscore || 0) >= 0.98 ? 'Druggable' : 'Sub-druggable'}</span></td>
    <td><button class="btn-subtle" style="height:23px;padding:0 7px;" onclick="jumpToGene('${escAttr(s.Gene)}')">3D</button></td>
  </tr>`).join('');
}

function exportMmgbsaCSV() {
  const rows = (D.selectivity && D.selectivity.mmgbsa) ? D.selectivity.mmgbsa : [];
  if (!rows.length) return;
  downloadBlob(rowsToCSV(Object.keys(rows[0]), rows), 'bps_mmgbsa_human_atp5f1b_selectivity.csv');
}

/* Sensitivity-Tunable 6,425-Gene Target Scorecard */
let lastRankedScorecard = [];
function resetScorecardWeights() {
  ['w-host','w-ess','w-vir','w-cons','w-amr'].forEach(id => { document.getElementById(id).value = '1'; });
  document.getElementById('sc-vir-only').checked = false;
  document.getElementById('sc-drug-only').checked = false;
  renderInteractiveScorecard();
}

function renderInteractiveScorecard() {
  const wHost = parseFloat(document.getElementById('w-host').value);
  const wEss = parseFloat(document.getElementById('w-ess').value);
  const wVir = parseFloat(document.getElementById('w-vir').value);
  const wCons = parseFloat(document.getElementById('w-cons').value);
  const wAmr = parseFloat(document.getElementById('w-amr').value);
  document.getElementById('w-host-v').textContent = wHost.toFixed(2) + '×';
  document.getElementById('w-ess-v').textContent = wEss.toFixed(2) + '×';
  document.getElementById('w-vir-v').textContent = wVir.toFixed(2) + '×';
  document.getElementById('w-cons-v').textContent = wCons.toFixed(2) + '×';
  document.getElementById('w-amr-v').textContent = wAmr.toFixed(2) + '×';

  const virOnly = document.getElementById('sc-vir-only').checked;
  const drugOnly = document.getElementById('sc-drug-only').checked;
  const isDefault = (wHost === 1 && wEss === 1 && wVir === 1 && wCons === 1 && wAmr === 1);

  const scored = [];
  for (let i = 0; i < GENES.length; i++) {
    const g = GENES[i];
    if (virOnly && g.Is_Virulence !== 1) continue;
    if (drugOnly && !g.Druggable_Family) continue;
    let sc = g.Target_Priority || 0;
    if (!isDefault) {
      const dHost = Math.max(0, Math.min(22, (g.host_log2FC || 0) * 3.2)) * (wHost - 1);
      const dEss = (g.essential === 1 ? 10 : 0) * (wEss - 1);
      const dVir = (g.Is_Virulence === 1 ? 12 : 0) * (wVir - 1);
      const dCons = ((g.Conservation_breadth || 0) * 2.5) * (wCons - 1);
      const dAmr = -(g.Is_AMR === 1 ? 10 : 0) * (wAmr - 1);
      sc = Math.max(0, Math.min(100, sc + dHost + dEss + dVir + dCons + dAmr));
    }
    const tier = isDefault ? (g.Target_Tier || 'Low') : (sc >= 65 ? 'Top' : (sc >= 50 ? 'Strong' : (sc >= 35 ? 'Moderate' : 'Low')));
    scored.push({ g, sc, tier });
  }
  scored.sort((a, b) => b.sc - a.sc);
  lastRankedScorecard = scored;

  const top20 = scored.slice(0, 20);
  const bH = 20, lW = 145, W = 540, H = top20.length * bH + 22;
  const bars = top20.map((x, i) => {
    const y = 8 + i * bH;
    const w = Math.max(4, (x.sc / 100) * 330);
    const col = x.tier === 'Top' ? '#c5221f' : (x.tier === 'Strong' ? '#00709b' : '#0d9488');
    return `<g style="cursor:pointer;" onclick="jumpToGene('${escAttr(x.g.Gene)}')">
      <text x="${lW - 8}" y="${y + 13}" text-anchor="end" font-size="10.2" font-weight="600" fill="#202124">${esc((x.g.Symbol || x.g.Gene).slice(0, 18))}</text>
      <rect x="${lW}" y="${y + 2}" width="${w.toFixed(1)}" height="13" rx="3" fill="${col}"/>
      <text x="${(lW + w + 6).toFixed(1)}" y="${y + 13}" font-size="10" font-family="monospace" fill="#202124">${x.sc.toFixed(1)}</text>
    </g>`;
  }).join('');
  document.getElementById('sc-top-bars-wrap').innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">${bars}</svg>`;
  attachSvgHud('sc-top-bars-wrap', 'BPS_Top20_Target_Scorecard', 'Top 20 Prioritized Antibacterial & Anti-Virulence Targets');

  document.getElementById('sc-ranked-tbody').innerHTML = scored.slice(0, 180).map((x, idx) => `<tr class="clickable" onclick="jumpToGene('${escAttr(x.g.Gene)}')">
    <td class="mono">${idx + 1}</td>
    <td class="mono">${esc(x.g.Gene)}</td>
    <td><strong>${esc(x.g.Symbol)}</strong></td>
    <td class="mono" data-sort="${x.sc}"><strong>${x.sc.toFixed(1)}</strong></td>
    <td><span class="pill ${x.tier==='Top'?'pill-bad':(x.tier==='Strong'?'pill-info':'pill-neutral')}">${esc(x.tier)}</span></td>
    <td class="mono">${num(x.g.host_log2FC, 2)}</td>
    <td>${x.g.essential === 1 ? '<span class="pill pill-ok">Yes</span>' : 'No'}</td>
    <td style="font-size:0.74rem;">${esc(smartTrunc(x.g.Druggable_Family || x.g.Product || '', 38))}</td>
  </tr>`).join('');
}

function exportScorecardCSV() {
  if (!lastRankedScorecard.length) renderInteractiveScorecard();
  const cols = ['Rank','Gene','Symbol','Product','Adjusted_Score','Frozen_v14_Priority','Tier','host_log2FC','essential','Is_Virulence','Is_AMR','Druggable_Family'];
  const rows = lastRankedScorecard.map((x, i) => ({
    Rank: i + 1, Gene: x.g.Gene, Symbol: x.g.Symbol || '', Product: x.g.Product || '',
    Adjusted_Score: x.sc.toFixed(2), Frozen_v14_Priority: x.g.Target_Priority ?? '',
    Tier: x.tier, host_log2FC: x.g.host_log2FC ?? '', essential: x.g.essential,
    Is_Virulence: x.g.Is_Virulence, Is_AMR: x.g.Is_AMR, Druggable_Family: x.g.Druggable_Family || ''
  }));
  downloadBlob(rowsToCSV(cols, rows), 'bps_ranked_target_scorecard.csv');
}

/* ChEMBL Scaffold-Split QSAR Parity, Tukey HSD, SALI 2D RDKit Cliffs & MMPA */
let cliffMode = 'sali';
function renderQsarSaliMmpa() {
  const ep = document.getElementById('qsar-ep-sel').value;
  const qsar = D.qsar || {};
  const preds = (qsar.predictions || []).filter(p => p.Target === ep && p.Actual !== null && p.Predicted !== null);
  const bench = (qsar.benchmarks || []).filter(b => b.Target === ep);
  const tukey = {};
  (qsar.tukey_tiers || []).filter(t => t.Target === ep).forEach(t => { tukey[t.Model_Key] = t.Tier; });

  if (preds.length) {
    const W = 560, H = 298, padL = 52, padR = 20, padT = 32, padB = 38;
    const vals = preds.flatMap(p => [p.Actual, p.Predicted]);
    const mn = Math.min(...vals) - 0.3, mx = Math.max(...vals) + 0.3;
    const sx = v => padL + ((v - mn) / (mx - mn || 1)) * (W - padL - padR);
    const sy = v => H - padB - ((v - mn) / (mx - mn || 1)) * (H - padT - padB);
    const dots = preds.map(p => {
      const isHoldout = String(p.Split || '').toLowerCase().includes('test') || String(p.Split || '').toLowerCase().includes('scaf');
      const col = isHoldout ? '#c5221f' : '#00709b';
      return `<circle cx="${sx(p.Actual).toFixed(1)}" cy="${sy(p.Predicted).toFixed(1)}" r="4" fill="${col}" fill-opacity="0.78" stroke="#ffffff" stroke-width="0.7"
        onmousemove="showPlotTip(event,'${escAttr(p.Compound_ID)} (${escAttr(p.Split)})',['Experimental: ${num(p.Actual,2)} · Predicted: ${num(p.Predicted,2)}','Residual: ${num(p.Residual,2)} · Model: ${escAttr(p.Best_Model || '')}'])"
        onmouseleave="hidePlotTip()"/>`;
    }).join('');
    document.getElementById('qsar-parity-wrap').innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
      <rect x="${padL}" y="${padT}" width="${W - padL - padR}" height="${H - padT - padB}" fill="#ffffff" stroke="#e2e8f0" rx="6"/>
      <line x1="${sx(mn)}" y1="${sy(mn)}" x2="${sx(mx)}" y2="${sy(mx)}" stroke="#64748b" stroke-dasharray="4,3"/>
      <text x="${padL + 10}" y="${padT + 16}" font-size="10" fill="#475569"><tspan fill="#00709b" font-weight="700">&#9679;</tspan> Nested-CV OOF &nbsp; <tspan fill="#c5221f" font-weight="700">&#9679;</tspan> Bemis-Murcko Scaffold Holdout</text>
      <text x="${(padL + W - padR) / 2}" y="${H - 7}" text-anchor="middle" font-size="11" font-weight="600" fill="#475569">Experimental ${esc(ep)} (&minus;log₁₀ M)</text>
      <text x="15" y="${(padT + H - padB) / 2}" text-anchor="middle" font-size="11" font-weight="600" fill="#475569" transform="rotate(-90 15 ${(padT + H - padB) / 2})">Predicted ${esc(ep)}</text>
      ${dots}
    </svg>`;
    attachSvgHud('qsar-parity-wrap', `BPS_QSAR_Parity_${ep}`, `QSAR Parity (${ep})`);
  }

  document.getElementById('qsar-bench-tbody').innerHTML = bench.map(b => {
    const tk = tukey[`${b.Feature_Set}__${b.Model}`] || tukey[b.Model] || 'A';
    return `<tr>
      <td>${esc(b.Feature_Set)}</td>
      <td><strong>${esc(b.Model)}</strong></td>
      <td class="mono" data-sort="${b.Train_CV_R2 ?? -9}">${num(b.Train_CV_R2, 3)}</td>
      <td class="mono" data-sort="${b.Test_R2 ?? -9}">${num(b.Test_R2, 3)}</td>
      <td class="mono" data-sort="${b.Test_RMSE ?? 99}">${num(b.Test_RMSE, 3)}</td>
      <td><span class="pill ${tk==='A'?'pill-ok':'pill-neutral'}">Tier ${esc(tk)}</span></td>
    </tr>`;
  }).join('');

  renderCliffModeTable();
}

function setCliffTableMode(mode, btn) {
  cliffMode = mode;
  if (btn && btn.parentElement) {
    btn.parentElement.querySelectorAll('.seg-btn').forEach(b => b.classList.remove('active'));
    btn.classList.add('active');
  }
  renderCliffModeTable();
}

function renderCliffModeTable() {
  const ep = document.getElementById('qsar-ep-sel').value;
  const qsar = D.qsar || {};
  const box = document.getElementById('cliff-table-container');
  if (cliffMode === 'sali') {
    const rows = (qsar.sali_cliffs || []).filter(r => !ep || r.Endpoint === ep || (qsar.sali_cliffs || []).filter(x => x.Endpoint === ep).length === 0);
    if (rows[0]) renderCliffPair2D(rows[0], 'sali');
    box.innerHTML = `<table id="sali-tbl">
      <thead><tr><th>Endpoint</th><th>Compound 1</th><th>Compound 2</th><th>&Delta;Act</th><th>Tanimoto</th><th data-term="sali_cliff">SALI</th></tr></thead>
      <tbody>${rows.map((r, i) => `<tr class="clickable" onclick="renderCliffPair2D(D.qsar.sali_cliffs[${(qsar.sali_cliffs||[]).indexOf(r)}],'sali')">
        <td class="mono">${esc(r.Endpoint)}</td><td class="mono">${esc(r.Compound_1)}</td><td class="mono">${esc(r.Compound_2)}</td>
        <td class="mono">${num(r.Delta_Activity,2)}</td><td class="mono">${num(r.Similarity,3)}</td><td class="mono"><strong>${num(r.SALI,1)}</strong></td>
      </tr>`).join('')}</tbody></table>`;
  } else if (cliffMode === 'mmpa') {
    const rows = (qsar.mmpa_pairs || []).filter(r => !ep || r.Endpoint === ep || (qsar.mmpa_pairs || []).filter(x => x.Endpoint === ep).length === 0);
    if (rows[0]) renderCliffPair2D(rows[0], 'mmpa');
    box.innerHTML = `<table id="mmpa-tbl">
      <thead><tr><th>Endpoint</th><th>Pair</th><th>Transformation (R1 &rarr; R2)</th><th>&Delta;Act</th><th>Fold</th></tr></thead>
      <tbody>${rows.map(r => `<tr class="clickable" onclick="renderCliffPair2D(D.qsar.mmpa_pairs[${(qsar.mmpa_pairs||[]).indexOf(r)}],'mmpa')">
        <td class="mono">${esc(r.Endpoint)}</td><td class="mono">${esc(r.Compound_1)} &rarr; ${esc(r.Compound_2)}</td>
        <td class="mono" style="font-size:0.72rem;">${esc(r.Transformation)}</td>
        <td class="mono" style="color:${(r.Delta_Activity||0)>=0?'var(--emerald)':'var(--crimson)'};">${(r.Delta_Activity>=0?'+':'')+num(r.Delta_Activity,2)}</td>
        <td class="mono">${num(r.Fold_Change,1)}&times;</td>
      </tr>`).join('')}</tbody></table>`;
  } else {
    const bio = qsar.chembl_bio || [];
    box.innerHTML = `<table>
      <thead><tr><th>ChEMBL ID</th><th>Target</th><th>Assay</th><th>Value</th><th>pChEMBL</th><th>PMID</th></tr></thead>
      <tbody>${bio.slice(0, 160).map(b => `<tr class="clickable" onclick="${b.Gene ? `jumpToGene('${escAttr(b.Gene)}')` : ''}">
        <td class="mono"><strong>${esc(b.molecule_chembl_id)}</strong></td>
        <td>${esc(b.target_name)}</td><td>${esc(b.standard_type)}</td>
        <td class="mono">${esc(b.standard_value)} ${esc(b.standard_units)}</td>
        <td class="mono">${num(b.pchembl_value, 2)}</td>
        <td class="mono">${b.pubmed_id ? `<a href="https://pubmed.ncbi.nlm.nih.gov/${b.pubmed_id}/" target="_blank" rel="noopener">${b.pubmed_id}</a>` : '—'}</td>
      </tr>`).join('')}</tbody></table>`;
  }
}

function renderCliffPair2D(item, mode) {
  if (!item) return;
  const svg1 = CHEM2D[item.Compound_1] || '<div class="meta-note">2D structure on ChEMBL</div>';
  const svg2 = CHEM2D[item.Compound_2] || '<div class="meta-note">2D structure on ChEMBL</div>';
  const midInfo = mode === 'sali'
    ? `<div style="text-align:center;"><span class="pill pill-bad">SALI ${num(item.SALI, 1)}</span><div class="mono" style="font-size:0.74rem;margin-top:4px;">&Delta;pAct = ${num(item.Delta_Activity, 2)}<br>Tanimoto = ${num(item.Similarity, 3)}</div></div>`
    : `<div style="text-align:center;"><span class="pill pill-info">MMPA ${num(item.Fold_Change, 1)}&times;</span><div class="mono" style="font-size:0.71rem;margin-top:4px;">${esc((item.Transformation || '').slice(0, 28))}<br>&Delta;cLogP ${num(item.Delta_cLogP, 2)}</div></div>`;

  document.getElementById('cliff-2d-pair-view').innerHTML = `<div class="cliff-pair-box">
    <div style="text-align:center;">
      <div class="chem-svg-box" style="height:116px;background:#ffffff;border:1px solid var(--line-soft);">${svg1}</div>
      <div class="mono" style="font-size:0.76rem;font-weight:700;">${esc(item.Compound_1)}</div>
      <div class="meta-note">Activity: ${num(item.Activity_1, 2)}</div>
    </div>
    ${midInfo}
    <div style="text-align:center;">
      <div class="chem-svg-box" style="height:116px;background:#ffffff;border:1px solid var(--line-soft);">${svg2}</div>
      <div class="mono" style="font-size:0.76rem;font-weight:700;">${esc(item.Compound_2)}</div>
      <div class="meta-note">Activity: ${num(item.Activity_2, 2)}</div>
    </div>
  </div>`;
}

function renderPdbCatalogue() {
  const q = (document.getElementById('pdb-search').value || '').trim().toLowerCase();
  const ligOnly = document.getElementById('pdb-lig-only').checked;
  const all = (D.selectivity && D.selectivity.pdb_all) ? D.selectivity.pdb_all : [];
  const filt = all.filter(p => {
    if (ligOnly && !p.bound_ligands) return false;
    if (q && !`${p.pdb_id} ${p.Gene} ${p.Symbol||''} ${p.bound_ligands||''} ${p.title||''}`.toLowerCase().includes(q)) return false;
    return true;
  });
  document.getElementById('pdb-cat-tbody').innerHTML = filt.slice(0, 250).map(p => `<tr>
    <td><button class="btn-subtle" style="height:24px;padding:0 8px;" onclick="loadPdbInExplorer('${escAttr(p.Gene)}','${escAttr(p.pdb_id)}')">3D</button></td>
    <td class="mono"><a href="${escAttr(p.rcsb_url)}" target="_blank" rel="noopener"><strong>${esc(p.pdb_id)}</strong></a></td>
    <td><a href="#gene=${escAttr(p.Gene)}" onclick="jumpToGene('${escAttr(p.Gene)}');return false;"><strong>${esc(p.Symbol || p.Gene)}</strong></a></td>
    <td class="mono" data-sort="${p.Target_Priority ?? -1}">${num(p.Target_Priority, 1)}</td>
    <td class="mono" data-sort="${p.resolution_A ?? 99}">${p.resolution_A || '—'}</td>
    <td>${esc(p.method)}</td>
    <td class="mono">${esc(p.bound_ligands || '—')}</td>
    <td style="font-size:0.75rem;">${esc(smartTrunc(p.title || '', 72))}</td>
  </tr>`).join('');
}

/* ============================================================================
   TAB 6: 2D RDKIT DRUG GALLERY, CLINICALTRIALS, HOST HDT & EXACT ORA
   ============================================================================ */
let activeDrugName = 'Ceftazidime';

function renderClinicalMedchem() {
  const clin = D.clinical || {};
  const mc = clin.medchem || [];
  const f = document.getElementById('chem-cat-filter').value;
  const filt = mc.filter(r => {
    if (f === 'MPO4') return (r.CNS_MPO || 0) >= 4.0;
    if (f === 'ENTRY') return r.gram_neg_entry_favorable == 1;
    return true;
  });
  if (!mc.some(r => r.compound === activeDrugName) && mc[0]) activeDrugName = mc[0].compound;

  document.getElementById('chem-gallery-grid').innerHTML = filt.map(r => {
    const svg = CHEM2D[r.compound] || '<span class="meta-note">2D Structure</span>';
    const isAct = r.compound === activeDrugName;
    return `<div class="chem-card${isAct ? ' active' : ''}" onclick="selectClinicalDrug('${escAttr(r.compound)}')">
      <div>
        <div class="chem-svg-box">${svg}</div>
        <div style="font-weight:700;font-size:0.84rem;margin-bottom:2px;">${esc(String(r.compound || '').replace(/_/g, ' '))}</div>
        <div class="meta-note">${esc(r.category)}</div>
      </div>
      <div style="display:flex;gap:4px;flex-wrap:wrap;margin-top:7px;">
        <span class="pill ${(r.CNS_MPO||0)>=4?'pill-ok':'pill-neutral'}">MPO ${num(r.CNS_MPO,2)}</span>
        ${r.gram_neg_entry_favorable ? '<span class="pill pill-info">eNTRY+</span>' : ''}
        <span class="pill pill-neutral">MW ${Math.round(r.MW || 0)}</span>
      </div>
    </div>`;
  }).join('');

  selectClinicalDrug(activeDrugName, true);

  // TPSA vs CNS MPO scatter
  const W = 540, H = 240, padL = 48, padR = 20, padT = 30, padB = 34;
  const sx = v => padL + (Math.min(310, Math.max(0, v)) / 310) * (W - padL - padR);
  const sy = v => H - padB - (Math.min(6, Math.max(0, v)) / 6) * (H - padT - padB);
  const y4 = sy(4.0);
  const pts = mc.map(r => {
    const col = (r.CNS_MPO || 0) >= 4 ? '#137333' : (r.gram_neg_entry_favorable ? '#00709b' : '#b06000');
    const isSel = r.compound === activeDrugName;
    return `<circle cx="${sx(r.TPSA || 0).toFixed(1)}" cy="${sy(r.CNS_MPO || 0).toFixed(1)}" r="${isSel ? '6.8' : '4.8'}" fill="${col}" fill-opacity="0.86" stroke="${isSel ? '#111315' : '#ffffff'}" stroke-width="${isSel ? '2' : '1'}" style="cursor:pointer;"
      onclick="selectClinicalDrug('${escAttr(r.compound)}')"
      onmousemove="showPlotTip(event,'${escAttr(r.compound)} (${escAttr(r.category)})',['Pfizer CNS MPO: ${num(r.CNS_MPO,2)} · TPSA: ${num(r.TPSA,1)} Å² · cLogP: ${num(r.cLogP,2)}','Gram-negative eNTRY: ${r.gram_neg_entry_favorable ? 'Favorable' : 'Standard'}'])"
      onmouseleave="hidePlotTip()"/>`;
  }).join('');
  document.getElementById('cns-mpo-svg-wrap').innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
    <rect x="${padL}" y="${padT}" width="${W - padL - padR}" height="${H - padT - padB}" fill="#ffffff" stroke="#e2e8f0" rx="6"/>
    <line x1="${padL}" y1="${y4.toFixed(1)}" x2="${W - padR}" y2="${y4.toFixed(1)}" stroke="#137333" stroke-dasharray="4,3"/>
    <text x="${W - padR - 6}" y="${(y4 - 5).toFixed(1)}" text-anchor="end" font-size="9.5" font-weight="600" fill="#137333">Neuro-Melioidosis BBB Threshold (CNS MPO &ge; 4.0)</text>
    <text x="${(padL + W - padR) / 2}" y="${H - 7}" text-anchor="middle" font-size="10.5" font-weight="600" fill="#475569">Topological Polar Surface Area (TPSA, &Aring;&sup2;)</text>
    <text x="15" y="${(padT + H - padB) / 2}" text-anchor="middle" font-size="10.5" font-weight="600" fill="#475569" transform="rotate(-90 15 ${(padT + H - padB) / 2})">CNS MPO (0–6)</text>
    ${pts}
  </svg>`;
  attachSvgHud('cns-mpo-svg-wrap', 'BPS_NeuroMelioidosis_CNS_MPO', 'Neuro-Melioidosis BBB CNS MPO vs TPSA');
}

function selectClinicalDrug(cmpdName, skipGalleryRefresh = false) {
  activeDrugName = cmpdName;
  if (!skipGalleryRefresh) {
    document.querySelectorAll('#chem-gallery-grid .chem-card').forEach(el => {
      el.classList.toggle('active', el.textContent.includes(cmpdName));
    });
  }
  const clin = D.clinical || {};
  const m = (clin.medchem || []).find(x => x.compound.toLowerCase() === cmpdName.toLowerCase()) || {};
  const qp = (clin.qikprop || []).find(x => x.compound.toLowerCase() === cmpdName.toLowerCase());
  const fda = (clin.fda || []).find(x => (x.compound || '').toLowerCase() === cmpdName.toLowerCase() || (x.atlas_drug || '').toLowerCase() === cmpdName.toLowerCase());
  const cw = (clin.chembl_warnings || []).find(x => (x.compound || '').toLowerCase() === cmpdName.toLowerCase());
  const linkedGenes = (clin.gene_drugs || []).filter(g => (g.drug || '').toLowerCase() === cmpdName.toLowerCase());
  const svg = CHEM2D[m.compound || cmpdName] || '';

  const renderExpandableText = (label, rawText, maxChars = 220) => {
    if (!rawText) return '';
    const txt = String(rawText).trim();
    if (txt.length <= maxChars) return `<div><strong>${label}:</strong> ${esc(txt)}</div>`;
    return `<div><strong>${label}:</strong> ${esc(smartTrunc(txt, maxChars))} <details style="display:inline-block;margin-top:2px;"><summary style="cursor:pointer;color:var(--accent);font-weight:600;font-size:0.73rem;">Show full label text</summary><div style="margin-top:4px;padding:6px 9px;background:var(--canvas);border-radius:6px;border:1px solid var(--line-soft);">${esc(txt)}</div></details></div>`;
  };

  document.getElementById('drug-monograph-card').innerHTML = `
    <div style="display:flex;gap:14px;align-items:center;flex-wrap:wrap;margin-bottom:10px;">
      ${svg ? `<div style="width:150px;height:115px;border:1px solid var(--line-soft);border-radius:10px;padding:4px;background:#fcfcfd;display:flex;align-items:center;justify-content:center;">${svg}</div>` : ''}
      <div style="flex:1;min-width:210px;">
        <div style="display:flex;align-items:center;gap:7px;flex-wrap:wrap;">
          <h2 style="margin:0;font-size:1.12rem;">${esc(String(m.compound || cmpdName).replace(/_/g, ' '))}</h2>
          ${m.chembl_id ? `<span class="pill pill-info mono">${esc(m.chembl_id)}</span>` : ''}
          ${cw && cw.black_box_warning ? '<span class="pill pill-bad">US Boxed Warning</span>' : '<span class="pill pill-ok">No Boxed Warning</span>'}
        </div>
        <div class="meta-note" style="margin-top:3px;">${esc(m.category || '')}${fda && fda.trade_names ? ' · Brands: '+esc(smartTrunc(fda.trade_names, 65)) : ''}</div>
        <div class="mono" style="font-size:0.71rem;color:var(--ink-2);margin-top:6px;word-break:break-all;">SMILES: ${esc(m.canonical_smiles || '—')}</div>
      </div>
    </div>

    <div class="metric-tiles">
      <div class="m-tile"><span class="m-lbl" data-term="cns_mpo">Pfizer CNS MPO</span><div class="m-val">${num(m.CNS_MPO, 2)} / 6</div><div class="m-sub">${(m.CNS_MPO||0)>=4?'BBB Favorable':'Peripheral'}</div></div>
      <div class="m-tile"><span class="m-lbl" data-term="entry_rule">Gram-Neg eNTRY</span><div class="m-val">${m.gram_neg_entry_favorable ? 'Favorable' : 'Standard'}</div><div class="m-sub">Charge pH7.4: ${m.pH74_formal_charge ?? '—'}</div></div>
      <div class="m-tile"><span class="m-lbl">MW / TPSA / cLogP</span><div class="m-val" style="font-size:0.86rem;">${num(m.MW,0)} / ${num(m.TPSA,0)} / ${num(m.cLogP,1)}</div><div class="m-sub">QED ${num(m.QED,2)} · SA ${num(m.SA_Score,2)}</div></div>
    </div>

    ${qp ? `<div style="font-size:0.76rem;background:var(--canvas);padding:8px 10px;border-radius:8px;border:1px solid var(--line-soft);margin-bottom:8px;">
      <strong>Schrödinger QikProp 3D ADMET (OPLS4):</strong> #stars=<code>${qp.qikprop_stars}</code> · QPlogPo/w=<code>${num(qp.QPlogPo_w,2)}</code> · QPlogS=<code>${num(qp.QPlogS,2)}</code> · QPlogBB=<code>${num(qp.QPlogBB_CNS,2)}</code> · QPlogHERG=<code>${num(qp.QPlogHERG,2)}</code> · Oral Abs=<code>${num(qp.Pct_Human_Oral_Absorption,0)}%</code>
    </div>` : ''}

    <div style="font-size:0.77rem;color:var(--ink-2);display:flex;flex-direction:column;gap:6px;line-height:1.5;">
      ${fda && fda.mechanism_of_action ? renderExpandableText('FDA Mechanism', fda.mechanism_of_action, 225) : (cw && cw.mechanism_of_action ? renderExpandableText('ChEMBL Mechanism', cw.mechanism_of_action, 225) : '')}
      ${fda && fda.fda_indications ? renderExpandableText('FDA Indications', fda.fda_indications, 215) : ''}
      ${cw && cw.regulatory_warnings ? `<div style="color:var(--crimson);"><strong>Regulatory Safety:</strong> ${esc(cw.regulatory_warnings)}</div>` : ''}
      ${linkedGenes.length ? `<div><strong>K96243 Target-Family Loci (${linkedGenes.length}):</strong> ${linkedGenes.slice(0, 12).map(g => `<a href="#gene=${escAttr(g.Gene)}" onclick="jumpToGene('${escAttr(g.Gene)}');return false;">${esc(g.Symbol || g.Gene)}</a>`).join(', ')}</div>` : ''}
    </div>
  `;
}

function renderTrialsAndLit() {
  const clin = D.clinical || {};
  document.getElementById('trials-tbody').innerHTML = (clin.trials || []).map(t => `<tr>
    <td class="mono"><a href="${escAttr(t.trial_url)}" target="_blank" rel="noopener"><strong>${esc(t.nct_id)}</strong></a></td>
    <td>${esc(t.phase)}</td>
    <td><span class="pill ${t.overall_status==='COMPLETED'?'pill-ok':(t.overall_status==='RECRUITING'?'pill-info':'pill-neutral')}">${esc(t.overall_status)}</span></td>
    <td class="mono" data-sort="${t.enrollment || 0}">${t.enrollment ? t.enrollment.toLocaleString() : '—'}</td>
    <td>${esc(t.countries)}</td>
    <td><strong>${esc(t.matched_atlas_drugs)}</strong></td>
    <td><strong>${esc(t.brief_title)}</strong><div class="meta-note">${esc(smartTrunc(t.primary_outcome || '', 96))}</div></td>
  </tr>`).join('');

  const litAll = (D.host && D.host.literature) ? D.host.literature : [];
  const catSel = document.getElementById('lit-cat-sel');
  if (catSel.options.length <= 1 && litAll.length) {
    const cats = Array.from(new Set(litAll.map(l => l.topic_category).filter(Boolean))).sort();
    catSel.innerHTML = '<option value="ALL">All categories (90 papers)</option>' + cats.map(c => `<option value="${escAttr(c)}">${esc(c)}</option>`).join('');
  }
  const cf = catSel.value;
  const q = (document.getElementById('lit-q').value || '').trim().toLowerCase();
  const filt = litAll.filter(l => (cf === 'ALL' || l.topic_category === cf) && (!q || `${l.title} ${l.first_author} ${l.journal} ${l.matched_entities||''}`.toLowerCase().includes(q)));

  document.getElementById('lit-tbody').innerHTML = filt.map(l => `<tr>
    <td class="mono" data-sort="${l.pub_year || 0}">${esc(l.pub_year)}</td>
    <td class="mono" data-sort="${l.cited_by_count || 0}">${l.cited_by_count ?? 0}</td>
    <td><span class="pill pill-neutral">${esc(l.topic_category)}</span></td>
    <td>${esc(l.first_author)} · <em>${esc(l.journal)}</em></td>
    <td><a href="${escAttr(l.europepmc_url)}" target="_blank" rel="noopener"><strong>${esc(l.title)}</strong></a></td>
  </tr>`).join('');
}

function renderHostHdtView() {
  const host = D.host || {};
  document.getElementById('hdt-tbody').innerHTML = (host.hdt_targets || []).map(h => `<tr>
    <td><a href="${escAttr(h.opentargets_url)}" target="_blank" rel="noopener"><strong>${esc(h.human_symbol)}</strong></a> <span class="meta-note">(${esc(h.mouse_symbol)})</span></td>
    <td class="mono" data-sort="${h.mouse_mean_tpm || 0}">${num(h.mouse_mean_tpm, 1)}</td>
    <td class="mono">${esc(h.max_clinical_phase)}</td>
    <td><strong>${esc(h.known_hdt_drugs)}</strong></td>
    <td style="font-size:0.75rem;">${esc(h.functional_role)}${h.safety_notes ? ' · <span class="meta-note">'+esc(smartTrunc(h.safety_notes, 80))+'</span>' : ''}</td>
  </tr>`).join('');

  const mTop = (host.mouse_top || []).slice(0, 18);
  if (mTop.length) {
    const maxV = Math.max(...mTop.map(x => x.mean_TPM || 1), 10);
    const bH = 19, lW = 95, W = 520, H = mTop.length * bH + 16;
    const bars = mTop.map((x, i) => {
      const y = 6 + i * bH;
      const w = Math.max(4, ((x.mean_TPM || 0) / maxV) * 340);
      const col = x.immune ? '#c5221f' : '#00709b';
      return `<text x="${lW - 8}" y="${y + 13}" text-anchor="end" font-size="10.2" font-weight="600" fill="#202124">${esc(x.Symbol)}</text>
        <rect x="${lW}" y="${y + 2}" width="${w.toFixed(1)}" height="13" rx="3" fill="${col}"/>
        <text x="${(lW + w + 6).toFixed(1)}" y="${y + 13}" font-size="9.8" font-family="monospace" fill="#202124">${Math.round(x.mean_TPM)} TPM</text>`;
    }).join('');
    document.getElementById('host-top-bars-wrap').innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">${bars}</svg>`;
    attachSvgHud('host-top-bars-wrap', 'BPS_DualRNAseq_Mouse_Host_Top', 'Top Infected-Tissue Mouse Host Transcripts (PRJEB49023)');
  }

  document.getElementById('reactome-tbody').innerHTML = (host.reactome || []).map(r => `<tr>
    <td class="mono"><a href="${escAttr(r.reactome_url)}" target="_blank" rel="noopener">${esc(r.stId)}</a></td>
    <td>${esc(r.pathway_name)}</td>
    <td class="mono" data-sort="${r.entities_found}">${r.entities_found}/${r.entities_total}</td>
    <td class="mono" data-sort="${r.fdr}">${sci(r.fdr)}</td>
  </tr>`).join('');
}

/* Client-Side Batch Signature Triage + Exact Log-Factorial Hypergeometric ORA */
const LOG_FACT = new Float64Array(6500);
for (let i = 2; i < LOG_FACT.length; i++) LOG_FACT[i] = LOG_FACT[i - 1] + Math.log(i);
function logChoose(n, k) {
  if (k < 0 || k > n) return -Infinity;
  return LOG_FACT[n] - LOG_FACT[k] - LOG_FACT[n - k];
}
function exactHypergeomTail(k, M, n, N = 6425) {
  if (k <= 0) return 1.0;
  const maxI = Math.min(n, M);
  const denom = logChoose(N, n);
  let sumP = 0.0;
  for (let i = k; i <= maxI; i++) {
    sumP += Math.exp(logChoose(M, i) + logChoose(N - M, n - i) - denom);
  }
  return Math.min(1.0, Math.max(0.0, sumP));
}

let lastBatchMatched = [];
function loadSampleBatch(kind) {
  if (kind === 'inhost_top') {
    const top = GENES.filter(g => (g.host_log2FC || 0) > 2.5 && g.Is_Virulence === 1).slice(0, 35).map(g => g.Symbol || g.Gene);
    document.getElementById('batch-input').value = top.join(', ');
  } else {
    document.getElementById('batch-input').value = 'BPS_RS26365, sctV, sctC, sctJ, sctU, bsaS, bsaT, bsaZ, tssH, tssL, tssI, tssM, penA, oprM, folA, amrB, pchE, wcbB';
  }
  runBatchTriageAndOra();
}

function handleBatchSignatureDrop(e) {
  e.preventDefault();
  if (e.dataTransfer && e.dataTransfer.files && e.dataTransfer.files.length) {
    handleBatchFileInput(e.dataTransfer.files);
  }
}
function handleBatchFileInput(files) {
  if (!files || !files[0]) return;
  const reader = new FileReader();
  reader.onload = ev => {
    document.getElementById('batch-input').value = String(ev.target.result || '').slice(0, 120000);
    runBatchTriageAndOra();
  };
  reader.readAsText(files[0]);
}

function runBatchTriageAndOra() {
  const box = document.getElementById('batch-input');
  if (!box.value.trim()) {
    box.value = 'BPS_RS26365, sctV, tssL, tssH, bsaS, bsaT, tssI, penA, oprM, folA, amrB, pchE, wcbB';
  }
  const tokens = Array.from(new Set(box.value.split(/[\s,;|]+/).map(s => s.trim()).filter(Boolean)));
  const found = [];
  const seen = new Set();
  const unmatched = [];
  tokens.forEach(t => {
    const g = GENE_MAP.get(t.toUpperCase());
    if (g) {
      if (!seen.has(g.Gene)) { seen.add(g.Gene); found.push(g); }
    } else {
      unmatched.push(t);
    }
  });
  lastBatchMatched = found;

  const nEss = found.filter(g => g.essential === 1).length;
  const nHost = found.filter(g => (g.host_log2FC || 0) > 1 && (g.host_padj ?? 1) < 0.05).length;
  const nTop = found.filter(g => g.Target_Tier === 'Top' || g.Target_Tier === 'Strong').length;
  const nAmr = found.filter(g => g.Is_AMR === 1).length;

  document.getElementById('batch-summary-pills').innerHTML = `
    <span class="pill pill-info">${found.length} K96243 loci matched</span>
    <span class="pill pill-ok">${nEss} TraDIS essential (PMC3950516)</span>
    <span class="pill pill-bad">${nHost} in-host induced (log₂FC &gt; 1)</span>
    <span class="pill pill-info">${nTop} Top/Strong Scorecard</span>
    <span class="pill pill-warn">${nAmr} CARD AMR</span>
    ${unmatched.length ? `<span class="meta-note" style="margin-left:8px;">Unmatched (${unmatched.length}): ${esc(unmatched.slice(0, 8).join(', '))}</span>` : ''}
  `;

  document.getElementById('batch-triage-tbody').innerHTML = found.map(g => `<tr class="clickable" onclick="jumpToGene('${escAttr(g.Gene)}')">
    <td class="mono">${esc(g.Gene)}</td>
    <td><strong>${esc(g.Symbol)}</strong></td>
    <td class="mono" data-sort="${g.Target_Priority ?? -1}">${num(g.Target_Priority, 1)}</td>
    <td>${esc(g.Target_Tier)}</td>
    <td class="mono" data-sort="${g.host_log2FC ?? -99}">${num(g.host_log2FC, 2)}</td>
    <td>${g.essential === 1 ? '<span class="pill pill-ok">Yes</span>' : 'No'}</td>
    <td>${g.Is_Virulence ? '<span class="pill pill-warn">Vir</span> ' : ''}${g.Is_AMR ? '<span class="pill pill-bad">AMR</span>' : ''}</td>
  </tr>`).join('');

  // Exact Hypergeometric ORA across bundled K96243 gene sets
  const qSet = new Set(found.map(g => g.Gene));
  const N = GENES.length || 6425;
  const n = qSet.size;
  const oraSets = D.ora_sets || [];
  const rawRes = [];
  if (n >= 2) {
    oraSets.forEach(s => {
      const M = s.genes.length;
      if (M < 3) return;
      let k = 0;
      for (let i = 0; i < M; i++) if (qSet.has(s.genes[i])) k++;
      if (k === 0) return;
      const p = exactHypergeomTail(k, M, n, N);
      const fold = (k / n) / (M / N);
      rawRes.push({ id: s.id, desc: s.desc, k, M, fold, p });
    });
  }
  rawRes.sort((a, b) => a.p - b.p);
  const K = Math.max(1, oraSets.length);
  let prevFdr = 1.0;
  for (let i = rawRes.length - 1; i >= 0; i--) {
    const fdr = Math.min(prevFdr, (rawRes[i].p * K) / (i + 1));
    rawRes[i].fdr = fdr;
    prevFdr = fdr;
  }

  const topBars = rawRes.slice(0, 7);
  const maxNlp = Math.max(...topBars.map(r => -Math.log10(Math.max(1e-50, r.fdr))), 2);
  document.getElementById('ora-bars-wrap').innerHTML = topBars.length
    ? topBars.map(r => {
        const nlp = -Math.log10(Math.max(1e-50, r.fdr));
        const pct = Math.min(100, Math.max(6, (nlp / maxNlp) * 100));
        const col = r.fdr <= 0.05 ? 'rgba(0,112,155,0.20)' : 'rgba(148,163,184,0.20)';
        return `<div class="enrichr-row">
          <div class="enrichr-fill" style="width:${pct.toFixed(1)}%;background:${col};"></div>
          <span class="enrichr-lbl"><strong>${esc(r.id)}</strong> <span class="meta-note">(${r.k}/${r.M})</span></span>
          <span class="enrichr-val mono">FDR ${sci(r.fdr)} (${r.fold.toFixed(1)}&times;)</span>
        </div>`;
      }).join('')
    : '<div class="meta-note">Enter &ge;2 K96243 genes overlapping functional sets to compute exact hypergeometric ORA.</div>';

  document.getElementById('ora-results-tbody').innerHTML = rawRes.slice(0, 50).map(r => `<tr>
    <td><strong>${esc(r.id)}</strong><div class="meta-note">${esc(r.desc)}</div></td>
    <td class="mono" data-sort="${r.k}">${r.k} / ${r.M}</td>
    <td class="mono" data-sort="${r.fold}">${r.fold.toFixed(2)}&times;</td>
    <td class="mono" data-sort="${r.p}">${sci(r.p)}</td>
    <td class="mono" data-sort="${r.fdr}" style="color:${r.fdr<=0.05?'var(--emerald)':'var(--ink-2)'};font-weight:${r.fdr<=0.05?'700':'400'};">${sci(r.fdr)}</td>
  </tr>`).join('');
}

function exportBatchTriageCSV() {
  if (!lastBatchMatched.length) return;
  const cols = ['Gene','Legacy','Symbol','Product','Target_Priority','Target_Tier','host_log2FC','host_padj','essential','Is_Virulence','Is_AMR','Druggable_Family','UniProt','PDB'];
  downloadBlob(rowsToCSV(cols, lastBatchMatched), 'bps_batch_signature_triage.csv');
}

function exportBatchNotebook() {
  const ids = lastBatchMatched.map(g => g.Gene);
  const nb = {
    nbformat: 4, nbformat_minor: 5,
    metadata: { kernelspec: { display_name: 'Python 3', language: 'python', name: 'python3' } },
    cells: [
      {
        cell_type: 'markdown', metadata: {},
        source: ['# BPS Transcriptome Atlas (v1.4.0) — Reproducible Gene Signature Verification\n',
                 'Auto-generated client-side verification notebook querying the static REST JSON v1 API.']
      },
      {
        cell_type: 'code', execution_count: null, metadata: {}, outputs: [],
        source: [
          'import json, urllib.request\n',
          'import pandas as pd\n\n',
          'API = "https://siddugayam.github.io/BPS_Transcriptome_Atlas/api/v1"\n',
          `QUERY_LOCI = ${JSON.stringify(ids)}\n\n`,
          'records = []\n',
          'for locus in QUERY_LOCI:\n',
          '    with urllib.request.urlopen(f"{API}/genes/{locus}.json", timeout=20) as r:\n',
          '        records.append(json.loads(r.read().decode("utf-8")))\n',
          'df = pd.DataFrame([{k: rec.get(k) for k in ("Gene","Symbol","Product","Target_Priority","Target_Tier","host_log2FC","essential")} for rec in records])\n',
          'df.sort_values("Target_Priority", ascending=False)'
        ]
      }
    ]
  };
  downloadBlob(JSON.stringify(nb, null, 2), 'BPS_Atlas_Signature_Verification.ipynb', 'application/x-ipynb+json');
}

/* ============================================================================
   TAB 7: KATEX EQUATION GALLERY (F1-F18), CLIENT-SIDE SQL & REST API
   ============================================================================ */
let formulasRendered = false;
function renderFormulaGallery() {
  if (formulasRendered) return;
  const grid = document.getElementById('formula-cards-grid');
  const cards = D.formulas || [];
  if (!grid || !cards.length) return;

  grid.innerHTML = cards.map(f => {
    const varsHtml = (f.vars || []).map(([sym, desc]) =>
      `<div style="display:flex;gap:8px;align-items:baseline;"><span class="mono katex-inline" data-latex="${escAttr(sym)}" style="background:#fff;border:1px solid var(--line-soft);padding:1px 6px;border-radius:4px;">${esc(sym)}</span><span style="color:var(--ink-2);">${esc(desc)}</span></div>`
    ).join('');
    return `<article class="eq-card" id="fcard-${escAttr(f.id)}">
      <div>
        <div style="display:flex;justify-content:space-between;align-items:center;gap:8px;margin-bottom:6px;">
          <span class="pill pill-info mono">${esc(f.id)} &middot; ${esc(f.cat)}</span>
          ${f.cite ? `<a href="${escAttr(f.cite[1])}" target="_blank" rel="noopener" style="font-size:0.72rem;">${esc(f.cite[0])} &nearr;</a>` : ''}
        </div>
        <h3 style="margin:0 0 8px;font-size:0.95rem;font-weight:650;">${esc(f.title)}</h3>
        <div class="eq-math-box katex-display" data-latex="${escAttr(f.latex)}">${esc(f.latex)}</div>
        <p style="margin:9px 0;font-size:0.78rem;color:var(--ink-2);line-height:1.52;">${esc(f.desc)}</p>
      </div>
      <div class="eq-vars">${varsHtml}</div>
    </article>`;
  }).join('');

  if (window.katex) {
    grid.querySelectorAll('.katex-display').forEach(el => {
      try { window.katex.render(el.getAttribute('data-latex'), el, { displayMode: true, throwOnError: false }); } catch (e) {}
    });
    grid.querySelectorAll('.katex-inline').forEach(el => {
      try { window.katex.render(el.getAttribute('data-latex'), el, { displayMode: false, throwOnError: false }); } catch (e) {}
    });
  }
  formulasRendered = true;
}

/* Safe Client-Side Read-Only SQL SELECT Parser over Bundled Atlas Tables */
let lastSqlCols = [];
let lastSqlRows = [];

function getSqlVirtualTable(name) {
  const t = name.toLowerCase();
  if (t === 'genes' || t === 'v_gene_summary' || t === 'target_scorecard') return GENES;
  if (t === 'samples' || t === 'atlas_samples' || t === 'v_sample_summary') return (D.atlas && D.atlas.samples) || [];
  if (t === 'atlas_gene_clusters') return (D.atlas && D.atlas.gene_clusters) || [];
  if (t === 'studies' || t === 'study_methodology' || t === 'study_design') return (D.atlas && D.atlas.studies_meth) || [];
  if (t === 'genomic_islands') return (D.atlas && D.atlas.islands) || [];
  if (t === 'in_host_program' || t === 'v_in_host_program') return (D.atlas && D.atlas.in_host_top) || [];
  if (t === 'schrodinger_mmgbsa_selectivity') return (D.selectivity && D.selectivity.mmgbsa) || [];
  if (t === 'schrodinger_sitemap') return (D.selectivity && D.selectivity.sitemap_all) || [];
  if (t === 'experimental_pdb_structures') return (D.selectivity && D.selectivity.pdb_all) || [];
  if (t === 'qsar_model_benchmarks') return (D.qsar && D.qsar.benchmarks) || [];
  if (t === 'sali_activity_cliffs') return (D.qsar && D.qsar.sali_cliffs) || [];
  if (t === 'mmpa_matched_pairs') return (D.qsar && D.qsar.mmpa_pairs) || [];
  if (t === 'chembl_bioactivities') return (D.qsar && D.qsar.chembl_bio) || [];
  if (t === 'medchem_descriptors') return (D.clinical && D.clinical.medchem) || [];
  if (t === 'schrodinger_admet') return (D.clinical && D.clinical.qikprop) || [];
  if (t === 'clinical_trials') return (D.clinical && D.clinical.trials) || [];
  if (t === 'host_directed_targets') return (D.host && D.host.hdt_targets) || [];
  if (t === 'host_reactome_pathways') return (D.host && D.host.reactome) || [];
  if (t === 'curated_literature') return (D.host && D.host.literature) || [];
  if (t === 'amr_host_profile') return (D.amr && D.amr.profile) || [];
  if (t === 'resistance_mutations') return (D.amr && D.amr.resistance_mutations) || [];
  if (t === 'variant_annotations') return ALL_VARIANTS;
  if (t === '_tables') return (D.index && D.index.tables) || [];
  return null;
}

function evalSimpleSqlCond(row, condStr) {
  const parts = condStr.split(/\s+AND\s+/i);
  for (const part of parts) {
    const p = part.trim();
    if (!p) continue;
    let m = p.match(/^([A-Za-z0-9_]+)\s+IS\s+NOT\s+NULL$/i);
    if (m) { if (row[m[1]] === null || row[m[1]] === undefined || row[m[1]] === '') return false; continue; }
    m = p.match(/^([A-Za-z0-9_]+)\s+LIKE\s+'([^']*)'$/i);
    if (m) {
      const needle = m[2].replace(/%/g, '').toLowerCase();
      if (!String(row[m[1]] ?? '').toLowerCase().includes(needle)) return false;
      continue;
    }
    m = p.match(/^([A-Za-z0-9_]+)\s*(>=|<=|!=|<>|=|>|<)\s*(.+)$/);
    if (!m) continue;
    const col = m[1], op = m[2];
    let rhsRaw = m[3].trim();
    const isStr = (rhsRaw.startsWith("'") && rhsRaw.endsWith("'")) || (rhsRaw.startsWith('"') && rhsRaw.endsWith('"'));
    const rhs = isStr ? rhsRaw.slice(1, -1) : parseFloat(rhsRaw);
    const lhs = row[col];
    if (lhs === null || lhs === undefined) return false;
    const a = isStr ? String(lhs) : Number(lhs);
    if (op === '=' && a != rhs) return false;
    if ((op === '!=' || op === '<>') && a == rhs) return false;
    if (op === '>' && !(a > rhs)) return false;
    if (op === '<' && !(a < rhs)) return false;
    if (op === '>=' && !(a >= rhs)) return false;
    if (op === '<=' && !(a <= rhs)) return false;
  }
  return true;
}

function runClientSqlQuery() {
  const raw = (document.getElementById('sql-query-box').value || '').trim().replace(/;+\s*$/, '');
  const statusEl = document.getElementById('sql-status-msg');
  const wrap = document.getElementById('sql-result-wrap');
  const rx = /^SELECT\s+(.+?)\s+FROM\s+([A-Za-z0-9_]+)(?:\s+WHERE\s+(.+?))?(?:\s+ORDER\s+BY\s+([A-Za-z0-9_]+)(?:\s+(ASC|DESC))?)?(?:\s+LIMIT\s+(\d+))?$/i;
  const m = raw.match(rx);
  if (!m) {
    statusEl.innerHTML = '<span style="color:var(--crimson);">Syntax: <code>SELECT col1, col2 | * FROM table [WHERE col op val AND ...] [ORDER BY col ASC|DESC] [LIMIT n]</code></span>';
    return;
  }
  const [, selPart, tblName, wherePart, orderCol, orderDir, limStr] = m;
  const src = getSqlVirtualTable(tblName);
  if (!src) {
    statusEl.innerHTML = `<span style="color:var(--crimson);">Table <code>${esc(tblName)}</code> is not bundled in client memory (download <code>bps_transcriptome.db</code> for arbitrary 86-table joins, or query <code>genes</code>, <code>samples</code>, <code>studies</code>, <code>schrodinger_mmgbsa_selectivity</code>, <code>qsar_model_benchmarks</code>, <code>sali_activity_cliffs</code>, <code>medchem_descriptors</code>, <code>clinical_trials</code>, <code>host_directed_targets</code>, <code>resistance_mutations</code>, <code>variant_annotations</code>, <code>_tables</code>).</span>`;
    return;
  }
  let rows = wherePart ? src.filter(r => evalSimpleSqlCond(r, wherePart)) : [...src];
  if (orderCol) {
    const desc = (orderDir || 'ASC').toUpperCase() === 'DESC';
    rows.sort((a, b) => {
      const va = a[orderCol], vb = b[orderCol];
      if (va === null || va === undefined) return 1;
      if (vb === null || vb === undefined) return -1;
      if (typeof va === 'number' && typeof vb === 'number') return desc ? (vb - va) : (va - vb);
      return desc ? String(vb).localeCompare(String(va)) : String(va).localeCompare(String(vb));
    });
  }
  const lim = limStr ? Math.min(500, parseInt(limStr, 10)) : 100;
  const totalMatched = rows.length;
  rows = rows.slice(0, lim);

  const cols = selPart.trim() === '*'
    ? (rows[0] ? Object.keys(rows[0]).filter(k => !k.startsWith('_')) : [])
    : selPart.split(',').map(c => c.trim());

  lastSqlCols = cols;
  lastSqlRows = rows;
  statusEl.innerHTML = `<span style="color:var(--emerald);font-weight:600;">Returned ${rows.length} row(s)</span> (${totalMatched.toLocaleString()} total matched in <code>${esc(tblName)}</code>)`;
  wrap.innerHTML = `<table>
    <thead><tr>${cols.map(c => `<th>${esc(c)}</th>`).join('')}</tr></thead>
    <tbody>${rows.map(r => `<tr>${cols.map(c => `<td class="${typeof r[c] === 'number' ? 'mono' : ''}">${esc(r[c])}</td>`).join('')}</tr>`).join('')}</tbody>
  </table>`;
}

function exportSqlResultCSV() {
  if (!lastSqlRows.length || !lastSqlCols.length) return;
  downloadBlob(rowsToCSV(lastSqlCols, lastSqlRows), 'bps_sql_console_result.csv');
}

function renderApiAndTables() {
  const eps = [
    ['api/v1/index.json', 'Release v1.4.0 metadata, denominators & all 86 SQLite table schemas'],
    ['api/v1/genes_compact.json', 'Columnar catalogue of all 6,425 K96243 loci + Target Scorecard & TraDIS essentiality'],
    ['api/v1/genes/BPS_RS26365.json', 'Per-gene static REST endpoint (all 6,425 genes supported: api/v1/genes/{BPS_RS*}.json)'],
    ['api/v1/atlas_umap.json', '212 Sample UMAP/PCA + 6 adaptive axes + 18 BioProjects + 3,000 Gene UMAP (12 clusters)'],
    ['api/v1/de_contrasts.json', 'All 6 DESeq2 contrasts across 6,375 quantified genes (38,250 records)'],
    ['api/v1/enrichment_gsea.json', '2,904 GSEA results with leading-edge genes + 714 ssGSEA scores + module ORA'],
    ['api/v1/networks_operons.json', 'Co-expression backbone, TF regulatory edges, 2,052 STRING PPIs & 145 genomic islands'],
    ['api/v1/amr_variants.json', '108 AMR-host dual-role profiles, 18 PubMed resistance mutations & 2,558 coding variants'],
    ['api/v1/selectivity_mmgbsa.json', '115 Prime MM-GBSA & human ATP5F1B evaluations + 18 SiteMap pockets + 333 PDBs'],
    ['api/v1/qsar_sali.json', '40 QSAR benchmarks, Tukey tiers, 732 predictions, 673 SALI cliffs & 262 MMPA pairs'],
    ['api/v1/clinical_drugs.json', '13 ClinicalTrials.gov studies, 29 RDKit CNS MPO / eNTRY profiles, QikProp & FDA/ChEMBL'],
    ['api/v1/host_hdt_lit.json', 'Dual-RNA-seq mouse host transcripts, 32 Open Targets HDTs, 60 Reactome & 90 papers'],
    ['api/v1/BPS_Transcriptome_Atlas_gene_sets.gmt', 'Standard GMT library for GSEA, Enrichr & offline ORA'],
  ];
  document.getElementById('api-endpoints-tbody').innerHTML = eps.map(([u, d]) =>
    `<tr><td class="mono"><a href="${escAttr(u)}" target="_blank" rel="noopener">${esc(u)}</a></td><td>${esc(d)}</td></tr>`
  ).join('');

  const q = (document.getElementById('schema-q').value || '').trim().toLowerCase();
  const tbls = ((D.index && D.index.tables) || []).filter(t => !q || `${t.table_name} ${t.description||''}`.toLowerCase().includes(q));
  document.getElementById('schema-reg-tbody').innerHTML = tbls.map(t => `<tr>
    <td class="mono"><strong>${esc(t.table_name)}</strong></td>
    <td class="mono" data-sort="${t.n_rows}">${(t.n_rows || 0).toLocaleString()}</td>
    <td class="mono" data-sort="${t.n_cols}">${t.n_cols}</td>
    <td style="font-size:0.75rem;">${esc(t.description)}</td>
  </tr>`).join('');
}

/* ============================================================================
   GLOBAL KEYBOARD SHORTCUTS, URL HASH ROUTER & BOOTSTRAP
   ============================================================================ */
function handleHashRoute() {
  const h = window.location.hash || '';
  if (h.startsWith('#gene=')) {
    const gKey = decodeURIComponent(h.slice(6));
    switchTab('tab-explorer', document.getElementById('btn-tab-explorer'), true);
    selectGene(gKey);
  } else if (h.startsWith('#target=')) {
    const gKey = decodeURIComponent(h.slice(8));
    switchTab('tab-explorer', document.getElementById('btn-tab-explorer'), true);
    selectGene(gKey);
  } else if (h.startsWith('#drug=')) {
    openDrugFromSearch(decodeURIComponent(h.slice(6)));
  } else if (h.startsWith('#tab=')) {
    const tid = 'tab-' + decodeURIComponent(h.slice(5));
    if (document.getElementById(tid)) switchTab(tid, document.getElementById('btn-' + tid), true);
  }
}

function initPortal() {
  const m = (D.index && D.index.meta) ? D.index.meta : {};
  if (m.samples) document.getElementById('kpi-n-samples').textContent = m.samples.toLocaleString();
  if (m.genes) document.getElementById('kpi-n-genes').textContent = m.genes.toLocaleString();
  if (m.experimental_essential_genes) document.getElementById('kpi-n-ess').textContent = m.experimental_essential_genes.toLocaleString();
  if (m.mmgbsa_evaluations) document.getElementById('kpi-n-mmgbsa').textContent = m.mmgbsa_evaluations.toLocaleString();
  if (m.qsar_compounds) document.getElementById('kpi-n-qsar').textContent = m.qsar_compounds.toLocaleString();
  if (m.pdb_structures) document.getElementById('kpi-n-pdb').textContent = m.pdb_structures.toLocaleString();
  if (m.clinical_trials) document.getElementById('kpi-n-trials').textContent = m.clinical_trials.toLocaleString();

  initTermPopovers();
  renderQuickGenePicker();
  selectGene(currentGene ? currentGene.Gene : 'BPS_RS26365', 'CB-5083');
  handleHashRoute();

  document.addEventListener('click', e => {
    if (!e.target.closest('.search-shell')) {
      const menu = document.getElementById('suggest-menu');
      if (menu) menu.classList.remove('open');
    }
  });

  document.addEventListener('keydown', e => {
    const tag = (e.target && e.target.tagName) ? e.target.tagName.toUpperCase() : '';
    const inInput = tag === 'INPUT' || tag === 'TEXTAREA' || tag === 'SELECT';
    if ((e.metaKey || e.ctrlKey) && e.key.toLowerCase() === 'k') {
      e.preventDefault();
      document.getElementById('global-search').focus();
    } else if (e.key === '/' && !inInput) {
      e.preventDefault();
      document.getElementById('global-search').focus();
    } else if (e.key === 'Escape') {
      closePlotLightbox();
      closeGuideDrawer();
      hidePlotTip();
    } else if (!inInput && activeTabId === 'tab-explorer') {
      if (e.key === 'ArrowLeft') stepGeneOrder(-1);
      else if (e.key === 'ArrowRight') stepGeneOrder(1);
    }
  });

  window.addEventListener('hashchange', handleHashRoute);
}

window.addEventListener('DOMContentLoaded', initPortal);
"""
