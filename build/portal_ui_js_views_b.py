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

function onNetworkScopeChange() {
  onNetworkLayerChange();
}

function selectNetworkModule(modId) {
  const scopeEl = document.getElementById('net-scope-sel');
  if (scopeEl) scopeEl.value = 'module';
  onNetworkLayerChange(modId);
}

function onNetworkLayerChange(prefValue = '') {
  const sel = document.getElementById('net-focal-sel');
  const scopeEl = document.getElementById('net-scope-sel');
  const scope = scopeEl ? scopeEl.value : 'ego';
  const edges = getEdgesForActiveLayer();
  const deg = new Map();
  edges.forEach(e => {
    deg.set(e.a, (deg.get(e.a) || 0) + 1);
    deg.set(e.b, (deg.get(e.b) || 0) + 1);
  });

  if (scope === 'module') {
    const msum = (OM.networks && OM.networks.module_summary) ? OM.networks.module_summary : [];
    sel.innerHTML = msum.map(m =>
      `<option value="${escAttr(m.Module)}">${esc(m.Module)} (${m.n_genes}) · ${esc(smartTrunc(m.label || '', 24))}</option>`
    ).join('');
    const want = prefValue || (currentGene && currentGene.Module ? currentGene.Module : (msum[0] ? msum[0].Module : ''));
    if (want && Array.from(sel.options).some(o => o.value === want)) sel.value = want;
    renderNetworkGraph();
    return;
  }

  const hubs = Array.from(deg.entries()).sort((x, y) => y[1] - x[1]).slice(0, 160);
  const curFocal = prefValue || (currentGene && deg.has(currentGene.Gene) ? currentGene.Gene : (hubs[0] ? hubs[0][0] : ''));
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
  const scopeEl = document.getElementById('net-scope-sel');
  const scope = scopeEl ? scopeEl.value : 'ego';
  const focal = sel.value;
  const maxN = parseInt(document.getElementById('net-max-nodes').value || '40', 10);
  const allEdges = getEdgesForActiveLayer();

  const nodeSet = new Set();
  let centerNodeId = focal;

  if (scope === 'module') {
    const modGenes = new Set(GENES.filter(g => g.Module === focal).map(g => g.Gene));
    const modDeg = new Map();
    allEdges.forEach(e => {
      if (modGenes.has(e.a) && modGenes.has(e.b)) {
        modDeg.set(e.a, (modDeg.get(e.a) || 0) + 1);
        modDeg.set(e.b, (modDeg.get(e.b) || 0) + 1);
      }
    });
    const rankedMod = Array.from(modGenes).sort((a, b) => (modDeg.get(b) || 0) - (modDeg.get(a) || 0) || ((GENE_MAP.get(b)?.Target_Priority || 0) - (GENE_MAP.get(a)?.Target_Priority || 0)));
    rankedMod.slice(0, maxN).forEach(gid => nodeSet.add(gid));
    centerNodeId = rankedMod[0] || '';
  } else {
    nodeSet.add(focal);
    const incident = allEdges
      .filter(e => e.a === focal || e.b === focal)
      .sort((x, y) => Math.abs(y.w) - Math.abs(x.w));
    incident.forEach(e => {
      if (nodeSet.size < maxN) { nodeSet.add(e.a); nodeSet.add(e.b); }
    });
    if (nodeSet.size < Math.min(18, maxN)) {
      const hop2 = allEdges.filter(e => nodeSet.has(e.a) || nodeSet.has(e.b)).sort((x, y) => Math.abs(y.w) - Math.abs(x.w));
      hop2.forEach(e => { if (nodeSet.size < maxN) { nodeSet.add(e.a); nodeSet.add(e.b); } });
    }
  }

  let subEdges = allEdges
    .filter(e => nodeSet.has(e.a) && nodeSet.has(e.b))
    .sort((x, y) => Math.abs(y.w) - Math.abs(x.w))
    .slice(0, 180);

  // If module has sparse edges in the active layer (e.g. STRING), supplement with co-expression edges inside module
  if (scope === 'module' && subEdges.length < 6 && OM.networks && OM.networks.coexpr_edges) {
    const extra = OM.networks.coexpr_edges
      .filter(e => nodeSet.has(e[0]) && nodeSet.has(e[1]))
      .map(e => ({ a: e[0], b: e[1], w: e[2], coexpr: 1, operon: 0, directed: false }))
      .slice(0, 140);
    if (extra.length > subEdges.length) subEdges = extra;
  }

  const degMap = new Map();
  subEdges.forEach(e => {
    degMap.set(e.a, (degMap.get(e.a) || 0) + 1);
    degMap.set(e.b, (degMap.get(e.b) || 0) + 1);
  });

  const W = 700, H = 480;
  const ids = Array.from(nodeSet);
  netNodes = ids.map((id, i) => {
    const g = GENE_MAP.get(String(id).toUpperCase()) || { Gene: id, Symbol: id };
    const isCenter = id === centerNodeId;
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

  stabilizeForceLayout(W, H, 145);
  drawNetworkCanvas();

  const scopeDesc = scope === 'module'
    ? `in community <code>${esc(focal)}</code> (hub: <code>${esc(centerNodeId)}</code>)`
    : `centered on <code>${esc(focal)}</code>`;
  document.getElementById('net-graph-summary').innerHTML = `
    <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:6px;">
      <span><strong>${netNodes.length} loci &middot; ${netEdges.length} edges</strong> ${scopeDesc} &middot; Drag nodes to inspect; double-click node for 3D Explorer</span>
    </div>
    <div class="plot-legend" style="margin-top:6px;">
      <span class="leg-item"><span class="leg-dot" style="background:#c5221f;"></span>Focal / Primary Hub</span>
      <span class="leg-item"><span class="leg-dot" style="background:#d97706;"></span>Top Tier (&gt;65)</span>
      <span class="leg-item"><span class="leg-dot" style="background:#00709b;"></span>Strong Tier (45–65)</span>
      <span class="leg-item"><span class="leg-dot" style="background:#137333;"></span>TraDIS Essential</span>
      <span class="leg-item"><span class="leg-line" style="border-top:2.2px solid #137333;"></span>Operon + Co-Expr</span>
      <span class="leg-item"><span class="leg-line" style="border-top:2px solid #00709b;"></span>Shared Operon</span>
      <span class="leg-item"><span class="leg-line" style="border-top:1.6px solid #c5221f;"></span>Negative Corr.</span>
    </div>`;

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
  document.getElementById('mod-summary-tbody').innerHTML = msum.map(m => `<tr class="clickable" onclick="selectNetworkModule('${escAttr(m.Module)}')" title="Click to load ${escAttr(m.Module)} internal co-expression subnetwork">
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

/* 145 Genomic Islands Karyotype & 4-Species Orthology */
function renderIslandsAndSpecies() {
  const islands = (D.atlas && D.atlas.islands) ? D.atlas.islands : [];
  if (!islands.length) return;
  const W = 980, H = 204;
  const chr1Len = 4074542, chr2Len = 3173005;
  const x0 = 118, span1 = 824, span2 = Math.round((chr2Len / chr1Len) * span1);
  const nPai = islands.filter(r => r.pathogenicity_island).length;

  // Megabase ruler ticks (0.0, 0.5, ..., 4.0 Mb)
  let ticks1 = '', ticks2 = '';
  for (let mb = 0; mb <= 4.0; mb += 0.5) {
    const bp = mb * 1e6;
    if (bp <= chr1Len) {
      const tx = x0 + (bp / chr1Len) * span1;
      ticks1 += `<line x1="${tx.toFixed(1)}" y1="22" x2="${tx.toFixed(1)}" y2="27" stroke="#94a3b8" stroke-width="1"/>` +
        `<text x="${tx.toFixed(1)}" y="19" text-anchor="middle" font-size="9" font-family="monospace" fill="#64748b">${mb.toFixed(1)} Mb</text>`;
    }
    if (bp <= chr2Len) {
      const tx2 = x0 + (bp / chr2Len) * span2;
      ticks2 += `<line x1="${tx2.toFixed(1)}" y1="114" x2="${tx2.toFixed(1)}" y2="119" stroke="#94a3b8" stroke-width="1"/>` +
        `<text x="${tx2.toFixed(1)}" y="130" text-anchor="middle" font-size="9" font-family="monospace" fill="#64748b">${mb.toFixed(1)} Mb</text>`;
    }
  }

  const drawIsl = (r) => {
    const isC2 = fmtChr(r.Chr).includes('2');
    const y = isC2 ? 86 : 32;
    const maxBp = isC2 ? chr2Len : chr1Len;
    const sp = isC2 ? span2 : span1;
    const sx = x0 + ((r.Start || 0) / maxBp) * sp;
    const w = Math.max(3.5, (((r.End || r.Start) - (r.Start || 0)) / maxBp) * sp);
    const col = r.pathogenicity_island ? '#c5221f' : '#00709b';
    const firstGene = (r.members || '').split(/[;, ]+/)[0] || '';
    return `<rect x="${sx.toFixed(1)}" y="${y}" width="${w.toFixed(1)}" height="22" rx="3" fill="${col}" fill-opacity="0.88" stroke="#ffffff" stroke-width="0.5" style="cursor:pointer;"
      onclick="${firstGene ? `jumpToGene('${escAttr(firstGene)}')` : ''}"
      onmousemove="showPlotTip(event,'Island ${escAttr(r.Island_ID)} (${escAttr(fmtChr(r.Chr))})',['${(r.Start||0).toLocaleString()}–${(r.End||0).toLocaleString()} bp · ${r.n_genes} genes · Mean GC ${num(r.mean_GC,1)}%','${r.pathogenicity_island ? 'Candidate Pathogenicity Island ('+r.n_virulence+' VFDB virulence loci)' : 'Horizontally acquired genomic island (absent in B. thailandensis)'}'])"
      onmouseleave="hidePlotTip()"/>`;
  };

  // Compute 4-species comparative conservation summary across all 6,425 K96243 loci
  const totG = GENES.length || 6425;
  let nBm = 0, nBt = 0, nPath = 0, nBroad = 0;
  const btIdents = [];
  for (let i = 0; i < GENES.length; i++) {
    const g = GENES[i];
    if (g.In_Bmallei === 1) nBm++;
    if (g.Bthai_ortholog === 1) {
      nBt++;
      if (g.Bthai_pident) btIdents.push(g.Bthai_pident);
    }
    if (g.Pathogenicity_candidate === 1) nPath++;
    if (g.Broad_Spectrum === 1) nBroad++;
  }
  btIdents.sort((a, b) => a - b);
  const medBtId = btIdents.length ? quantileSorted(btIdents, 0.5).toFixed(1) : '—';

  const consItems = [
    { lbl: 'B. mallei ATCC 23344 Orthologs', cnt: nBm, col: '#00709b' },
    { lbl: `B. thailandensis E264 RBH (med ${medBtId}% id)`, cnt: nBt, col: '#0d9488' },
    { lbl: 'Pathogenicity Candidates (Bm+ / Bt−)', cnt: nPath, col: '#c5221f' },
    { lbl: 'Broad-Spectrum Conserved (≥3/4 spp.)', cnt: nBroad, col: '#7c3aed' },
  ];
  const consCards = consItems.map((it, idx) => {
    const bx = 12 + idx * 240;
    const pct = ((it.cnt / totG) * 100).toFixed(1);
    const barW = Math.max(4, Math.round((it.cnt / totG) * 212));
    return `<g>
      <rect x="${bx}" y="148" width="228" height="46" rx="6" fill="#f8fafc" stroke="#e2e8f0"/>
      <text x="${bx + 10}" y="164" font-size="9.6" font-weight="600" fill="#475569">${esc(it.lbl)}</text>
      <text x="${bx + 10}" y="178" font-size="10.5" font-weight="700" font-family="monospace" fill="#0f172a">${it.cnt.toLocaleString()} / ${totG.toLocaleString()} (${pct}%)</text>
      <rect x="${bx + 10}" y="183" width="208" height="5" rx="2.5" fill="#e2e8f0"/>
      <rect x="${bx + 10}" y="183" width="${barW}" height="5" rx="2.5" fill="${it.col}"/>
    </g>`;
  }).join('');

  document.getElementById('islands-karyotype-wrap').innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
    <text x="12" y="45" font-size="11.5" font-weight="700" fill="#202124">Chr 1 (4.07 Mb)</text>
    <text x="12" y="58" font-size="9.5" fill="#64748b">NC_006350.1</text>
    ${ticks1}
    <rect x="${x0}" y="38" width="${span1}" height="10" rx="5" fill="#e2e8f0"/>
    <text x="12" y="99" font-size="11.5" font-weight="700" fill="#202124">Chr 2 (3.17 Mb)</text>
    <text x="12" y="112" font-size="9.5" fill="#64748b">NC_006351.1</text>
    <rect x="${x0}" y="92" width="${span2}" height="10" rx="5" fill="#e2e8f0"/>
    ${ticks2}
    ${islands.map(drawIsl).join('')}
    ${consCards}
  </svg>
  <div class="plot-legend">
    <span class="leg-item"><span class="leg-box" style="background:#c5221f;"></span>Candidate Pathogenicity Island (${nPai} islands: VFDB Virulence + Absent in <i>B. thailandensis</i>)</span>
    <span class="leg-item"><span class="leg-box" style="background:#00709b;"></span>Horizontally Acquired Genomic Island (${islands.length - nPai} islands)</span>
    <span class="meta-note" style="margin-left:auto;">Click any chromosomal island block to inspect its lead K96243 locus</span>
  </div>`;
  attachSvgHud('islands-karyotype-wrap', 'BPS_145_Genomic_Islands_Karyotype', 'K96243 Genomic Islands & 4-Species Conservation');
  renderIslandsTable();
}

function renderIslandsTable() {
  const islands = (D.atlas && D.atlas.islands) ? D.atlas.islands : [];
  const cf = document.getElementById('isl-chr-filter').value;
  const q = (document.getElementById('isl-search').value || '').trim().toLowerCase();
  const filt = islands.filter(r => {
    if (cf === 'PAI' && !r.pathogenicity_island) return false;
    if (cf === '1' && fmtChr(r.Chr).includes('2')) return false;
    if (cf === '2' && !fmtChr(r.Chr).includes('2')) return false;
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

  // Top 14 AMR genes condition expression SVG heatmap with numeric log2(TPM+1) values + colorbar + abx_samples banner
  const topAmr = prof.slice(0, 14);
  const conds = OM.cond_names || ['Mouse_Infection','Human_Associated','Biofilm','Stress_Response','Mutant_Study','Pure_Bacterial'];
  const condShort = {
    Mouse_Infection: 'Mouse Inf.',
    Human_Associated: 'Human Ser.',
    Biofilm: 'Biofilm',
    Stress_Response: 'Stress',
    Mutant_Study: 'Mutant',
    Pure_Bacterial: 'Pure Cult.'
  };
  if (topAmr.length && OM.expr_by_gene) {
    const cW = 64, cH = 22, lW = 132, tH = 36, rW = 62;
    const W = lW + conds.length * cW + rW + 10;
    const H = tH + topAmr.length * cH + 40;
    const hdr = conds.map((c, j) =>
      `<text x="${lW + j * cW + (cW - 2) / 2}" y="26" text-anchor="middle" font-size="9.5" font-weight="600" fill="#202124">${esc(condShort[c] || c)}</text>`
    ).join('') + `<text x="${lW + conds.length * cW + rW / 2}" y="26" text-anchor="middle" font-size="9.5" font-weight="700" fill="#475569">Host FC</text>`;

    const rows = topAmr.map((r, i) => {
      const y = tH + i * cH;
      const arr = OM.expr_by_gene[r.Gene] || [0,0,0,0,0,0];
      const cells = conds.map((c, j) => {
        const rawTpm = arr[j] || 0;
        const lv = Math.log2(rawTpm + 1);
        const frac = Math.min(1, lv / 10);
        const bg = `rgb(${Math.round(245 - 222 * frac)},${Math.round(249 - 142 * frac)},${Math.round(252 - 108 * frac)})`;
        const txtCol = frac > 0.54 ? '#ffffff' : '#1e293b';
        return `<g style="cursor:pointer;" onclick="jumpToGene('${escAttr(r.Gene)}')" onmousemove="showPlotTip(event,'${escAttr(r.Symbol || r.Gene)} · ${escAttr(COND_LABELS[c] || c)}',['Mean expression: ${rawTpm.toFixed(1)} TPM · log₂(TPM+1) = ${lv.toFixed(2)}','Host log₂FC: ${num(r.host_lfc,2)}${r.dual_role==1 ? ' (Dual-Role AMR + Host)' : ''}'])" onmouseleave="hidePlotTip()">
          <rect x="${lW + j * cW}" y="${y}" width="${cW - 2}" height="${cH - 2}" rx="3" fill="${bg}" stroke="#ffffff" stroke-width="0.6"/>
          <text x="${lW + j * cW + (cW - 2) / 2}" y="${y + 13.5}" text-anchor="middle" font-size="9" font-family="monospace" fill="${txtCol}">${lv.toFixed(1)}</text>
        </g>`;
      }).join('');
      const hlfc = r.host_lfc;
      const hlfcCol = (hlfc || 0) > 1 ? '#c5221f' : ((hlfc || 0) < -0.5 ? '#00709b' : '#475569');
      const hlfcTxt = (hlfc !== null && hlfc !== undefined) ? `${hlfc >= 0 ? '+' : ''}${Number(hlfc).toFixed(2)}` : '—';
      return `<text x="${lW - 7}" y="${y + 14}" text-anchor="end" font-size="10" font-weight="600" fill="#00709b" style="cursor:pointer;" onclick="jumpToGene('${escAttr(r.Gene)}')">${esc((r.Symbol || r.amrfinder_symbol || r.Gene).slice(0, 17))}</text>${cells}<text x="${lW + conds.length * cW + rW / 2}" y="${y + 14}" text-anchor="middle" font-size="9.5" font-weight="700" font-family="monospace" fill="${hlfcCol}">${hlfcTxt}</text>`;
    }).join('');

    const cbY = tH + topAmr.length * cH + 11;
    const cb = buildSvgColorbar('amrTpmGrad', lW + 95, cbY, 190, 9, [
      [0, 'rgb(245,249,252)'], [50, 'rgb(134,178,198)'], [100, 'rgb(23,107,144)']
    ], '0.0', '5.0', '≥10.0', 'log₂(TPM + 1)');

    const abxRuns = amr.abx_samples || [];
    const abxSummary = abxRuns.length
      ? (() => {
          const byAbx = new Map();
          abxRuns.forEach(s => {
            const k = `${s.Antibiotic} (${s.study_accession})`;
            byAbx.set(k, (byAbx.get(k) || 0) + 1);
          });
          const badges = Array.from(byAbx.entries()).map(([k, cnt]) => `<span class="pill pill-info">${esc(k)}: ${cnt} runs</span>`).join(' ');
          return `<div class="table-guide" style="margin-top:6px;"><strong>Antibiotic-Challenged RNA-seq Runs (${abxRuns.length}):</strong> ${badges}</div>`;
        })()
      : '';

    document.getElementById('amr-heatmap-wrap').innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">${hdr}${rows}${cb}</svg>${abxSummary}`;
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

let activeMmgbsaKey = '';

function selectMmgbsaDecomp(targetSym, cmpdName) {
  activeMmgbsaKey = `${targetSym}::${cmpdName}`;
  renderSelectivityView();
}

function renderMmgbsaEnergyDecomp(rec) {
  const wrap = document.getElementById('mmgbsa-energy-decomp-wrap');
  if (!wrap) return;
  if (!rec) { wrap.innerHTML = ''; return; }
  const terms = [
    { lbl: 'Coulomb Electrostatic', val: rec.MMGBSA_Coulomb ?? 0, hint: 'Gas-phase OPLS4 electrostatic interaction' },
    { lbl: 'van der Waals (vdW)', val: rec.MMGBSA_vdW ?? 0, hint: 'Non-polar dispersion & steric packing' },
    { lbl: 'Lipophilic (Lipo)', val: rec.MMGBSA_Lipo ?? 0, hint: 'Hydrophobic cavity enclosure reward' },
    { lbl: 'GB Polar Solvation', val: rec.MMGBSA_Solv_GB ?? 0, hint: 'VSGB 2.1 desolvation penalty / polar screen' },
    { lbl: 'Ligand Strain', val: rec.Lig_Strain_kcal_mol ?? 0, hint: 'Bound vs free conformer internal penalty' },
  ];
  const vals = terms.map(t => Number(t.val) || 0);
  const minE = Math.min(-45, Math.floor((Math.min(...vals) - 6) / 10) * 10);
  const maxE = Math.max(25, Math.ceil((Math.max(...vals) + 8) / 10) * 10);

  const W = 620, H = 196, padL = 136, padR = 46, padT = 32, padB = 36;
  const pw = W - padL - padR, ph = H - padT - padB;
  const ax = buildSvgAxes({
    padL, padT, pw, ph,
    xMin: minE, xMax: maxE, yMin: 0, yMax: terms.length,
    yTicks: [],
    xLabel: 'Prime MM-GBSA Energy Component (kcal/mol; negative = favorable binding)'
  });
  const xZero = ax.sx(0);
  const rowH = ph / terms.length;

  const bars = terms.map((t, i) => {
    const v = Number(t.val) || 0;
    const cy = padT + (i + 0.5) * rowH;
    const xVal = ax.sx(v);
    const bx = Math.min(xZero, xVal);
    const bw = Math.max(2, Math.abs(xVal - xZero));
    const col = v <= 0 ? (t.lbl.includes('Lipo') ? '#0d9488' : '#00709b') : (t.lbl.includes('Strain') ? '#c5221f' : '#d97706');
    const lblX = v < 0 ? Math.max(padL + 4, bx - 5) : Math.min(W - 4, bx + bw + 5);
    const anchor = v < 0 ? 'end' : 'start';
    return `<g onmousemove="showPlotTip(event,'${escAttr(rec.Target_Symbol)} + ${escAttr(rec.Compound)} · ${escAttr(t.lbl)}',['${v>=0?'+':''}${v.toFixed(2)} kcal/mol','${escAttr(t.hint)}'])" onmouseleave="hidePlotTip()">
      <text x="${padL - 8}" y="${(cy + 3.5).toFixed(1)}" text-anchor="end" font-size="9.8" font-weight="600" fill="#202124">${esc(t.lbl)}</text>
      <rect x="${bx.toFixed(1)}" y="${(cy - 6.5).toFixed(1)}" width="${bw.toFixed(1)}" height="13" rx="2.5" fill="${col}" fill-opacity="0.88"/>
      <text x="${lblX.toFixed(1)}" y="${(cy + 3.3).toFixed(1)}" text-anchor="${anchor}" font-size="9.2" font-family="monospace" font-weight="600" fill="#1e293b">${v >= 0 ? '+' : ''}${v.toFixed(1)}</text>
    </g>`;
  }).join('');

  const ddg = rec.ddG_Selectivity_vs_ATP5F1B;
  const ddgStr = (ddg !== null && ddg !== undefined) ? ` · ΔΔG_sel = ${ddg >= 0 ? '+' : ''}${num(ddg, 2)} kcal/mol` : '';

  wrap.innerHTML = `<div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:6px;margin-bottom:4px;">
      <span style="font-size:0.79rem;font-weight:700;color:var(--ink);">5-Term Prime MM-GBSA Energy Decomposition: <code>${esc(rec.Target_Symbol)} + ${esc(rec.Compound)}</code> <span class="meta-note">(ΔG_bind = ${num(rec.MMGBSA_dG_Bind_kcal_mol, 2)} kcal/mol${esc(ddgStr)})</span></span>
      <button class="btn-subtle" style="height:23px;padding:0 8px;font-size:0.72rem;" onclick="openDockedPose3D('${escAttr(rec.Target_Symbol)}','${escAttr(rec.Compound)}')">Inspect 3D Pose &rarr;</button>
    </div>
    <svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
      ${ax.bg}
      <line x1="${xZero.toFixed(1)}" y1="${padT}" x2="${xZero.toFixed(1)}" y2="${padT + ph}" stroke="#475569" stroke-width="1.2"/>
      ${bars}
      ${ax.frame}
      <text x="${padL + 6}" y="18" font-size="9.5" fill="#5f6368">Glide SP = ${num(rec.Docking_Score_kcal_mol, 2)} kcal/mol · Emodel = ${num(rec.Glide_Emodel, 1)}${rec.Human_ATP5F1B_dG_Bind_kcal_mol !== null && rec.Human_ATP5F1B_dG_Bind_kcal_mol !== undefined ? ' · Human ATP5F1B ΔG = ' + num(rec.Human_ATP5F1B_dG_Bind_kcal_mol, 2) + ' kcal/mol' : ''}</text>
    </svg>`;
  attachSvgHud('mmgbsa-energy-decomp-wrap', `BPS_MMGBSA_Terms_${rec.Target_Symbol}_${rec.Compound}`, `MM-GBSA Energy Decomposition (${rec.Target_Symbol} + ${rec.Compound})`);
}

function renderSelectivityView() {
  const tf = document.getElementById('sel-target-filter').value;
  const allRows = (D.selectivity && D.selectivity.mmgbsa) ? D.selectivity.mmgbsa : [];
  const filt = allRows.filter(r => tf === 'ALL' ? true : r.Target_Symbol === tf);

  // Pick active complex for 5-term decomposition
  let activeRec = filt.find(r => `${r.Target_Symbol}::${r.Compound}` === activeMmgbsaKey) || filt[0] || allRows[0] || null;
  if (activeRec) activeMmgbsaKey = `${activeRec.Target_Symbol}::${activeRec.Compound}`;

  // 2D Calibrated Scatter: Bacterial MM-GBSA dG (X) vs Human ATP5F1B dG (Y)
  const pairs = allRows.filter(r => r.Target_Symbol !== 'ATP5F1B_human' && r.MMGBSA_dG_Bind_kcal_mol !== null && r.Human_ATP5F1B_dG_Bind_kcal_mol !== null && (tf === 'ALL' || r.Target_Symbol === tf));
  if (pairs.length) {
    const W = 620, H = 352, padL = 58, padR = 22, padT = 26, padB = 42;
    const pw = W - padL - padR, ph = H - padT - padB;
    const allDg = pairs.flatMap(r => [r.MMGBSA_dG_Bind_kcal_mol, r.Human_ATP5F1B_dG_Bind_kcal_mol]);
    const mn = Math.floor((Math.min(...allDg, -75) - 4) / 10) * 10;
    const mx = Math.ceil((Math.max(...allDg, -5) + 4) / 10) * 10;

    const ax = buildSvgAxes({
      padL, padT, pw, ph,
      xMin: mn, xMax: mx, yMin: mn, yMax: mx,
      xLabel: 'Bacterial Target Prime MM-GBSA ΔG_bind (kcal/mol; more negative = tighter)',
      yLabel: 'Human ATP5F1B ΔG_bind (kcal/mol)'
    });
    const sx = ax.sx, sy = ax.sy;

    // Shaded upper-left selective region (y >= x + 3) and lower-right off-target region (y < x)
    const selPoly = `${sx(mn).toFixed(1)},${sy(mn + 3).toFixed(1)} ${sx(mn).toFixed(1)},${sy(mx).toFixed(1)} ${sx(mx - 3).toFixed(1)},${sy(mx).toFixed(1)}`;
    const offPoly = `${sx(mn).toFixed(1)},${sy(mn).toFixed(1)} ${sx(mx).toFixed(1)},${sy(mn).toFixed(1)} ${sx(mx).toFixed(1)},${sy(mx).toFixed(1)}`;

    let nSel = 0, nMod = 0, nOff = 0;
    pairs.forEach(r => {
      const d = r.ddG_Selectivity_vs_ATP5F1B || 0;
      if (d >= 3) nSel++; else if (d >= 0) nMod++; else nOff++;
    });

    const dots = pairs.map(r => {
      const ddg = r.ddG_Selectivity_vs_ATP5F1B || 0;
      const col = ddg >= 3 ? '#137333' : (ddg >= 0 ? '#d97706' : '#c5221f');
      const isAct = activeRec && r.Target_Symbol === activeRec.Target_Symbol && r.Compound === activeRec.Compound;
      const cx = sx(r.MMGBSA_dG_Bind_kcal_mol), cy = sy(r.Human_ATP5F1B_dG_Bind_kcal_mol);
      return `${isAct ? `<circle cx="${cx.toFixed(1)}" cy="${cy.toFixed(1)}" r="9" fill="none" stroke="#111315" stroke-width="1.8"/>` : ''}<circle cx="${cx.toFixed(1)}" cy="${cy.toFixed(1)}" r="${isAct ? '5.8' : '4.8'}" fill="${col}" fill-opacity="0.86" stroke="#ffffff" stroke-width="1" style="cursor:pointer;"
        onclick="selectMmgbsaDecomp('${escAttr(r.Target_Symbol)}','${escAttr(r.Compound)}')"
        ondblclick="openDockedPose3D('${escAttr(r.Target_Symbol)}','${escAttr(r.Compound)}')"
        onmousemove="showPlotTip(event,'${escAttr(r.Target_Symbol)} + ${escAttr(r.Compound)}',['Bacterial ΔG: ${num(r.MMGBSA_dG_Bind_kcal_mol,2)} · Human ATP5F1B ΔG: ${num(r.Human_ATP5F1B_dG_Bind_kcal_mol,2)} kcal/mol','ΔΔG Selectivity: ${ddg>=0?'+':''}${num(ddg,2)} kcal/mol (Click for 5-term breakdown · Dbl-click for 3D)'])"
        onmouseleave="hidePlotTip()"/>`;
    }).join('');

    // Non-colliding callout labels for top bacterial-selective complexes
    const topCallouts = [...pairs].sort((a, b) => (b.ddG_Selectivity_vs_ATP5F1B || 0) - (a.ddG_Selectivity_vs_ATP5F1B || 0)).slice(0, 6);
    const placedBoxes = [
      // Reserve top-left green banner & bottom-right red zone title so labels never collide with headers
      [padL + 2, padT + 2, padL + 335, padT + 22],
      [padL + pw - 275, padT + ph - 22, padL + pw - 2, padT + ph - 2],
    ];
    const calloutSvg = topCallouts.map(r => {
      const cx = sx(r.MMGBSA_dG_Bind_kcal_mol), cy = sy(r.Human_ATP5F1B_dG_Bind_kcal_mol);
      const txt = `${r.Target_Symbol}:${smartTrunc(r.Compound, 13)} (+${num(r.ddG_Selectivity_vs_ATP5F1B, 1)})`;
      const tw = Math.ceil(txt.length * 6.05 + 12);
      const pad = 4;
      const offsets = [
        [10, -8], [10, 14], [-tw - 10, -8], [-tw - 10, 14],
        [10, -24], [10, 30], [-tw - 10, -24], [-tw - 10, 30],
        [14, -40], [-tw - 14, -40], [14, 46], [-tw - 14, 46],
        [-tw / 2, -26], [-tw / 2, 32], [18, -56], [-tw - 18, -56]
      ];
      for (const [dx, dy] of offsets) {
        const lx = cx + dx, ly = cy + dy;
        if (lx < padL + 4 || lx + tw > padL + pw - 4 || ly < padT + 24 || ly > padT + ph - 18) continue;
        const box = [lx - 3 - pad, ly - 10.5 - pad, lx + tw + 1 + pad, ly + 3.5 + pad];
        if (!placedBoxes.some(b => !(box[2] < b[0] || box[0] > b[2] || box[3] < b[1] || box[1] > b[3]))) {
          placedBoxes.push(box);
          const anchorX = dx < -tw * 0.5 ? lx + tw - 2 : (dx > 0 ? lx + 2 : lx + tw / 2);
          return `<g class="mmgbsa-callout">
            <line x1="${cx.toFixed(1)}" y1="${cy.toFixed(1)}" x2="${anchorX.toFixed(1)}" y2="${(ly - 3).toFixed(1)}" stroke="#64748b" stroke-width="0.85"/>
            <rect x="${(lx - 2.5).toFixed(1)}" y="${(ly - 10).toFixed(1)}" width="${tw.toFixed(1)}" height="13.5" rx="3" fill="rgba(255,255,255,0.92)" stroke="#e2e8f0" stroke-width="0.7"/>
            <text x="${(lx + 1).toFixed(1)}" y="${ly.toFixed(1)}" font-size="8.6" font-weight="600" fill="#0f172a">${esc(txt)}</text>
          </g>`;
        }
      }
      return '';
    }).join('');

    document.getElementById('mmgbsa-scatter-wrap').innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
      ${ax.bg}
      <polygon points="${selPoly}" fill="#137333" fill-opacity="0.065"/>
      <polygon points="${offPoly}" fill="#c5221f" fill-opacity="0.045"/>
      <line x1="${sx(mn).toFixed(1)}" y1="${sy(mn).toFixed(1)}" x2="${sx(mx).toFixed(1)}" y2="${sy(mx).toFixed(1)}" stroke="#64748b" stroke-width="1.1" stroke-dasharray="4,3"/>
      <line x1="${sx(mn).toFixed(1)}" y1="${sy(mn + 3).toFixed(1)}" x2="${sx(mx - 3).toFixed(1)}" y2="${sy(mx).toFixed(1)}" stroke="#137333" stroke-width="1.2" stroke-dasharray="3,3"/>
      <text x="${padL + 8}" y="${padT + 15}" font-size="9.6" font-weight="700" fill="#137333">Bacterial-Selective Window (ΔΔG_sel ≥ +3.0 kcal/mol)</text>
      <text x="${padL + pw - 8}" y="${padT + ph - 8}" text-anchor="end" font-size="9.3" font-weight="600" fill="#c5221f">Human ATP5F1B Off-Target Zone (ΔΔG &lt; 0)</text>
      ${dots}
      ${calloutSvg}
      ${ax.frame}
    </svg>
    <div class="plot-legend">
      <span class="leg-item"><span class="leg-dot" style="background:#137333;"></span>Selective ΔΔG ≥ +3.0 (n=${nSel})</span>
      <span class="leg-item"><span class="leg-dot" style="background:#d97706;"></span>Moderate 0..+3.0 (n=${nMod})</span>
      <span class="leg-item"><span class="leg-dot" style="background:#c5221f;"></span>Off-target &lt; 0 (n=${nOff})</span>
      <span class="leg-item"><span class="leg-line" style="border-top:1.5px dashed #137333;"></span>ΔΔG = +3.0</span>
      <span class="meta-note" style="margin-left:auto;">Click point/row for 5-term energy breakdown</span>
    </div>`;
    attachSvgHud('mmgbsa-scatter-wrap', 'BPS_MMGBSA_Human_ATP5F1B_Selectivity', 'Bacterial vs Human ATP5F1B MM-GBSA Selectivity');
  }

  renderMmgbsaEnergyDecomp(activeRec);

  document.getElementById('mmgbsa-tbody').innerHTML = filt.map(r => {
    const cls = (r.Selectivity_Window || '').startsWith('Selective') ? 'pill-ok'
      : ((r.Selectivity_Window || '').startsWith('Moderate') ? 'pill-warn'
      : ((r.Selectivity_Window || '').startsWith('Off-target') ? 'pill-bad' : 'pill-neutral'));
    const isAct = activeRec && r.Target_Symbol === activeRec.Target_Symbol && r.Compound === activeRec.Compound;
    const tgtLbl = r.Target_Symbol === 'ATP5F1B_human' ? 'ATP5F1B' : r.Target_Symbol;
    return `<tr class="clickable" style="${isAct ? 'background:rgba(0,112,155,0.07);' : ''}" onclick="selectMmgbsaDecomp('${escAttr(r.Target_Symbol)}','${escAttr(r.Compound)}')">
      <td><button class="btn-subtle" style="height:22px;padding:0 6px;font-size:0.69rem;" onclick="event.stopPropagation();openDockedPose3D('${escAttr(r.Target_Symbol)}','${escAttr(r.Compound)}')">Pose</button></td>
      <td title="${escAttr(r.Target_Symbol)}"><strong>${esc(tgtLbl)}</strong></td>
      <td title="${escAttr(r.Compound)}">${esc(r.Compound)}</td>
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
  const wObj = { host: wHost, ess: wEss, vir: wVir, cons: wCons, amr: wAmr };

  const scored = [];
  for (let i = 0; i < GENES.length; i++) {
    const g = GENES[i];
    if (virOnly && g.Is_Virulence !== 1) continue;
    if (drugOnly && !g.Druggable_Family) continue;
    const bd = computeScorecardBreakdown(g, wObj);
    scored.push({ g, sc: bd.total, tier: bd.tier, bd });
  }
  scored.sort((a, b) => b.sc - a.sc);
  lastRankedScorecard = scored;

  const top20 = scored.slice(0, 20);
  const maxSc = Math.max(100, Math.ceil(Math.max(...top20.map(x => x.sc), 90) / 10) * 10);
  const bH = 19.5, padL = 132, padR = 46, padT = 22, padB = 36;
  const W = 580, H = padT + top20.length * bH + padB;
  const pw = W - padL - padR, ph = top20.length * bH;

  const ax = buildSvgAxes({
    padL, padT, pw, ph,
    xMin: 0, xMax: maxSc, yMin: 0, yMax: top20.length,
    xTicks: [0, 20, 40, 45, 65, 80, 100].filter(v => v <= maxSc),
    yTicks: [],
    xLabel: 'Integrated Target Priority Score (9-Component Multi-Evidence Breakdown)'
  });

  const x45 = ax.sx(45), x65 = ax.sx(65);
  const bars = top20.map((x, i) => {
    const y = padT + i * bH;
    const bd = x.bd;
    const posSum = SC_COMP_META.reduce((acc, m) => acc + Math.max(0, bd[m.key] || 0), 0) || 1;
    const scaleFactor = x.sc / posSum;
    let curX = padL;
    const tipLines = SC_COMP_META
      .filter(m => (bd[m.key] || 0) > 0.05)
      .map(m => `${m.label}: +${(bd[m.key] || 0).toFixed(1)}`);
    if (bd.p_amr < 0) tipLines.push(`CARD AMR Penalty: ${bd.p_amr.toFixed(1)}`);

    const segs = SC_COMP_META.map(m => {
      const rawV = Math.max(0, bd[m.key] || 0);
      if (rawV <= 0.02) return '';
      const segW = ((rawV * scaleFactor) / maxSc) * pw;
      const sx0 = curX;
      curX += segW;
      return `<rect x="${sx0.toFixed(1)}" y="${(y + 3).toFixed(1)}" width="${Math.max(0.8, segW).toFixed(1)}" height="13" fill="${m.color}" fill-opacity="0.90"/>`;
    }).join('');

    const amrTick = bd.p_amr < 0
      ? `<rect x="${curX.toFixed(1)}" y="${(y + 3).toFixed(1)}" width="${Math.min(18, (Math.abs(bd.p_amr) / maxSc) * pw).toFixed(1)}" height="13" fill="none" stroke="#111315" stroke-width="1" stroke-dasharray="2,1.5"/>`
      : '';

    return `<g style="cursor:pointer;" onclick="jumpToGene('${escAttr(x.g.Gene)}')" onmousemove="showPlotTip(event,'#${i + 1} ${escAttr(x.g.Symbol || x.g.Gene)} (${escAttr(x.g.Gene)}) — Score ${x.sc.toFixed(1)} (${escAttr(x.tier)})',${JSON.stringify(tipLines.slice(0, 5)).replace(/"/g, '&quot;')})" onmouseleave="hidePlotTip()">
      <text x="${padL - 7}" y="${(y + 13).toFixed(1)}" text-anchor="end" font-size="9.8" font-weight="600" fill="#202124">${esc((x.g.Symbol || x.g.Gene).slice(0, 17))}</text>
      ${segs}
      ${amrTick}
      <text x="${(curX + 5).toFixed(1)}" y="${(y + 13).toFixed(1)}" font-size="9.4" font-family="monospace" font-weight="700" fill="#0f172a">${x.sc.toFixed(1)}</text>
    </g>`;
  }).join('');

  const legItems = SC_COMP_META.map(m =>
    `<span class="leg-item"><span class="leg-box" style="background:${m.color};"></span>${esc(m.label)} (${m.max})</span>`
  ).join('') + `<span class="leg-item"><span class="leg-box" style="background:#fff;border:1.2px dashed #111315;"></span>AMR Penalty (−10)</span>`;

  document.getElementById('sc-top-bars-wrap').innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
    ${ax.bg}
    <line x1="${x45.toFixed(1)}" y1="${padT}" x2="${x45.toFixed(1)}" y2="${padT + ph}" stroke="#00709b" stroke-width="1.1" stroke-dasharray="3,3"/>
    <text x="${(x45 + 3).toFixed(1)}" y="${padT - 5}" font-size="8.8" font-weight="600" fill="#00709b">Strong (&gt;45)</text>
    <line x1="${x65.toFixed(1)}" y1="${padT}" x2="${x65.toFixed(1)}" y2="${padT + ph}" stroke="#c5221f" stroke-width="1.1" stroke-dasharray="3,3"/>
    <text x="${(x65 + 3).toFixed(1)}" y="${padT - 5}" font-size="8.8" font-weight="700" fill="#c5221f">Top (&gt;65)</text>
    ${bars}
    ${ax.frame}
  </svg>
  <div class="plot-legend">${legItems}</div>`;
  attachSvgHud('sc-top-bars-wrap', 'BPS_Top20_Target_Scorecard', 'Top 20 Prioritized Antibacterial & Anti-Virulence Targets (9-Component Breakdown)');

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
    const W = 560, H = 316, padL = 56, padR = 20, padT = 26, padB = 40;
    const pw = W - padL - padR, ph = H - padT - padB;
    const vals = preds.flatMap(p => [p.Actual, p.Predicted]);
    const mn = Math.floor((Math.min(...vals) - 0.35) * 2) / 2;
    const mx = Math.ceil((Math.max(...vals) + 0.35) * 2) / 2;

    const ax = buildSvgAxes({
      padL, padT, pw, ph,
      xMin: mn, xMax: mx, yMin: mn, yMax: mx,
      xLabel: `Experimental ${ep} (−log₁₀ M)`,
      yLabel: `Predicted ${ep} (−log₁₀ M)`
    });
    const sx = ax.sx, sy = ax.sy;
    const clampV = v => Math.max(mn, Math.min(mx, v));
    const bandPoly = (delta) => {
      const pts = [
        [mn, clampV(mn + delta)],
        [mx - delta > mn ? mx - delta : mn, mx],
        [mx, mx],
        [mx, clampV(mx - delta)],
        [mn + delta < mx ? mn + delta : mx, mn],
        [mn, mn],
      ];
      return pts.map(([x, y]) => `${sx(x).toFixed(1)},${sy(y).toFixed(1)}`).join(' ');
    };

    let nHold = 0, nOof = 0;
    const dots = preds.map(p => {
      const isHoldout = String(p.Split || '').toLowerCase().includes('test') || String(p.Split || '').toLowerCase().includes('scaf');
      if (isHoldout) nHold++; else nOof++;
      const col = isHoldout ? '#c5221f' : '#00709b';
      return `<circle cx="${sx(p.Actual).toFixed(1)}" cy="${sy(p.Predicted).toFixed(1)}" r="${isHoldout ? '4.5' : '3.9'}" fill="${col}" fill-opacity="0.80" stroke="#ffffff" stroke-width="0.8"
        onmousemove="showPlotTip(event,'${escAttr(p.Compound_ID)} (${escAttr(p.Split)})',['Experimental: ${num(p.Actual,2)} · Predicted: ${num(p.Predicted,2)} (−log₁₀ M)','Residual: ${num(p.Residual,2)} · Model: ${escAttr(p.Best_Model || '')}'])"
        onmouseleave="hidePlotTip()"/>`;
    }).join('');

    const bestB = bench[0] || {};
    const statsBadge = `<g>
      <rect x="${padL + 8}" y="${padT + 8}" width="214" height="50" rx="5" fill="rgba(255,255,255,0.92)" stroke="#cbd5e1" stroke-width="0.9"/>
      <text x="${padL + 15}" y="${padT + 22}" font-size="9.5" font-weight="700" fill="#0f172a">Best Tier-A: ${esc(smartTrunc(`${bestB.Feature_Set || ''} ${bestB.Model || ''}`.trim(), 24))}</text>
      <text x="${padL + 15}" y="${padT + 35}" font-size="9.1" font-family="monospace" fill="#334155">CV R² = ${num(bestB.Train_CV_R2, 3)} · Scaf R² = ${num(bestB.Test_R2, 3)}</text>
      <text x="${padL + 15}" y="${padT + 48}" font-size="9.1" font-family="monospace" fill="#475569">Test RMSE = ${num(bestB.Test_RMSE, 3)} log · n = ${preds.length}</text>
    </g>`;

    document.getElementById('qsar-parity-wrap').innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
      ${ax.bg}
      <polygon points="${bandPoly(1.0)}" fill="#00709b" fill-opacity="0.045"/>
      <polygon points="${bandPoly(0.5)}" fill="#137333" fill-opacity="0.075"/>
      <line x1="${sx(mn).toFixed(1)}" y1="${sy(mn).toFixed(1)}" x2="${sx(mx).toFixed(1)}" y2="${sy(mx).toFixed(1)}" stroke="#475569" stroke-width="1.2" stroke-dasharray="4,3"/>
      ${dots}
      ${statsBadge}
      ${ax.frame}
    </svg>
    <div class="plot-legend">
      <span class="leg-item"><span class="leg-dot" style="background:#00709b;"></span>Nested-CV OOF (n=${nOof})</span>
      <span class="leg-item"><span class="leg-dot" style="background:#c5221f;"></span>Bemis-Murcko Scaffold Holdout (n=${nHold})</span>
      <span class="leg-item"><span class="leg-box" style="background:rgba(19,115,51,0.22);"></span>±0.5 log band</span>
      <span class="leg-item"><span class="leg-box" style="background:rgba(0,112,155,0.14);"></span>±1.0 log band</span>
    </div>`;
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
  const fmtFold = v => (v === null || v === undefined) ? '—' : (v < 0.1 ? sci(v) : num(v, v < 1 ? 2 : 1));
  if (cliffMode === 'sali') {
    const rows = (qsar.sali_cliffs || []).filter(r => !ep || r.Endpoint === ep);
    if (rows[0]) renderCliffPair2D(rows[0], 'sali');
    box.innerHTML = `<table id="sali-tbl">
      <thead><tr><th>Endpoint</th><th>Compound 1</th><th>Compound 2</th><th>&Delta;Act</th><th>Tanimoto</th><th data-term="sali_cliff">SALI</th></tr></thead>
      <tbody>${rows.map(r => `<tr class="clickable" onclick="renderCliffPair2D(D.qsar.sali_cliffs[${(qsar.sali_cliffs||[]).indexOf(r)}],'sali')">
        <td class="mono">${esc(r.Endpoint)}</td><td class="mono">${esc(r.Compound_1)}</td><td class="mono">${esc(r.Compound_2)}</td>
        <td class="mono">${num(r.Delta_Activity,2)}</td><td class="mono">${num(r.Similarity,3)}</td><td class="mono"><strong>${num(r.SALI,1)}</strong></td>
      </tr>`).join('')}</tbody></table>`;
  } else if (cliffMode === 'mmpa') {
    const rows = (qsar.mmpa_pairs || []).filter(r => !ep || r.Endpoint === ep);
    if (rows[0]) renderCliffPair2D(rows[0], 'mmpa');
    box.innerHTML = `<table id="mmpa-tbl">
      <thead><tr><th>Endpoint</th><th>Pair</th><th>Transformation (R1 &rarr; R2)</th><th>&Delta;Act</th><th>Fold</th></tr></thead>
      <tbody>${rows.map(r => `<tr class="clickable" onclick="renderCliffPair2D(D.qsar.mmpa_pairs[${(qsar.mmpa_pairs||[]).indexOf(r)}],'mmpa')">
        <td class="mono">${esc(r.Endpoint)}</td><td class="mono">${esc(r.Compound_1)} &rarr; ${esc(r.Compound_2)}</td>
        <td class="mono" style="font-size:0.72rem;">${esc(r.Transformation)}</td>
        <td class="mono" style="color:${(r.Delta_Activity||0)>=0?'var(--emerald)':'var(--crimson)'};">${(r.Delta_Activity>=0?'+':'')+num(r.Delta_Activity,2)}</td>
        <td class="mono">${fmtFold(r.Fold_Change)}&times;</td>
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
  const fmtFold = v => (v === null || v === undefined) ? '—' : (v < 0.1 ? sci(v) : num(v, v < 1 ? 2 : 1));
  const midInfo = mode === 'sali'
    ? `<div style="text-align:center;"><span class="pill pill-bad">SALI ${num(item.SALI, 1)}</span><div class="mono" style="font-size:0.74rem;margin-top:4px;">&Delta;pAct = ${num(item.Delta_Activity, 2)}<br>Tanimoto = ${num(item.Similarity, 3)}</div></div>`
    : `<div style="text-align:center;"><span class="pill pill-info">MMPA ${fmtFold(item.Fold_Change)}&times;</span><div class="mono" style="font-size:0.71rem;margin-top:4px;">${esc((item.Transformation || '').slice(0, 28))}<br>&Delta;cLogP ${num(item.Delta_cLogP, 2)}</div></div>`;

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
let clinMatrixMode = 'mpo';

function renderCnsMpoScatter() {
  const clin = D.clinical || {};
  const mc = clin.medchem || [];
  const wrap = document.getElementById('cns-mpo-svg-wrap');
  if (!wrap || !mc.length) return;

  const W = 540, H = 268, padL = 50, padR = 20, padT = 22, padB = 38;
  const pw = W - padL - padR, ph = H - padT - padB;
  const ax = buildSvgAxes({
    padL, padT, pw, ph,
    xMin: 0, xMax: 300, yMin: 0, yMax: 6.0,
    xTicks: [0, 50, 90, 150, 200, 250, 300],
    yTicks: [0, 1, 2, 3, 4, 5, 6],
    xLabel: 'Topological Polar Surface Area (TPSA, Å²)',
    yLabel: 'Pfizer CNS MPO (0–6)'
  });
  const sx = ax.sx, sy = ax.sy;
  const x90 = sx(90), y4 = sy(4.0);

  let nMpo4 = 0, nEntry = 0;
  mc.forEach(r => {
    if ((r.CNS_MPO || 0) >= 4) nMpo4++;
    if (r.gram_neg_entry_favorable) nEntry++;
  });

  const pts = mc.map(r => {
    const col = (r.CNS_MPO || 0) >= 4 ? '#137333' : (r.gram_neg_entry_favorable ? '#00709b' : '#d97706');
    const isSel = String(r.compound || '').toLowerCase() === String(activeDrugName || '').toLowerCase();
    const cx = sx(Math.min(300, Math.max(0, r.TPSA || 0)));
    const cy = sy(Math.min(6, Math.max(0, r.CNS_MPO || 0)));
    return `${isSel ? `<circle cx="${cx.toFixed(1)}" cy="${cy.toFixed(1)}" r="9" fill="none" stroke="#111315" stroke-width="1.8"/>` : ''}<circle cx="${cx.toFixed(1)}" cy="${cy.toFixed(1)}" r="${isSel ? '5.8' : '4.8'}" fill="${col}" fill-opacity="0.88" stroke="#ffffff" stroke-width="1" style="cursor:pointer;"
      onclick="selectClinicalDrug('${escAttr(r.compound)}')"
      onmousemove="showPlotTip(event,'${escAttr(String(r.compound || '').replace(/_/g, ' '))} (${escAttr(r.category)})',['Pfizer CNS MPO: ${num(r.CNS_MPO,2)} · TPSA: ${num(r.TPSA,1)} Å² · cLogP: ${num(r.cLogP,2)}','Gram-negative eNTRY: ${r.gram_neg_entry_favorable ? 'Favorable' : 'Standard'} · MW: ${num(r.MW,1)} Da'])"
      onmouseleave="hidePlotTip()"/>`;
  }).join('');

  // Non-colliding callouts for key reference melioidosis & active drugs
  const wantNames = new Set(['Sulfamethoxazole', 'Trimethoprim', 'Doxycycline', 'Meropenem', 'Ceftazidime', 'Chloramphenicol', 'Fosfomycin', activeDrugName]);
  const calloutCands = mc.filter(r => wantNames.has(r.compound));
  const placed = [];
  const callouts = calloutCands.map(r => {
    const cx = sx(Math.min(300, Math.max(0, r.TPSA || 0)));
    const cy = sy(Math.min(6, Math.max(0, r.CNS_MPO || 0)));
    const lbl = smartTrunc(String(r.compound || '').replace(/_/g, ' '), 15);
    const tw = lbl.length * 5.2 + 6;
    const isSel = String(r.compound || '').toLowerCase() === String(activeDrugName || '').toLowerCase();
    const offsets = [[7, -7], [7, 12], [-tw - 6, -7], [-tw - 6, 12], [8, -18]];
    for (const [dx, dy] of offsets) {
      const lx = cx + dx, ly = cy + dy;
      if (lx < padL + 3 || lx + tw > padL + pw - 3 || ly < padT + 10 || ly > padT + ph - 3) continue;
      const box = [lx - 2, ly - 10, lx + tw, ly + 2];
      if (!placed.some(b => !(box[2] < b[0] || box[0] > b[2] || box[3] < b[1] || box[1] > b[3]))) {
        placed.push(box);
        return `<rect x="${(lx - 2).toFixed(1)}" y="${(ly - 9.5).toFixed(1)}" width="${tw.toFixed(1)}" height="11.5" rx="2.5" fill="rgba(255,255,255,0.88)"/>` +
          `<text x="${lx.toFixed(1)}" y="${ly.toFixed(1)}" font-size="8.8" font-weight="${isSel ? '700' : '600'}" fill="${isSel ? '#c5221f' : '#1e293b'}">${esc(lbl)}</text>`;
      }
    }
    return '';
  }).join('');

  wrap.innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
    ${ax.bg}
    <rect x="${padL}" y="${padT}" width="${(x90 - padL).toFixed(1)}" height="${(y4 - padT).toFixed(1)}" fill="#137333" fill-opacity="0.07"/>
    <line x1="${padL}" y1="${y4.toFixed(1)}" x2="${padL + pw}" y2="${y4.toFixed(1)}" stroke="#137333" stroke-width="1.2" stroke-dasharray="4,3"/>
    <line x1="${x90.toFixed(1)}" y1="${padT}" x2="${x90.toFixed(1)}" y2="${padT + ph}" stroke="#00709b" stroke-width="1" stroke-dasharray="3,3"/>
    <text x="${padL + pw - 6}" y="${(y4 + 11.5).toFixed(1)}" text-anchor="end" font-size="8.9" font-weight="700" fill="#137333">BBB Threshold (CNS MPO ≥ 4.0)</text>
    <text x="${(x90 + 4).toFixed(1)}" y="${padT + ph - 7}" font-size="8.8" font-weight="600" fill="#00709b">TPSA ≤ 90 Å²</text>
    ${pts}
    ${callouts}
    ${ax.frame}
  </svg>
  <div class="plot-legend">
    <span class="leg-item"><span class="leg-dot" style="background:#137333;"></span>BBB Favorable CNS MPO ≥ 4.0 (n=${nMpo4})</span>
    <span class="leg-item"><span class="leg-dot" style="background:#00709b;"></span>Gram-Neg eNTRY+ (n=${nEntry})</span>
    <span class="leg-item"><span class="leg-dot" style="background:#d97706;"></span>Peripheral / Standard</span>
  </div>`;
  attachSvgHud('cns-mpo-svg-wrap', 'BPS_NeuroMelioidosis_CNS_MPO', 'Neuro-Melioidosis BBB CNS MPO vs TPSA');
}

function renderClinMatrixMode(mode, btn) {
  if (mode) clinMatrixMode = mode;
  if (btn && btn.parentElement) {
    btn.parentElement.querySelectorAll('.seg-btn').forEach(b => b.classList.remove('active'));
    btn.classList.add('active');
  }
  const box = document.getElementById('clin-bottom-matrix-wrap');
  if (!box) return;
  const clin = D.clinical || {};

  if (clinMatrixMode === 'fda') {
    const fdaRows = clin.openfda_labels || [];
    const mcSet = new Set((clin.medchem || []).map(x => String(x.compound || '').toLowerCase()));
    box.innerHTML = `<table id="clin-fda-tbl">
      <thead>
        <tr>
          <th class="sortable" onclick="sortTableBy('clin-fda-tbl',0,'str')">Drug / Brands</th>
          <th>Atlas Role</th>
          <th>NDA / Route</th>
          <th>Boxed Warning</th>
          <th>FDA Indications &amp; Microbiology Summary</th>
          <th>Top FAERS Adverse Events</th>
          <th>DailyMed</th>
        </tr>
      </thead>
      <tbody>${fdaRows.map(r => {
        const baseName = String(r.compound || '').split(' (')[0].replace(/\s+/g, '_');
        const canSelect = mcSet.has(String(r.compound || '').toLowerCase()) || mcSet.has(baseName.toLowerCase());
        const targetName = mcSet.has(String(r.compound || '').toLowerCase()) ? r.compound : baseName;
        return `<tr class="${canSelect ? 'clickable' : ''}" ${canSelect ? `onclick="selectClinicalDrug('${escAttr(targetName)}')"` : ''}>
          <td><strong>${esc(r.compound)}</strong>${r.brand_names ? `<div class="meta-note">${esc(smartTrunc(r.brand_names, 42))}</div>` : ''}</td>
          <td style="font-size:0.74rem;">${esc(r.drug_role || '—')}</td>
          <td class="mono" style="font-size:0.72rem;">${esc(r.application_number || 'SPL')}<div class="meta-note">${esc(smartTrunc(r.route || '', 26))}</div></td>
          <td>${r.has_boxed_warning ? `<span class="pill pill-bad" title="${escAttr(smartTrunc(r.boxed_warning || '', 240))}">Boxed Warning</span>` : '<span class="pill pill-ok">No Boxed</span>'}</td>
          <td style="font-size:0.73rem;">${esc(smartTrunc(r.microbiology_summary || r.indications_and_usage || '', 130))}</td>
          <td style="font-size:0.72rem;">${esc(smartTrunc(r.faers_top5_reactions || '—', 110))}</td>
          <td class="mono">${r.dailymed_url ? `<a href="${escAttr(r.dailymed_url)}" target="_blank" rel="noopener" onclick="event.stopPropagation();">SPL &nearr;</a>` : '—'}</td>
        </tr>`;
      }).join('')}</tbody>
    </table>`;
    return;
  }

  if (clinMatrixMode === 'mic') {
    const mics = clin.whole_cell_mics || [];
    box.innerHTML = `<table id="clin-mic-tbl">
      <thead>
        <tr>
          <th class="sortable" onclick="sortTableBy('clin-mic-tbl',0,'str')">Compound / ChEMBL ID</th>
          <th class="sortable" onclick="sortTableBy('clin-mic-tbl',1,'str')">Endpoint</th>
          <th class="sortable" onclick="sortTableBy('clin-mic-tbl',2,'num')">Susceptibility Value</th>
          <th>Assay / <i>B. pseudomallei</i> Strain Context</th>
          <th class="sortable" onclick="sortTableBy('clin-mic-tbl',4,'num')">Year</th>
          <th>PubMed</th>
        </tr>
      </thead>
      <tbody>${mics.map(r => `<tr>
        <td><strong>${esc(r.compound_name || r.molecule_chembl_id)}</strong>${r.compound_name && r.molecule_chembl_id ? ` <span class="mono meta-note">(${esc(r.molecule_chembl_id)})</span>` : ''}</td>
        <td class="mono">${esc(r.standard_type)}</td>
        <td class="mono" data-sort="${r.standard_value ?? 999999}"><strong>${esc(r.standard_relation || '=')} ${esc(r.standard_value)} ${esc(r.standard_units || '')}</strong></td>
        <td style="font-size:0.74rem;">${esc(smartTrunc(r.assay_description || 'Organism whole-cell susceptibility assay', 92))}</td>
        <td class="mono" data-sort="${r.document_year || 0}">${esc(r.document_year || '—')}</td>
        <td class="mono">${r.pubmed_id ? `<a href="https://pubmed.ncbi.nlm.nih.gov/${encodeURIComponent(r.pubmed_id)}/" target="_blank" rel="noopener">${esc(r.pubmed_id)}</a>` : '—'}</td>
      </tr>`).join('')}</tbody>
    </table>`;
    return;
  }

  const mc = clin.medchem || [];
  const qpMap = new Map((clin.qikprop || []).map(q => [String(q.compound || '').toLowerCase(), q]));
  box.innerHTML = `<table id="clin-mpo-tbl">
    <thead>
      <tr>
        <th class="sortable" onclick="sortTableBy('clin-mpo-tbl',0,'str')">Compound</th>
        <th class="sortable" onclick="sortTableBy('clin-mpo-tbl',1,'str')">Category</th>
        <th class="sortable" onclick="sortTableBy('clin-mpo-tbl',2,'num')">CNS MPO</th>
        <th>eNTRY</th>
        <th class="sortable" onclick="sortTableBy('clin-mpo-tbl',4,'num')">MW</th>
        <th class="sortable" onclick="sortTableBy('clin-mpo-tbl',5,'num')">cLogP</th>
        <th class="sortable" onclick="sortTableBy('clin-mpo-tbl',6,'num')">TPSA (&Aring;&sup2;)</th>
        <th>Charge pH7.4</th>
        <th class="sortable" onclick="sortTableBy('clin-mpo-tbl',8,'num')">QikProp #stars</th>
        <th class="sortable" onclick="sortTableBy('clin-mpo-tbl',9,'num')">QPlogBB</th>
        <th class="sortable" onclick="sortTableBy('clin-mpo-tbl',10,'num')">Oral Abs %</th>
        <th>Alerts</th>
      </tr>
    </thead>
    <tbody>${mc.map(r => {
      const qp = qpMap.get(String(r.compound || '').toLowerCase());
      const alerts = [r.PAINS_alerts && r.PAINS_alerts !== 'None' ? `PAINS:${r.PAINS_alerts}` : '', r.Brenk_alerts && r.Brenk_alerts !== 'None' ? `Brenk:${r.Brenk_alerts}` : ''].filter(Boolean).join('; ') || 'Clean';
      return `<tr class="clickable" onclick="selectClinicalDrug('${escAttr(r.compound)}')">
        <td><strong>${esc(String(r.compound || '').replace(/_/g, ' '))}</strong></td>
        <td style="font-size:0.74rem;">${esc(r.category)}</td>
        <td class="mono" data-sort="${r.CNS_MPO ?? -1}"><span class="pill ${(r.CNS_MPO||0)>=4?'pill-ok':'pill-neutral'}">${num(r.CNS_MPO, 2)}</span></td>
        <td>${r.gram_neg_entry_favorable ? '<span class="pill pill-info">eNTRY+</span>' : '<span class="meta-note">Std</span>'}</td>
        <td class="mono" data-sort="${r.MW ?? 0}">${num(r.MW, 1)}</td>
        <td class="mono" data-sort="${r.cLogP ?? 0}">${num(r.cLogP, 2)}</td>
        <td class="mono" data-sort="${r.TPSA ?? 0}">${num(r.TPSA, 1)}</td>
        <td class="mono">${r.pH74_formal_charge ?? '—'}${r.is_zwitterion ? ' (zwit)' : ''}</td>
        <td class="mono" data-sort="${qp ? (qp.qikprop_stars ?? 99) : 99}">${qp ? qp.qikprop_stars : '—'}</td>
        <td class="mono" data-sort="${qp ? (qp.QPlogBB_CNS ?? -99) : -99}">${qp ? num(qp.QPlogBB_CNS, 2) : '—'}</td>
        <td class="mono" data-sort="${qp ? (qp.Pct_Human_Oral_Absorption ?? -1) : -1}">${qp ? num(qp.Pct_Human_Oral_Absorption, 0) + '%' : '—'}</td>
        <td style="font-size:0.72rem;">${esc(smartTrunc(alerts, 28))}</td>
      </tr>`;
    }).join('')}</tbody>
  </table>`;
}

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
    return `<div class="chem-card${isAct ? ' active' : ''}" data-cmpd="${escAttr(r.compound)}" onclick="selectClinicalDrug('${escAttr(r.compound)}')">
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
  renderCnsMpoScatter();
  renderClinMatrixMode();
}

function selectClinicalDrug(cmpdName, skipGalleryRefresh = false) {
  activeDrugName = cmpdName;
  if (!skipGalleryRefresh) {
    document.querySelectorAll('#chem-gallery-grid .chem-card').forEach(el => {
      el.classList.toggle('active', (el.getAttribute('data-cmpd') || '').toLowerCase() === String(cmpdName || '').toLowerCase());
    });
    renderCnsMpoScatter();
  }
  const clin = D.clinical || {};
  const m = (clin.medchem || []).find(x => x.compound.toLowerCase() === cmpdName.toLowerCase()) || {};
  const qp = (clin.qikprop || []).find(x => x.compound.toLowerCase() === cmpdName.toLowerCase());
  const fda = (clin.fda || []).find(x => (x.compound || '').toLowerCase() === cmpdName.toLowerCase() || (x.atlas_drug || '').toLowerCase() === cmpdName.toLowerCase());
  const cmpHuman = String(m.compound || cmpdName || '').replace(/_/g, ' ').toLowerCase();
  const fdaLbl = (clin.openfda_labels || []).find(x => {
    const c = String(x.compound || '').toLowerCase();
    return c === cmpHuman || c.startsWith(cmpHuman + ' ') || cmpHuman.startsWith(c + ' ');
  });
  const cw = (clin.chembl_warnings || []).find(x => (x.compound || '').toLowerCase() === cmpdName.toLowerCase());
  const linkedGenes = (clin.gene_drugs || []).filter(g => (g.drug || '').toLowerCase() === cmpdName.toLowerCase());
  const svg = CHEM2D[m.compound || cmpdName] || '';

  const isApprovedDrug = Boolean(fdaLbl || (cw && Number(cw.max_phase || 0) >= 4));
  const hasBoxed = Boolean((fdaLbl && fdaLbl.has_boxed_warning) || (cw && cw.black_box_warning));
  const boxedBadge = isApprovedDrug
    ? (hasBoxed ? '<span class="pill pill-bad">US Boxed Warning</span>' : '<span class="pill pill-ok">No US Boxed Warning</span>')
    : '<span class="pill pill-neutral">Preclinical / Not FDA-Approved</span>';

  const renderExpandableText = (label, rawText, maxChars = 220) => {
    if (!rawText) return '';
    const txt = String(rawText).trim();
    if (txt.length <= maxChars) return `<div><strong>${label}:</strong> ${esc(txt)}</div>`;
    return `<div><strong>${label}:</strong> ${esc(smartTrunc(txt, maxChars))} <details style="display:inline-block;margin-top:2px;"><summary style="cursor:pointer;color:var(--accent);font-weight:600;font-size:0.73rem;">Show full label text</summary><div style="margin-top:4px;padding:6px 9px;background:var(--canvas);border-radius:6px;border:1px solid var(--line-soft);">${esc(txt)}</div></details></div>`;
  };

  const brandDisp = (fdaLbl && fdaLbl.brand_names) || (fda && fda.trade_names) || '';
  const fdaMetaStrip = fdaLbl
    ? `<div style="display:flex;align-items:center;gap:6px;flex-wrap:wrap;margin-top:5px;">
        ${fdaLbl.application_number ? `<span class="pill pill-neutral mono">${esc(fdaLbl.application_number)}</span>` : ''}
        ${fdaLbl.route ? `<span class="pill pill-neutral">${esc(smartTrunc(fdaLbl.route, 34))}</span>` : ''}
        ${fdaLbl.unii ? `<span class="pill pill-neutral mono">UNII ${esc(fdaLbl.unii)}</span>` : ''}
        ${fdaLbl.dailymed_url ? `<a class="xref-pill" href="${escAttr(fdaLbl.dailymed_url)}" target="_blank" rel="noopener">DailyMed FDA SPL Label &nearr;</a>` : ''}
      </div>`
    : '';

  document.getElementById('drug-monograph-card').innerHTML = `
    <div style="display:flex;gap:14px;align-items:center;flex-wrap:wrap;margin-bottom:10px;">
      ${svg ? `<div style="width:150px;height:115px;border:1px solid var(--line-soft);border-radius:10px;padding:4px;background:#fcfcfd;display:flex;align-items:center;justify-content:center;">${svg}</div>` : ''}
      <div style="flex:1;min-width:210px;">
        <div style="display:flex;align-items:center;gap:7px;flex-wrap:wrap;">
          <h2 style="margin:0;font-size:1.12rem;">${esc(String(m.compound || cmpdName).replace(/_/g, ' '))}</h2>
          ${m.chembl_id ? `<span class="pill pill-info mono">${esc(m.chembl_id)}</span>` : ''}
          ${boxedBadge}
        </div>
        <div class="meta-note" style="margin-top:3px;">${esc((fdaLbl && fdaLbl.drug_role) || m.category || '')}${brandDisp ? ' · Brands: '+esc(smartTrunc(brandDisp, 65)) : ''}</div>
        ${fdaMetaStrip}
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
      ${fdaLbl && fdaLbl.boxed_warning ? `<div style="background:#fef2f2;border:1px solid #fecaca;padding:6px 9px;border-radius:6px;color:#991b1b;">${renderExpandableText('Official US FDA Boxed Warning', fdaLbl.boxed_warning, 210)}</div>` : ''}
      ${(fdaLbl && (fdaLbl.microbiology_summary || fdaLbl.mechanism_of_action)) ? renderExpandableText('openFDA Mechanism & Microbiology', fdaLbl.microbiology_summary || fdaLbl.mechanism_of_action, 230) : (fda && fda.mechanism_of_action ? renderExpandableText('FDA Mechanism', fda.mechanism_of_action, 225) : (cw && cw.mechanism_of_action ? renderExpandableText('ChEMBL Mechanism', cw.mechanism_of_action, 225) : ''))}
      ${(fdaLbl && fdaLbl.indications_and_usage) ? renderExpandableText('openFDA Indications & Usage', fdaLbl.indications_and_usage, 215) : (fda && fda.fda_indications ? renderExpandableText('FDA Indications', fda.fda_indications, 215) : '')}
      ${fdaLbl && fdaLbl.faers_top5_reactions ? `<div><strong>openFDA FAERS Top Reported Events:</strong> <span class="mono" style="font-size:0.73rem;">${esc(fdaLbl.faers_top5_reactions)}</span></div>` : ''}
      ${cw && cw.regulatory_warnings ? `<div style="color:var(--crimson);"><strong>Regulatory Safety:</strong> ${esc(cw.regulatory_warnings)}</div>` : ''}
      ${linkedGenes.length ? `<div><strong>K96243 Target-Family Loci (${linkedGenes.length}):</strong> ${linkedGenes.slice(0, 12).map(g => `<a href="#gene=${escAttr(g.Gene)}" onclick="jumpToGene('${escAttr(g.Gene)}');return false;">${esc(g.Symbol || g.Gene)}</a>`).join(', ')}</div>` : ''}
    </div>
  `;
}

function renderTrialsAndLit() {
  const clin = D.clinical || {};
  document.getElementById('trials-tbody').innerHTML = (clin.trials || []).map(t => {
    const scope = t.clinical_scope || 'Melioidosis';
    const scopeCls = scope === 'Melioidosis' ? 'pill-info' : 'pill-neutral';
    return `<tr>
      <td class="mono"><a href="${escAttr(t.trial_url)}" target="_blank" rel="noopener"><strong>${esc(t.nct_id)}</strong> &nearr;</a></td>
      <td><span class="pill ${scopeCls}">${esc(smartTrunc(scope, 24))}</span></td>
      <td>${esc(t.phase)}</td>
      <td><span class="pill ${t.overall_status==='COMPLETED'?'pill-ok':(t.overall_status==='RECRUITING'?'pill-info':'pill-neutral')}">${esc(t.overall_status)}</span></td>
      <td class="mono" data-sort="${t.enrollment || 0}">${t.enrollment ? t.enrollment.toLocaleString() : '—'}</td>
      <td>${esc(t.countries || '—')}</td>
      <td><strong>${esc(t.matched_atlas_drugs || '—')}</strong></td>
      <td><strong>${esc(t.brief_title)}</strong><div class="meta-note">${esc(smartTrunc(t.primary_outcome || '', 96))}</div></td>
    </tr>`;
  }).join('');

  const fdaTbody = document.getElementById('openfda-tbody');
  if (fdaTbody) {
    const fq = ((document.getElementById('fda-lbl-q') || {}).value || '').trim().toLowerCase();
    const fdaRows = (clin.openfda_labels || []).filter(r => {
      if (!fq) return true;
      const hay = `${r.compound} ${r.brand_names||''} ${r.drug_role||''} ${r.application_number||''} ${r.route||''} ${r.has_boxed_warning ? 'boxed warning' : ''} ${r.indications_and_usage||''} ${r.microbiology_summary||''} ${r.faers_top5_reactions||''}`.toLowerCase();
      return hay.includes(fq);
    });
    fdaTbody.innerHTML = fdaRows.map(r => `<tr>
      <td><strong>${esc(r.compound)}</strong>${r.brand_names ? `<div class="meta-note">${esc(smartTrunc(r.brand_names, 42))}</div>` : ''}</td>
      <td style="font-size:0.74rem;">${esc(r.drug_role || '—')}</td>
      <td class="mono" style="font-size:0.72rem;">${esc(r.application_number || 'SPL')}<div class="meta-note">${esc(smartTrunc(r.route || '', 26))}</div></td>
      <td>${r.has_boxed_warning ? `<span class="pill pill-bad" title="${escAttr(smartTrunc(r.boxed_warning || '', 240))}">Boxed Warning</span>` : '<span class="pill pill-ok">No Boxed</span>'}</td>
      <td style="font-size:0.73rem;">${esc(smartTrunc(r.microbiology_summary || r.indications_and_usage || '', 130))}</td>
      <td style="font-size:0.72rem;">${esc(smartTrunc(r.faers_top5_reactions || '—', 110))}</td>
      <td class="mono">${r.dailymed_url ? `<a href="${escAttr(r.dailymed_url)}" target="_blank" rel="noopener">SPL &nearr;</a>` : '—'}</td>
    </tr>`).join('');
  }

  const litAll = (D.host && D.host.literature) ? D.host.literature : [];
  const catSel = document.getElementById('lit-cat-sel');
  if (catSel.options.length <= 1 && litAll.length) {
    const cats = Array.from(new Set(litAll.map(l => l.topic_category).filter(Boolean))).sort();
    catSel.innerHTML = `<option value="ALL">All categories (${litAll.length} papers)</option>` + cats.map(c => `<option value="${escAttr(c)}">${esc(c)}</option>`).join('');
  }
  const cf = catSel.value;
  const q = (document.getElementById('lit-q').value || '').trim().toLowerCase();
  const filt = litAll.filter(l => (cf === 'ALL' || l.topic_category === cf) && (!q || `${l.pmid||''} ${l.doi||''} ${l.title} ${l.first_author} ${l.journal} ${l.matched_entities||''}`.toLowerCase().includes(q)));

  document.getElementById('lit-tbody').innerHTML = filt.map(l => {
    const pmUrl = l.pubmed_url || (l.pmid ? `https://pubmed.ncbi.nlm.nih.gov/${encodeURIComponent(l.pmid)}/` : l.europepmc_url);
    const doiHtml = l.doi ? `<div class="meta-note"><a href="https://doi.org/${encodeURIComponent(l.doi)}" target="_blank" rel="noopener">DOI &nearr;</a></div>` : '';
    const entHtml = l.matched_entities ? `<div class="meta-note">Entities: ${esc(smartTrunc(l.matched_entities, 78))}</div>` : '';
    return `<tr>
      <td class="mono" data-sort="${l.pub_year || 0}">${esc(l.pub_year)}</td>
      <td class="mono">${l.pmid ? `<a href="${escAttr(pmUrl)}" target="_blank" rel="noopener"><strong>PMID ${esc(l.pmid)}</strong> &nearr;</a>` : '—'}${doiHtml}</td>
      <td class="mono" data-sort="${l.cited_by_count || 0}">${l.cited_by_count ?? 0}</td>
      <td><span class="pill pill-neutral">${esc(l.topic_category)}</span></td>
      <td>${esc(l.first_author)} · <em>${esc(l.journal)}</em></td>
      <td><a href="${escAttr(pmUrl)}" target="_blank" rel="noopener"><strong>${esc(l.title)}</strong></a>${entHtml}</td>
    </tr>`;
  }).join('');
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
    const allRepVals = mTop.flatMap(x => [x.mean_TPM || 0, ...(Array.isArray(x.reps) ? x.reps.filter(v => v !== null && v !== undefined) : [])]);
    const maxV = Math.ceil((Math.max(...allRepVals, 100) * 1.12) / 500) * 500;
    const bH = 20, padL = 94, padR = 56, padT = 24, padB = 36;
    const W = 560, H = padT + mTop.length * bH + padB;
    const pw = W - padL - padR, ph = mTop.length * bH;

    const ax = buildSvgAxes({
      padL, padT, pw, ph,
      xMin: 0, xMax: maxV, yMin: 0, yMax: mTop.length,
      yTicks: [],
      xLabel: 'Infected Mouse Tissue Expression (TPM across n = 4 runs: ERR7428441–ERR7428444)'
    });
    const sx = ax.sx;

    const bars = mTop.map((x, i) => {
      const y = padT + i * bH;
      const cy = y + 9.5;
      const meanX = sx(x.mean_TPM || 0);
      const w = Math.max(3, meanX - padL);
      const col = x.immune ? '#c5221f' : '#00709b';
      const reps = Array.isArray(x.reps) ? x.reps.filter(v => v !== null && v !== undefined) : [];
      const rMin = reps.length ? Math.min(...reps) : (x.mean_TPM || 0);
      const rMax = reps.length ? Math.max(...reps) : (x.mean_TPM || 0);
      const repDots = reps.map((rv, ri) => {
        const rx = sx(rv);
        const jitY = cy + (ri - 1.5) * 1.7;
        return `<circle cx="${rx.toFixed(1)}" cy="${jitY.toFixed(1)}" r="2.3" fill="#111315" fill-opacity="0.72" stroke="#ffffff" stroke-width="0.6"/>`;
      }).join('');
      const rangeWhisker = reps.length >= 2
        ? `<line x1="${sx(rMin).toFixed(1)}" y1="${cy.toFixed(1)}" x2="${sx(rMax).toFixed(1)}" y2="${cy.toFixed(1)}" stroke="#1e293b" stroke-width="1.1"/>`
        : '';
      const lblAnchorX = Math.max(meanX, sx(rMax)) + 5;
      const repTip = reps.length ? `Replicates: ${reps.map(v => Math.round(v)).join(', ')} TPM` : '';
      return `<g onmousemove="showPlotTip(event,'Mouse ${escAttr(x.Symbol)} (${escAttr(x.Gene_ENS || '')})',['Mean: ${num(x.mean_TPM,1)} TPM (${x.immune ? 'Innate Immune / Nutritional Immunity' : 'Host Tissue Transcript'})','${escAttr(repTip)}'])" onmouseleave="hidePlotTip()">
        <text x="${padL - 8}" y="${(cy + 3.5).toFixed(1)}" text-anchor="end" font-size="10" font-weight="600" fill="#202124">${esc(x.Symbol)}</text>
        <rect x="${padL}" y="${(cy - 6).toFixed(1)}" width="${w.toFixed(1)}" height="12" rx="2.5" fill="${col}" fill-opacity="0.78"/>
        ${rangeWhisker}
        ${repDots}
        <text x="${Math.min(W - 4, lblAnchorX).toFixed(1)}" y="${(cy + 3.3).toFixed(1)}" font-size="9.1" font-family="monospace" fill="#1e293b">${Math.round(x.mean_TPM).toLocaleString()}</text>
      </g>`;
    }).join('');

    document.getElementById('host-top-bars-wrap').innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
      ${ax.bg}
      ${bars}
      ${ax.frame}
    </svg>
    <div class="plot-legend">
      <span class="leg-item"><span class="leg-box" style="background:#c5221f;"></span>Innate Immune / S100 / Chemokine</span>
      <span class="leg-item"><span class="leg-box" style="background:#00709b;"></span>Host Tissue / Metabolic</span>
      <span class="leg-item"><span class="leg-dot" style="background:#111315;"></span>Individual Mouse Runs (n=4) + Min–Max</span>
    </div>`;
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
const LOG_FACT = [0, 0];
function ensureLogFact(maxN) {
  while (LOG_FACT.length <= maxN) {
    const i = LOG_FACT.length;
    LOG_FACT.push(LOG_FACT[i - 1] + Math.log(i));
  }
}
ensureLogFact(6500);
function logChoose(n, k) {
  if (k < 0 || k > n) return -Infinity;
  ensureLogFact(n);
  return LOG_FACT[n] - LOG_FACT[k] - LOG_FACT[n - k];
}
function exactHypergeomTail(k, M, n, N = 6425) {
  if (k <= 0) return 1.0;
  const maxI = Math.min(n, M);
  if (k > maxI) return 0.0;
  ensureLogFact(N);
  const denom = logChoose(N, n);
  const logTerms = [];
  let maxLog = -Infinity;
  for (let i = k; i <= maxI; i++) {
    const lt = logChoose(M, i) + logChoose(N - M, n - i) - denom;
    logTerms.push(lt);
    if (lt > maxLog) maxLog = lt;
  }
  if (!Number.isFinite(maxLog)) return 0.0;
  let acc = 0.0;
  for (let j = 0; j < logTerms.length; j++) acc += Math.exp(logTerms[j] - maxLog);
  const sumP = Math.exp(maxLog + Math.log(acc));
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

  const topBars = rawRes.slice(0, 9);
  if (topBars.length) {
    const maxNlp = Math.max(3.0, Math.ceil(Math.max(...topBars.map(r => -Math.log10(Math.max(1e-50, r.fdr)))) * 1.15));
    const bH = 22, padL = 188, padR = 72, padT = 24, padB = 36;
    const W = 580, H = padT + topBars.length * bH + padB;
    const pw = W - padL - padR, ph = topBars.length * bH;
    const ax = buildSvgAxes({
      padL, padT, pw, ph,
      xMin: 0, xMax: maxNlp, yMin: 0, yMax: topBars.length,
      yTicks: [],
      xLabel: 'Enrichment Significance: −log₁₀(BH FDR)  [dashed = FDR 0.05]'
    });
    const xCut = ax.sx(-Math.log10(0.05));
    const barSvg = topBars.map((r, i) => {
      const cy = padT + (i + 0.5) * bH;
      const nlp = -Math.log10(Math.max(1e-50, r.fdr));
      const bw = Math.max(3, ax.sx(Math.min(maxNlp, nlp)) - padL);
      const isSig = r.fdr <= 0.05;
      const col = isSig ? '#00709b' : '#94a3b8';
      const cleanId = r.id.replace(/^BPS_/, '');
      return `<g onmousemove="showPlotTip(event,'${escAttr(r.id)}',['${escAttr(r.desc)}','Overlap: ${r.k}/${r.M} loci (${r.fold.toFixed(2)}× fold) · Exact p = ${sci(r.p)} · BH FDR = ${sci(r.fdr)}'])" onmouseleave="hidePlotTip()">
        <text x="${padL - 8}" y="${(cy + 3.5).toFixed(1)}" text-anchor="end" font-size="9.5" font-weight="600" fill="#202124">${esc(smartTrunc(cleanId, 26))}</text>
        <rect x="${padL}" y="${(cy - 6.5).toFixed(1)}" width="${bw.toFixed(1)}" height="13" rx="2.5" fill="${col}" fill-opacity="0.88"/>
        <text x="${(padL + bw + 5).toFixed(1)}" y="${(cy + 3.3).toFixed(1)}" font-size="9" font-family="monospace" font-weight="${isSig ? '700' : '500'}" fill="${isSig ? '#0f172a' : '#64748b'}">${r.fold.toFixed(1)}× (${r.k}/${r.M})</text>
      </g>`;
    }).join('');
    document.getElementById('ora-bars-wrap').innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
      ${ax.bg}
      <line x1="${xCut.toFixed(1)}" y1="${padT}" x2="${xCut.toFixed(1)}" y2="${padT + ph}" stroke="#c5221f" stroke-width="1.2" stroke-dasharray="4,3"/>
      <text x="${(xCut + 3).toFixed(1)}" y="${padT - 6}" font-size="8.6" font-weight="700" fill="#c5221f">FDR 0.05</text>
      ${barSvg}
      ${ax.frame}
    </svg>`;
    attachSvgHud('ora-bars-wrap', 'BPS_Batch_Exact_Hypergeometric_ORA', 'Exact One-Sided Hypergeometric ORA (−log10 BH FDR)');
  } else {
    document.getElementById('ora-bars-wrap').innerHTML = '<div class="meta-note">Enter &ge;2 K96243 genes overlapping functional sets to compute exact hypergeometric ORA.</div>';
  }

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
        source: ['# BPS Transcriptome Atlas (v1.5.0) — Reproducible Gene Signature Verification\n',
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
  if (t === 'openfda_drug_labels') return (D.clinical && D.clinical.openfda_labels) || [];
  if (t === 'clinical_trials') return (D.clinical && D.clinical.trials) || [];
  if (t === 'gene_biochemistry_xrefs') {
    return GENES.map(g => {
      const bc = (D.details && D.details[g.Gene] && D.details[g.Gene].biochem) || {};
      return {
        Gene: g.Gene, Legacy_Locus: g.Legacy || null, Symbol: g.Symbol || null, UniProt: g.UniProt || null,
        Reviewed_Status: bc.rev || null, Mass_Da: bc.mass ?? null, EC_Number: g.EC_Number || null,
        Rhea_IDs: bc.rhea || null, Catalytic_Activity: bc.cat || null, Cofactors: bc.cof || null,
        Metabolic_Pathway: bc.path || null, Processing_Summary: bc.proc || null,
        Curated_PMIDs: bc.pmids || null, N_Locus_Specific_PMIDs: bc.n_pm ?? 0, PubMed_Search_URL: bc.pm_url || null
      };
    });
  }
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
    m = p.match(/^([A-Za-z0-9_]+)\s+IS\s+NULL$/i);
    if (m) { if (row[m[1]] !== null && row[m[1]] !== undefined && row[m[1]] !== '') return false; continue; }
    m = p.match(/^([A-Za-z0-9_]+)\s+LIKE\s+'([^']*)'$/i);
    if (m) {
      const needle = m[2].replace(/%/g, '').toLowerCase();
      if (!String(row[m[1]] ?? '').toLowerCase().includes(needle)) return false;
      continue;
    }
    m = p.match(/^([A-Za-z0-9_]+)\s*(>=|<=|!=|<>|=|>|<)\s*(.+)$/);
    if (!m) return false;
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
  if (wherePart && /\b(?:OR|IN|BETWEEN)\b/i.test(wherePart.replace(/'[^']*'/g, ''))) {
    statusEl.innerHTML = '<span style="color:var(--crimson);">Client-side SQL console supports conjunctive <code>AND</code> predicates (<code>=, !=, &lt;, &gt;, &lt;=, &gt;=, LIKE, IS [NOT] NULL</code>); download <code>bps_transcriptome.db</code> for full SQLite <code>OR / IN / JOIN</code> queries.</span>';
    return;
  }
  const src = getSqlVirtualTable(tblName);
  if (!src) {
    statusEl.innerHTML = `<span style="color:var(--crimson);">Table <code>${esc(tblName)}</code> is not bundled in client memory (download <code>bps_transcriptome.db</code> for arbitrary 88-table joins, or query <code>genes</code>, <code>gene_biochemistry_xrefs</code>, <code>samples</code>, <code>studies</code>, <code>schrodinger_mmgbsa_selectivity</code>, <code>qsar_model_benchmarks</code>, <code>sali_activity_cliffs</code>, <code>medchem_descriptors</code>, <code>openfda_drug_labels</code>, <code>clinical_trials</code>, <code>curated_literature</code>, <code>host_directed_targets</code>, <code>resistance_mutations</code>, <code>variant_annotations</code>, <code>_tables</code>).</span>`;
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
    ['api/v1/index.json', 'Release v1.5.0 metadata, denominators & all 88 SQLite table schemas'],
    ['api/v1/genes_compact.json', 'Columnar catalogue of all 6,425 K96243 loci + Target Scorecard & TraDIS essentiality'],
    ['api/v1/genes/BPS_RS26365.json', 'Per-gene static REST endpoint with UniProt biochemistry & PMIDs (all 6,425 genes supported)'],
    ['api/v1/atlas_umap.json', '212 Sample UMAP/PCA + 6 adaptive axes + 18 BioProjects + 3,000 Gene UMAP (12 clusters)'],
    ['api/v1/de_contrasts.json', 'All 6 DESeq2 contrasts across 6,375 quantified genes (38,250 records + per-contrast baseMean)'],
    ['api/v1/enrichment_gsea.json', '2,904 GSEA results with leading-edge genes + 714 ssGSEA scores + unbiased BH-FDR module ORA'],
    ['api/v1/networks_operons.json', 'Co-expression backbone, TF regulatory edges, 2,052 STRING PPIs & 145 genomic islands'],
    ['api/v1/amr_variants.json', '108 AMR-host dual-role profiles, 18 PubMed resistance mutations & 2,558 coding variants'],
    ['api/v1/selectivity_mmgbsa.json', '115 Prime MM-GBSA & human ATP5F1B evaluations + 18 SiteMap pockets + 333 PDBs'],
    ['api/v1/qsar_sali.json', '40 QSAR benchmarks, Tukey tiers, 732 predictions, all 673 SALI cliffs & all 262 MMPA pairs'],
    ['api/v1/clinical_drugs.json', '23 ClinicalTrials.gov studies, 23 openFDA labels, 29 RDKit CNS MPO / eNTRY & QikProp profiles'],
    ['api/v1/openfda_labels.json', '23 official US FDA SPL drug labels, NDA/ANDA/BLA metadata, Boxed Warnings, DailyMed & FAERS'],
    ['api/v1/host_hdt_lit.json', 'Dual-RNA-seq mouse host transcripts, 32 Open Targets HDTs, 60 Reactome & 268 PubMed papers'],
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
  if (m.openfda_labels && document.getElementById('kpi-n-fda')) document.getElementById('kpi-n-fda').textContent = m.openfda_labels.toLocaleString();
  if (m.curated_papers && document.getElementById('kpi-n-lit')) document.getElementById('kpi-n-lit').textContent = m.curated_papers.toLocaleString();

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
