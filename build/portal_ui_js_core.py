#!/usr/bin/env python3
"""portal_ui_js_core.py — Core JavaScript engine for BPS Transcriptome Atlas
(v1.4.0): full-genome hydration, Omni-Search (Cmd+K / /), KaTeX popovers,
contextual guide drawer, universal SVG/Canvas HUD zoom/pan/export/lightbox,
sortable tables, and 3Dmol.js offline docked-pose + 2D C-alpha contact map."""

PORTAL_JS_CORE = r"""
const D = window.BPS_ATLAS_DATA || {};
const OM = window.BPS_OMICS_DATA || {};
const CHEM2D = window.BPS_CHEM2D_SVGS || {};
window.BPS_STRUCT3D_CACHE = window.BPS_STRUCT3D_CACHE || {};

const COLS = (D.genes && D.genes.cols) ? D.genes.cols : [];
const GENES = ((D.genes && D.genes.rows) ? D.genes.rows : []).map((r, idx) => {
  const o = { _idx: idx };
  for (let i = 0; i < COLS.length; i++) o[COLS[i]] = r[i];
  return o;
});

const GENE_MAP = new Map();
const ORDER_MAP = new Map(); // "Chr:Gene_order" -> gene
const GENES_BY_CHR_ORDER = [...GENES].sort((a, b) => {
  const ca = String(a.Chr || '1'), cb = String(b.Chr || '1');
  if (ca !== cb) return ca.localeCompare(cb);
  return (a.Gene_order || a.Start || 0) - (b.Gene_order || b.Start || 0);
});
GENES_BY_CHR_ORDER.forEach((g, i) => { g._chrOrderIdx = i; });

GENES.forEach(g => {
  GENE_MAP.set(String(g.Gene).toUpperCase(), g);
  if (g.Legacy) GENE_MAP.set(String(g.Legacy).toUpperCase(), g);
  if (g.Symbol && !GENE_MAP.has(String(g.Symbol).toUpperCase())) {
    GENE_MAP.set(String(g.Symbol).toUpperCase(), g);
  }
  if (g.Chr && g.Gene_order !== null && g.Gene_order !== undefined) {
    ORDER_MAP.set(`${g.Chr}:${g.Gene_order}`, g);
  }
});
// Register canonical AMR, resistance-mutation, and structural target symbol aliases (e.g. penA -> BPS_RS23870)
((D.amr && D.amr.profile) || []).forEach(r => {
  const g = GENE_MAP.get(String(r.Gene || '').toUpperCase());
  if (!g) return;
  [r.Symbol, r.amrfinder_symbol].forEach(sym => {
    if (sym && !GENE_MAP.has(String(sym).toUpperCase())) GENE_MAP.set(String(sym).toUpperCase(), g);
  });
});
((D.amr && D.amr.resistance_mutations) || []).forEach(r => {
  const g = GENE_MAP.get(String(r.locus_tag || '').toUpperCase());
  if (g && r.gene && !GENE_MAP.has(String(r.gene).toUpperCase())) {
    GENE_MAP.set(String(r.gene).toUpperCase(), g);
  }
});
((D.selectivity && D.selectivity.mmgbsa) || []).forEach(r => {
  const g = GENE_MAP.get(String(r.Gene || '').toUpperCase());
  if (g && r.Target_Symbol && !GENE_MAP.has(String(r.Target_Symbol).toUpperCase())) {
    GENE_MAP.set(String(r.Target_Symbol).toUpperCase(), g);
  }
});

const COND_LABELS = {
  Mouse_Infection: 'Mouse infection (in vivo)',
  Human_Associated: 'Ex-vivo human serum',
  Biofilm: 'Biofilm',
  Stress_Response: 'Stress response (in vitro)',
  Mutant_Study: 'Genetic mutant panel',
  Pure_Bacterial: 'Pure culture (in vitro)',
};
const COND_COLORS = {
  Mouse_Infection: '#c5221f',
  Human_Associated: '#d97706',
  Biofilm: '#00709b',
  Stress_Response: '#7c3aed',
  Mutant_Study: '#0d9488',
  Pure_Bacterial: '#475569',
};
const QC_COLORS = { A: '#137333', B: '#00709b', C: '#b06000', D: '#c5221f' };
const CLUSTER_PALETTE = [
  '#00709b','#137333','#c5221f','#b06000','#7c3aed','#0d9488',
  '#db2777','#2563eb','#65a30d','#ea580c','#4f46e5','#475569'
];

let currentGene = GENE_MAP.get('BPS_RS26365') || GENES[0];
let viewer3d = null;
let active3dPayload = null;
let activeRecModel = null;
let activeLigModel = null;
let activePocketResi = [];
let struct3dReqSeq = 0;
let show3dContacts = true;
let show3dSurface = false;
let show2dContactMap = false;
let spin3dActive = false;
let activeTabId = 'tab-explorer';

function fmtChr(c) {
  const s = String(c || '').trim();
  if (!s) return 'Chr ?';
  if (s === '1' || s.includes('006350')) return 'Chr 1';
  if (s === '2' || s.includes('006351')) return 'Chr 2';
  return s.startsWith('Chr') ? s : ('Chr ' + s);
}
function smartTrunc(v, maxLen = 80) {
  if (v === null || v === undefined || v === '') return '—';
  const s = String(v).trim();
  if (s.length <= maxLen) return s;
  const cut = s.slice(0, maxLen - 1);
  const sp = cut.lastIndexOf(' ');
  return (sp > maxLen * 0.55 ? cut.slice(0, sp) : cut).replace(/[,;:\s]+$/, '') + '…';
}
function shortWindowLbl(w) {
  const s = String(w || '').trim();
  if (!s) return '—';
  if (s.startsWith('Selective')) return 'Selective (≥+3)';
  if (s.startsWith('Moderate')) return 'Moderate (0..+3)';
  if (s.startsWith('Off-target')) return 'Off-target (<0)';
  if (s.toLowerCase().includes('human')) return 'Human Ref';
  return smartTrunc(s, 18);
}
function setupHiDpiCanvas(c, logicalW, logicalH) {
  const dpr = Math.min(2, window.devicePixelRatio || 1);
  if (c.width !== Math.round(logicalW * dpr) || c.height !== Math.round(logicalH * dpr)) {
    c.width = Math.round(logicalW * dpr);
    c.height = Math.round(logicalH * dpr);
  }
  c.dataset.logicalW = String(logicalW);
  c.dataset.logicalH = String(logicalH);
  const ctx = c.getContext('2d');
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  return ctx;
}

/* ---------------- 212-Sample x 6,375-Gene Uint16 Expression Matrix & Stats Engine ---------------- */
let _tpm212Arr = null;
let _tpm212GeneIdx = null;
let _tpm212Scale = 256.0;

function ensureTpm212Decoded() {
  if (_tpm212Arr) return true;
  const src = window.BPS_TPM212_DATA;
  if (!src || !src.b64 || !src.genes) return false;
  _tpm212Scale = src.scale || 256.0;
  _tpm212GeneIdx = new Map();
  src.genes.forEach((g, idx) => _tpm212GeneIdx.set(g, idx));
  const bin = atob(src.b64);
  const bytes = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
  _tpm212Arr = new Uint16Array(bytes.buffer);
  return true;
}

function getGeneSampleLog2Tpm(geneId) {
  if (!ensureTpm212Decoded()) return null;
  const idx = _tpm212GeneIdx.get(geneId);
  if (idx === undefined) return null;
  const nS = window.BPS_TPM212_DATA.n_samples;
  const out = new Float32Array(nS);
  const base = idx * nS;
  for (let j = 0; j < nS; j++) out[j] = _tpm212Arr[base + j] / _tpm212Scale;
  return out;
}

function getGeneSampleValues(geneId, scaleMode = 'log2') {
  const l2 = getGeneSampleLog2Tpm(geneId);
  if (!l2) return null;
  if (scaleMode === 'log2') return l2;
  const out = new Float32Array(l2.length);
  for (let i = 0; i < l2.length; i++) out[i] = Math.max(0, Math.pow(2, l2[i]) - 1);
  return out;
}

function quantileSorted(sorted, q) {
  if (!sorted.length) return 0;
  const pos = (sorted.length - 1) * q;
  const lo = Math.floor(pos), hi = Math.ceil(pos);
  if (lo === hi) return sorted[lo];
  return sorted[lo] + (sorted[hi] - sorted[lo]) * (pos - lo);
}

function computeBoxStats(vals) {
  const clean = Array.from(vals || []).map(Number).filter(Number.isFinite);
  const n = clean.length;
  if (!n) return { n: 0, min: 0, p10: 0, q25: 0, med: 0, q75: 0, p90: 0, max: 0, mean: 0, sd: 0 };
  const s = clean.sort((a, b) => a - b);
  const mean = s.reduce((a, b) => a + b, 0) / n;
  const sd = n > 1 ? Math.sqrt(s.reduce((a, b) => a + (b - mean) ** 2, 0) / (n - 1)) : 0;
  return {
    n,
    min: s[0],
    p10: quantileSorted(s, 0.10),
    q25: quantileSorted(s, 0.25),
    med: quantileSorted(s, 0.50),
    q75: quantileSorted(s, 0.75),
    p90: quantileSorted(s, 0.90),
    max: s[n - 1],
    mean,
    sd
  };
}

function rankVector(arr) {
  const n = arr.length;
  const idx = Array.from({ length: n }, (_, i) => i).sort((a, b) => arr[a] - arr[b]);
  const ranks = new Float64Array(n);
  let i = 0;
  while (i < n) {
    let j = i;
    while (j + 1 < n && arr[idx[j + 1]] === arr[idx[i]]) j++;
    const avgRank = (i + j) / 2 + 1;
    for (let k = i; k <= j; k++) ranks[idx[k]] = avgRank;
    i = j + 1;
  }
  return ranks;
}

function computeRegressionStats(xs, ys) {
  const n = Math.min(xs.length, ys.length);
  if (n < 3) return { n, r: 0, rho: 0, slope: 0, intercept: 0, r2: 0 };
  let mx = 0, my = 0;
  for (let i = 0; i < n; i++) { mx += xs[i]; my += ys[i]; }
  mx /= n; my /= n;
  let sxx = 0, syy = 0, sxy = 0;
  for (let i = 0; i < n; i++) {
    const dx = xs[i] - mx, dy = ys[i] - my;
    sxx += dx * dx; syy += dy * dy; sxy += dx * dy;
  }
  const r = (sxx > 0 && syy > 0) ? (sxy / Math.sqrt(sxx * syy)) : 0;
  const slope = sxx > 0 ? (sxy / sxx) : 0;
  const intercept = my - slope * mx;
  const xsN = xs.length === n ? xs : Array.prototype.slice.call(xs, 0, n);
  const ysN = ys.length === n ? ys : Array.prototype.slice.call(ys, 0, n);
  const rx = rankVector(xsN), ry = rankVector(ysN);
  let mrx = (n + 1) / 2, rxx = 0, ryy = 0, rxy = 0;
  for (let i = 0; i < n; i++) {
    const dx = rx[i] - mrx, dy = ry[i] - mrx;
    rxx += dx * dx; ryy += dy * dy; rxy += dx * dy;
  }
  const rho = (rxx > 0 && ryy > 0) ? (rxy / Math.sqrt(rxx * ryy)) : 0;
  return { n, r, rho, slope, intercept, r2: r * r };
}

/* Exact 9-component additive Target Scorecard breakdown matching build/28_target_scorecard.py */
const SC_COMP_META = [
  { key: 'c_induction', label: 'In-Host Induction', max: 25, color: '#c5221f' },
  { key: 'c_centrality', label: 'Network Centrality', max: 20, color: '#00709b' },
  { key: 'c_virulence', label: 'VFDB Virulence', max: 15, color: '#d97706' },
  { key: 'c_conservation', label: '4-Species Conservation', max: 15, color: '#0d9488' },
  { key: 'c_druggable', label: 'Druggable Family', max: 10, color: '#7c3aed' },
  { key: 'c_essential', label: 'TraDIS Essentiality', max: 10, color: '#137333' },
  { key: 'c_structure', label: '3D Structure / AFDB', max: 8, color: '#2563eb' },
  { key: 'c_access', label: 'Surface / Membrane', max: 7, color: '#0891b2' },
];

function computeScorecardBreakdown(g, w = null) {
  const mx = (D.atlas && D.atlas.scorecard_maxima) ? D.atlas.scorecard_maxima : { host_lfc: 9.8, centrality: 0.36, conservation: 4.0 };
  const wHost = w ? w.host : 1, wEss = w ? w.ess : 1, wVir = w ? w.vir : 1, wCons = w ? w.cons : 1, wAmr = w ? w.amr : 1;
  const c_induction = 25 * (Math.max(0, g.host_log2FC || 0) / (mx.host_lfc || 1)) * wHost;
  const c_centrality = 20 * (Math.max(0, g.Centrality || 0) / (mx.centrality || 1));
  const c_virulence = 15 * (g.Is_Virulence === 1 ? 1 : 0) * wVir;
  const c_conservation = 15 * (Math.max(0, g.Conservation_breadth || 0) / (mx.conservation || 4)) * wCons;
  const c_druggable = 10 * (g.Druggable_Family ? 1 : 0);
  const c_essential = 10 * (g.essential === 1 ? 1 : 0) * wEss;
  const c_structure = 8 * ((g.UniProt || g.PDB) ? 1 : 0);
  const c_access = 7 * (['Surface/secreted', 'Membrane', 'Extracytoplasmic'].includes(g.Accessibility) ? 1 : 0);
  const p_amr = -10 * (g.Is_AMR === 1 ? 1 : 0) * wAmr;
  const isDefault = !w || (wHost === 1 && wEss === 1 && wVir === 1 && wCons === 1 && wAmr === 1);
  const rawSum = c_induction + c_centrality + c_virulence + c_conservation + c_druggable + c_essential + c_structure + c_access + p_amr;
  const total = isDefault && g.Target_Priority !== null && g.Target_Priority !== undefined
    ? Number(g.Target_Priority)
    : Math.max(0, Math.round(rawSum * 10) / 10);
  const tier = isDefault && g.Target_Tier
    ? g.Target_Tier
    : (total > 65 ? 'Top' : (total > 45 ? 'Strong' : (total > 25 ? 'Moderate' : 'Low')));
  return { c_induction, c_centrality, c_virulence, c_conservation, c_druggable, c_essential, c_structure, c_access, p_amr, total, tier };
}

/* Universal Publication SVG Axis, Gridline & Colorbar Generators */
function niceLinearTicks(minVal, maxVal, target = 5) {
  const span = maxVal - minVal;
  if (!(span > 0)) return [minVal];
  const rawStep = span / Math.max(2, target);
  const mag = Math.pow(10, Math.floor(Math.log10(rawStep)));
  const norm = rawStep / mag;
  const step = (norm <= 1.5 ? 1 : (norm <= 3 ? 2 : (norm <= 7 ? 5 : 10))) * mag;
  const first = Math.ceil((minVal - 1e-9) / step) * step;
  const out = [];
  for (let v = first; v <= maxVal + 1e-9 && out.length < 20; v += step) {
    out.push(Math.abs(v) < 1e-9 ? 0 : Number(v.toPrecision(6)));
  }
  return out;
}

function fmtTickVal(v) {
  if (Math.abs(v) >= 1000) return v.toLocaleString();
  if (Number.isInteger(v)) return String(v);
  if (Math.abs(v) >= 10) return v.toFixed(1).replace(/\.0$/, '');
  return v.toFixed(2).replace(/0$/, '').replace(/\.$/, '');
}

function buildSvgAxes({ padL, padT, pw, ph, xMin, xMax, yMin, yMax, xTicks, yTicks, xLabel, yLabel }) {
  const xt = xTicks || niceLinearTicks(xMin, xMax, 5);
  const yt = yTicks || niceLinearTicks(yMin, yMax, 5);
  const sx = v => padL + ((v - xMin) / (xMax - xMin || 1)) * pw;
  const sy = v => padT + ph - ((v - yMin) / (yMax - yMin || 1)) * ph;
  let g = `<rect x="${padL}" y="${padT}" width="${pw}" height="${ph}" fill="#ffffff"/>`;
  xt.forEach(v => {
    const x = sx(v);
    if (x >= padL - 0.5 && x <= padL + pw + 0.5) {
      g += `<line x1="${x.toFixed(1)}" y1="${padT}" x2="${x.toFixed(1)}" y2="${padT + ph}" stroke="#eef1f5" stroke-width="1"/>`;
      g += `<line x1="${x.toFixed(1)}" y1="${padT + ph}" x2="${x.toFixed(1)}" y2="${padT + ph + 4}" stroke="#94a3b8" stroke-width="1"/>`;
      g += `<text x="${x.toFixed(1)}" y="${padT + ph + 15}" text-anchor="middle" font-size="9.8" font-family="monospace" fill="#5f6368">${fmtTickVal(v)}</text>`;
    }
  });
  yt.forEach(v => {
    const y = sy(v);
    if (y >= padT - 0.5 && y <= padT + ph + 0.5) {
      g += `<line x1="${padL}" y1="${y.toFixed(1)}" x2="${padL + pw}" y2="${y.toFixed(1)}" stroke="#eef1f5" stroke-width="1"/>`;
      g += `<line x1="${padL - 4}" y1="${y.toFixed(1)}" x2="${padL}" y2="${y.toFixed(1)}" stroke="#94a3b8" stroke-width="1"/>`;
      g += `<text x="${padL - 7}" y="${(y + 3.3).toFixed(1)}" text-anchor="end" font-size="9.8" font-family="monospace" fill="#5f6368">${fmtTickVal(v)}</text>`;
    }
  });
  const frame = `<rect x="${padL}" y="${padT}" width="${pw}" height="${ph}" fill="none" stroke="#dadce0" stroke-width="1"/>` +
    (xLabel ? `<text x="${(padL + pw / 2).toFixed(1)}" y="${padT + ph + 31}" text-anchor="middle" font-size="10.8" font-weight="600" fill="#202124">${xLabel}</text>` : '') +
    (yLabel ? `<text x="16" y="${(padT + ph / 2).toFixed(1)}" text-anchor="middle" font-size="10.8" font-weight="600" fill="#202124" transform="rotate(-90 16 ${(padT + ph / 2).toFixed(1)})">${yLabel}</text>` : '');
  return { sx, sy, bg: g, frame };
}

function buildSvgColorbar(gradId, x, y, w, h, stops, minLbl, midLbl, maxLbl, titleLbl = '') {
  const defs = `<defs><linearGradient id="${gradId}" x1="0%" y1="0%" x2="100%" y2="0%">` +
    stops.map(([off, col]) => `<stop offset="${off}%" stop-color="${col}"/>`).join('') +
    `</linearGradient></defs>`;
  return `${defs}
    ${titleLbl ? `<text x="${x - 8}" y="${y + h - 1}" text-anchor="end" font-size="9.5" font-weight="600" fill="#475569">${titleLbl}</text>` : ''}
    <rect x="${x}" y="${y}" width="${w}" height="${h}" rx="3" fill="url(#${gradId})" stroke="#cbd5e1" stroke-width="0.8"/>
    <text x="${x}" y="${y + h + 11}" text-anchor="start" font-size="9" font-family="monospace" fill="#5f6368">${minLbl}</text>
    ${midLbl !== null && midLbl !== undefined ? `<text x="${x + w / 2}" y="${y + h + 11}" text-anchor="middle" font-size="9" font-family="monospace" fill="#5f6368">${midLbl}</text>` : ''}
    <text x="${x + w}" y="${y + h + 11}" text-anchor="end" font-size="9" font-family="monospace" fill="#5f6368">${maxLbl}</text>`;
}

function viridisColor(f) {
  const t = Math.max(0, Math.min(1, f));
  // Clean 5-stop Plasma/Viridis scientific sequential ramp (low slate-indigo -> teal -> emerald -> amber -> crimson)
  const stops = [
    [226, 232, 240],
    [56, 189, 248],
    [13, 148, 136],
    [245, 158, 11],
    [197, 34, 31]
  ];
  const p = t * (stops.length - 1);
  const i = Math.min(stops.length - 2, Math.floor(p));
  const u = p - i;
  const a = stops[i], b = stops[i + 1];
  return `rgb(${Math.round(a[0] + (b[0] - a[0]) * u)},${Math.round(a[1] + (b[1] - a[1]) * u)},${Math.round(a[2] + (b[2] - a[2]) * u)})`;
}

function esc(v) {
  if (v === null || v === undefined || v === '') return '—';
  return String(v).replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;').replace(/"/g,'&quot;');
}
function escAttr(v) {
  if (v === null || v === undefined) return '';
  return String(v).replace(/&/g,'&amp;').replace(/"/g,'&quot;').replace(/'/g,'&#39;').replace(/</g,'&lt;').replace(/>/g,'&gt;');
}
function num(v, d = 2) {
  return (v === null || v === undefined || v === '' || Number.isNaN(Number(v))) ? '—' : Number(v).toFixed(d);
}
function sci(v) {
  if (v === null || v === undefined || v === '' || Number.isNaN(Number(v))) return '—';
  const x = Number(v);
  if (x === 0) return '<1e-300';
  if (x >= 0.001 && x < 1000) return x.toFixed(x >= 1 ? 2 : 4);
  return x.toExponential(2);
}
function downloadBlob(content, filename, mime = 'text/csv;charset=utf-8') {
  const blob = new Blob([content], { type: mime });
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a');
  a.href = url;
  a.download = filename;
  document.body.appendChild(a);
  a.click();
  setTimeout(() => { document.body.removeChild(a); URL.revokeObjectURL(url); }, 250);
}
function rowsToCSV(cols, rows) {
  const hdr = cols.map(c => `"${String(c).replace(/"/g,'""')}"`).join(',');
  const body = rows.map(r => cols.map(c => {
    const v = r[c];
    return `"${String(v === null || v === undefined ? '' : v).replace(/"/g,'""')}"`;
  }).join(','));
  return [hdr, ...body].join('\n');
}

/* ---------------- Tab & Subpanel Navigation ---------------- */
function switchTab(tabId, btn, skipHash = false) {
  activeTabId = tabId;
  document.querySelectorAll('main .panel').forEach(p => p.classList.remove('active'));
  document.querySelectorAll('.topbar .nav-tab').forEach(b => b.classList.remove('active'));
  const el = document.getElementById(tabId);
  if (el) el.classList.add('active');
  const b = btn || document.getElementById('btn-' + tabId);
  if (b) b.classList.add('active');
  if (!skipHash) {
    if (tabId === 'tab-explorer' && currentGene) {
      history.replaceState(null, '', '#gene=' + currentGene.Gene);
    } else {
      history.replaceState(null, '', '#tab=' + tabId.replace('tab-', ''));
    }
  }
  if (tabId === 'tab-explorer' && viewer3d) {
    setTimeout(() => { try { viewer3d.resize(); viewer3d.render(); } catch (e) {} }, 40);
  } else if (tabId === 'tab-atlases') {
    renderSampleAtlas();
  } else if (tabId === 'tab-de') {
    renderDePlot();
  } else if (tabId === 'tab-networks') {
    renderNetworkGraph();
  } else if (tabId === 'tab-selectivity') {
    renderSelectivityView();
  } else if (tabId === 'tab-clinical') {
    renderClinicalMedchem();
  } else if (tabId === 'tab-docs') {
    renderFormulaGallery();
  }
}

function switchSub(groupClass, subId, btn) {
  document.querySelectorAll('.subpanel.' + groupClass).forEach(p => p.classList.remove('active'));
  const target = document.getElementById(subId);
  if (target) target.classList.add('active');
  if (btn && btn.parentElement) {
    btn.parentElement.querySelectorAll('.seg-btn').forEach(b => b.classList.remove('active'));
    btn.classList.add('active');
  }
}

function jumpToGene(geneKey, preferredLigand = null) {
  switchTab('tab-explorer', document.getElementById('btn-tab-explorer'), true);
  selectGene(geneKey, preferredLigand);
}

/* ---------------- Universal Table Sorting ---------------- */
const tableSortState = {};
function sortTableBy(tableId, colIdx, mode = 'str') {
  const tbl = document.getElementById(tableId);
  if (!tbl || !tbl.tBodies[0]) return;
  const tbody = tbl.tBodies[0];
  const key = `${tableId}:${colIdx}`;
  const asc = tableSortState[key] === 'desc';
  tableSortState[key] = asc ? 'asc' : 'desc';

  tbl.querySelectorAll('th.sortable').forEach((th, idx) => {
    th.classList.remove('sort-asc', 'sort-desc');
  });
  const ths = tbl.querySelectorAll('thead th');
  if (ths[colIdx]) ths[colIdx].classList.add(asc ? 'sort-asc' : 'sort-desc');

  const rows = Array.from(tbody.rows);
  rows.sort((ra, rb) => {
    const ca = ra.cells[colIdx], cb = rb.cells[colIdx];
    const va = ca ? (ca.getAttribute('data-sort') ?? ca.textContent.trim()) : '';
    const vb = cb ? (cb.getAttribute('data-sort') ?? cb.textContent.trim()) : '';
    if (mode === 'num') {
      const na = parseFloat(String(va).replace(/[^0-9eE.+-]/g, ''));
      const nb = parseFloat(String(vb).replace(/[^0-9eE.+-]/g, ''));
      const fa = Number.isNaN(na) ? (asc ? Infinity : -Infinity) : na;
      const fb = Number.isNaN(nb) ? (asc ? Infinity : -Infinity) : nb;
      return asc ? (fa - fb) : (fb - fa);
    }
    return asc ? String(va).localeCompare(String(vb)) : String(vb).localeCompare(String(va));
  });
  rows.forEach(r => tbody.appendChild(r));
}

/* ---------------- Floating Dark Plot Tooltip & Lightbox ---------------- */
function showPlotTip(evt, headHtml, rowsHtml) {
  const tip = document.getElementById('dyn-plot-tip');
  if (!tip) return;
  tip.innerHTML = `<div class="dt-head">${headHtml}</div>` +
    (Array.isArray(rowsHtml) ? rowsHtml.map(r => `<div class="dt-row">${r}</div>`).join('') : `<div class="dt-row">${rowsHtml}</div>`);
  tip.style.display = 'block';
  const pad = 14;
  let x = evt.clientX + pad;
  let y = evt.clientY + pad;
  const rect = tip.getBoundingClientRect();
  if (x + rect.width > window.innerWidth - 10) x = evt.clientX - rect.width - pad;
  if (y + rect.height > window.innerHeight - 10) y = evt.clientY - rect.height - pad;
  tip.style.left = Math.max(8, x) + 'px';
  tip.style.top = Math.max(8, y) + 'px';
}
function hidePlotTip() {
  const tip = document.getElementById('dyn-plot-tip');
  if (tip) tip.style.display = 'none';
}

/* ---------------- Universal SVG Plot HUD (Zoom, Pan, SVG, 2x PNG, Lightbox) ---------------- */
function attachSvgHud(containerId, exportBaseName, titleText = 'Plot Inspection') {
  const wrap = document.getElementById(containerId);
  if (!wrap) return;
  const svg = wrap.querySelector('svg');
  if (!svg) return;

  const vbAttr = svg.getAttribute('viewBox');
  if (!vbAttr) return;
  const orig = vbAttr.split(/[\s,]+/).map(Number);
  if (orig.length !== 4 || orig.some(Number.isNaN)) return;
  let cur = [...orig];

  const oldHud = wrap.querySelector('.plot-hud-bar');
  if (oldHud) oldHud.remove();

  const bar = document.createElement('div');
  bar.className = 'plot-hud-bar no-print';
  bar.innerHTML = `
    <button type="button" class="plot-hud-btn" data-act="zin" title="Zoom in (or Shift+Scroll)">+</button>
    <button type="button" class="plot-hud-btn" data-act="zout" title="Zoom out">&minus;</button>
    <button type="button" class="plot-hud-btn" data-act="reset" title="Reset 1:1 view">1:1</button>
    <button type="button" class="plot-hud-btn" data-act="svg" title="Download editable vector SVG">SVG</button>
    <button type="button" class="plot-hud-btn" data-act="png" title="Download 2x Retina PNG">PNG</button>
    <button type="button" class="plot-hud-btn" data-act="exp" title="Expand full-screen">⤢</button>
  `;
  wrap.appendChild(bar);

  function applyVb() {
    svg.setAttribute('viewBox', cur.map(v => v.toFixed(2)).join(' '));
    wrap.classList.toggle('is-zoomed', cur[2] < orig[2] * 0.98);
  }
  function zoomFactor(f, cxFrac = 0.5, cyFrac = 0.5) {
    const nw = Math.min(orig[2], Math.max(orig[2] / 8, cur[2] * f));
    const nh = Math.min(orig[3], Math.max(orig[3] / 8, cur[3] * f));
    cur[0] = cur[0] + (cur[2] - nw) * cxFrac;
    cur[1] = cur[1] + (cur[3] - nh) * cyFrac;
    cur[2] = nw; cur[3] = nh;
    cur[0] = Math.max(orig[0], Math.min(orig[0] + orig[2] - cur[2], cur[0]));
    cur[1] = Math.max(orig[1], Math.min(orig[1] + orig[3] - cur[3], cur[1]));
    applyVb();
  }

  bar.addEventListener('click', e => {
    const btn = e.target.closest('.plot-hud-btn');
    if (!btn) return;
    const act = btn.getAttribute('data-act');
    if (act === 'zin') zoomFactor(0.78);
    else if (act === 'zout') zoomFactor(1.28);
    else if (act === 'reset') { cur = [...orig]; applyVb(); }
    else if (act === 'svg') downloadContainerSVG(containerId, exportBaseName + '.svg');
    else if (act === 'png') downloadContainerPNG(containerId, exportBaseName + '.png');
    else if (act === 'exp') openPlotLightbox(containerId, titleText);
  });

  svg.addEventListener('wheel', e => {
    if (!e.shiftKey) return;
    e.preventDefault();
    const r = svg.getBoundingClientRect();
    const fx = r.width ? (e.clientX - r.left) / r.width : 0.5;
    const fy = r.height ? (e.clientY - r.top) / r.height : 0.5;
    zoomFactor(e.deltaY < 0 ? 0.84 : 1.19, fx, fy);
  }, { passive: false });

  svg.addEventListener('dblclick', () => { cur = [...orig]; applyVb(); });

  let dragging = false, sx = 0, sy = 0, svx = 0, svy = 0;
  svg.addEventListener('mousedown', e => {
    if (cur[2] >= orig[2] * 0.99 || e.button !== 0) return;
    dragging = true; sx = e.clientX; sy = e.clientY; svx = cur[0]; svy = cur[1];
    wrap.classList.add('is-panning');
  });
  window.addEventListener('mousemove', e => {
    if (!dragging) return;
    const r = svg.getBoundingClientRect();
    if (!r.width || !r.height) return;
    const dx = ((e.clientX - sx) / r.width) * cur[2];
    const dy = ((e.clientY - sy) / r.height) * cur[3];
    cur[0] = Math.max(orig[0], Math.min(orig[0] + orig[2] - cur[2], svx - dx));
    cur[1] = Math.max(orig[1], Math.min(orig[1] + orig[3] - cur[3], svy - dy));
    applyVb();
  });
  window.addEventListener('mouseup', () => {
    if (dragging) { dragging = false; wrap.classList.remove('is-panning'); }
  });
}

function downloadContainerSVG(containerId, filename) {
  const wrap = document.getElementById(containerId);
  const svg = wrap ? wrap.querySelector('svg') : null;
  if (!svg) return;
  const clone = svg.cloneNode(true);
  clone.setAttribute('xmlns', 'http://www.w3.org/2000/svg');
  const xml = '<?xml version="1.0" encoding="UTF-8"?>\n' + new XMLSerializer().serializeToString(clone);
  downloadBlob(xml, filename, 'image/svg+xml;charset=utf-8');
}

function downloadContainerPNG(containerId, filename) {
  const wrap = document.getElementById(containerId);
  const svg = wrap ? wrap.querySelector('svg') : null;
  if (!svg) return;
  const vb = (svg.getAttribute('viewBox') || '0 0 800 400').split(/[\s,]+/).map(Number);
  const w = vb[2] || 800, h = vb[3] || 400;
  const clone = svg.cloneNode(true);
  clone.setAttribute('xmlns', 'http://www.w3.org/2000/svg');
  clone.setAttribute('width', w * 2);
  clone.setAttribute('height', h * 2);
  const xml = new XMLSerializer().serializeToString(clone);
  const img = new Image();
  const url = URL.createObjectURL(new Blob([xml], { type: 'image/svg+xml;charset=utf-8' }));
  img.onload = () => {
    const c = document.createElement('canvas');
    c.width = w * 2; c.height = h * 2;
    const ctx = c.getContext('2d');
    ctx.fillStyle = '#ffffff';
    ctx.fillRect(0, 0, c.width, c.height);
    ctx.drawImage(img, 0, 0, c.width, c.height);
    URL.revokeObjectURL(url);
    c.toBlob(b => {
      if (!b) return;
      const u2 = URL.createObjectURL(b);
      const a = document.createElement('a');
      a.href = u2; a.download = filename; a.click();
      setTimeout(() => URL.revokeObjectURL(u2), 250);
    }, 'image/png');
  };
  img.src = url;
}

function downloadCanvasPNG(canvasId, filename) {
  const c = document.getElementById(canvasId);
  if (!c) return;
  c.toBlob(b => {
    if (!b) return;
    const u = URL.createObjectURL(b);
    const a = document.createElement('a');
    a.href = u; a.download = filename; a.click();
    setTimeout(() => URL.revokeObjectURL(u), 250);
  }, 'image/png');
}

function openPlotLightbox(containerId, titleText) {
  const wrap = document.getElementById(containerId);
  const svg = wrap ? wrap.querySelector('svg') : null;
  if (!svg) return;
  document.getElementById('lightbox-title').textContent = titleText || 'Plot Inspection';
  const dst = document.getElementById('lightbox-content');
  dst.innerHTML = '';
  const clone = svg.cloneNode(true);
  clone.style.width = '100%';
  clone.style.height = 'auto';
  dst.appendChild(clone);
  document.getElementById('plot-lightbox').classList.add('open');
}
function closePlotLightbox() {
  document.getElementById('plot-lightbox').classList.remove('open');
}

/* ---------------- KaTeX Term Popover & Guide Drawer ---------------- */
function initTermPopovers() {
  const pop = document.getElementById('term-popover');
  let hideTimer = null;

  document.addEventListener('mouseover', e => {
    const t = e.target.closest('[data-term]');
    if (!t) return;
    const key = t.getAttribute('data-term');
    const info = (D.glossary && D.glossary[key]) ? D.glossary[key] : null;
    if (!info) return;
    clearTimeout(hideTimer);
    document.getElementById('pop-cat').textContent = info.cat || '';
    document.getElementById('pop-title').textContent = info.title || '';
    document.getElementById('pop-desc').textContent = info.desc || '';
    const mEl = document.getElementById('pop-math');
    if (info.latex) {
      mEl.style.display = 'block';
      if (window.katex) {
        try { window.katex.render(info.latex, mEl, { displayMode: true, throwOnError: false }); }
        catch (err) { mEl.textContent = info.latex; }
      } else {
        mEl.textContent = info.latex;
      }
    } else {
      mEl.style.display = 'none';
    }
    document.getElementById('pop-thresh').textContent = info.thresh || '';
    const cEl = document.getElementById('pop-cite');
    if (info.cite && info.cite.length === 2) {
      cEl.innerHTML = `<span>Reference</span><a href="${escAttr(info.cite[1])}" target="_blank" rel="noopener">${esc(info.cite[0])} &nearr;</a>`;
    } else {
      cEl.innerHTML = '';
    }
    pop.classList.add('visible');
    const r = t.getBoundingClientRect();
    const pr = pop.getBoundingClientRect();
    let left = r.left;
    let top = r.bottom + 8;
    if (left + pr.width > window.innerWidth - 12) left = window.innerWidth - pr.width - 12;
    if (top + pr.height > window.innerHeight - 12) top = Math.max(10, r.top - pr.height - 8);
    pop.style.left = Math.max(10, left) + 'px';
    pop.style.top = top + 'px';
  });

  document.addEventListener('mouseout', e => {
    if (e.target.closest('[data-term]') || e.target.closest('#term-popover')) {
      hideTimer = setTimeout(() => pop.classList.remove('visible'), 180);
    }
  });
  pop.addEventListener('mouseenter', () => clearTimeout(hideTimer));
  pop.addEventListener('mouseleave', () => pop.classList.remove('visible'));
}

function openGuideDrawer(key) {
  const g = (D.guides && D.guides[key]) ? D.guides[key] : null;
  if (!g) return;
  document.getElementById('drawer-title').textContent = g.title;
  document.getElementById('drawer-body').innerHTML = g.body;
  document.getElementById('drawer-backdrop').classList.add('open');
  document.getElementById('guide-drawer').classList.add('open');
}
function closeGuideDrawer() {
  document.getElementById('drawer-backdrop').classList.remove('open');
  document.getElementById('guide-drawer').classList.remove('open');
}

/* ---------------- Omni-Search (Cmd+K / /) ---------------- */
let currentSuggestions = [];
let activeSugIdx = -1;

function updateSearchSuggestions(raw) {
  const menu = document.getElementById('suggest-menu');
  const q = (raw || '').trim().toLowerCase();
  const items = [];

  if (!q) {
    items.push(
      { label: 'sctN (BPS_RS26365) — #1 T3SS Virulence ATPase (Dscore 1.18, 23 3D poses)', cat: '3D Target', act: () => jumpToGene('BPS_RS26365', 'Ceftazidime') },
      { label: 'penA (BPS_RS23870) — Class-A Beta-Lactamase (3W4P / 9JSE + T147A)', cat: 'AMR & PDB', act: () => jumpToGene('BPS_RS23870', 'Avibactam') },
      { label: 'Ceftazidime — First-line intensive-phase cephalosporin (2D RDKit + FDA)', cat: 'Clinical Drug', act: () => openDrugFromSearch('Ceftazidime') },
      { label: 'Equation F16 — Bacterial vs. Human Mitochondrial ATP5F1B Selectivity', cat: 'KaTeX Formula', act: () => openFormulaFromSearch('F16') },
      { label: 'Sample & Gene 2D UMAP Atlases (212 RNA-seq runs · 12 Clusters)', cat: 'Manifold', act: () => switchTab('tab-atlases') }
    );
  } else {
    // 1. Equations F1..F18
    ((D.formulas) || []).forEach(f => {
      if (f.id.toLowerCase() === q || f.title.toLowerCase().includes(q)) {
        items.push({ label: `${f.id}: ${f.title}`, cat: 'KaTeX Formula', act: () => openFormulaFromSearch(f.id) });
      }
    });
    // 2. Drugs / MedChem
    ((D.clinical && D.clinical.medchem) || []).forEach(m => {
      if (`${m.compound} ${m.chembl_id || ''} ${m.category || ''}`.toLowerCase().includes(q) && items.length < 12) {
        items.push({ label: `${m.compound} (CNS MPO ${num(m.CNS_MPO,2)}, MW ${num(m.MW,1)})`, cat: '2D Drug', act: () => openDrugFromSearch(m.compound) });
      }
    });
    // 3. PDB structures
    ((D.selectivity && D.selectivity.pdb_all) || []).forEach(p => {
      if (p.pdb_id && p.pdb_id.toLowerCase() === q) {
        items.push({ label: `PDB ${p.pdb_id} · ${p.Symbol || p.Gene} (${p.resolution_A || '—'} Å, ${p.bound_ligands || 'apo'})`, cat: 'RCSB PDB', act: () => loadPdbInExplorer(p.Gene, p.pdb_id) });
      }
    });
    // 4. ClinicalTrials & BioProjects & HDT
    ((D.clinical && D.clinical.trials) || []).forEach(t => {
      if (`${t.nct_id} ${t.brief_title}`.toLowerCase().includes(q) && items.length < 14) {
        items.push({ label: `${t.nct_id}: ${smartTrunc(t.brief_title, 68)}`, cat: 'ClinicalTrial', act: () => { switchTab('tab-clinical'); switchSub('clin-sub','clin-trials',document.getElementById('seg-clin-trials')); } });
      }
    });
    ((D.host && D.host.hdt_targets) || []).forEach(h => {
      if (`${h.human_symbol} ${h.mouse_symbol} ${h.known_hdt_drugs || ''}`.toLowerCase().includes(q) && items.length < 15) {
        items.push({ label: `Host HDT: ${h.human_symbol} (${h.known_hdt_drugs || h.functional_role})`, cat: 'Host HDT', act: () => { switchTab('tab-clinical'); switchSub('clin-sub','clin-host',document.getElementById('seg-clin-host')); } });
      }
    });
    // 5. K96243 Genes (exact symbol/locus/legacy first, then substring)
    const exact = GENE_MAP.get(q.toUpperCase());
    if (exact) {
      items.unshift({
        label: `${exact.Symbol || exact.Gene} (${exact.Gene}${exact.Legacy ? ' · '+exact.Legacy : ''}) — ${exact.Product || ''} [Priority ${num(exact.Target_Priority,1)}]`,
        cat: exact.Target_Tier ? `${exact.Target_Tier} Gene` : 'K96243 Gene',
        act: () => jumpToGene(exact.Gene)
      });
    }
    for (let i = 0; i < GENES.length && items.length < 14; i++) {
      const g = GENES[i];
      if (exact && g.Gene === exact.Gene) continue;
      const hay = `${g.Gene} ${g.Legacy||''} ${g.Symbol||''} ${g.Product||''} ${g.UniProt||''} ${g.PDB||''} ${g.EC_Number||''}`.toLowerCase();
      if (hay.includes(q)) {
        items.push({
          label: `${g.Symbol || g.Gene} (${g.Gene}${g.Legacy ? ' · '+g.Legacy : ''}) — ${smartTrunc(g.Product || '', 58)}`,
          cat: g.Target_Tier ? `${g.Target_Tier} (${num(g.Target_Priority,1)})` : 'Gene',
          act: () => jumpToGene(g.Gene)
        });
      }
    }
  }

  currentSuggestions = items.slice(0, 12);
  activeSugIdx = currentSuggestions.length ? 0 : -1;
  if (!currentSuggestions.length) {
    menu.classList.remove('open');
    return;
  }
  menu.innerHTML = currentSuggestions.map((it, idx) =>
    `<div class="sug-row${idx===0?' active':''}" role="option" onmousedown="execSuggestion(${idx})">
      <span>${esc(it.label)}</span>
      <span class="sug-cat">${esc(it.cat)}</span>
    </div>`
  ).join('');
  menu.classList.add('open');
}

function execSuggestion(idx) {
  const it = currentSuggestions[idx];
  document.getElementById('suggest-menu').classList.remove('open');
  if (it && it.act) it.act();
}

function handleSearchKey(e) {
  const menu = document.getElementById('suggest-menu');
  if (e.key === 'Escape') { menu.classList.remove('open'); e.target.blur(); return; }
  if (!currentSuggestions.length) return;
  if (e.key === 'ArrowDown') {
    e.preventDefault();
    activeSugIdx = (activeSugIdx + 1) % currentSuggestions.length;
  } else if (e.key === 'ArrowUp') {
    e.preventDefault();
    activeSugIdx = (activeSugIdx - 1 + currentSuggestions.length) % currentSuggestions.length;
  } else if (e.key === 'Enter') {
    e.preventDefault();
    execSuggestion(Math.max(0, activeSugIdx));
    return;
  } else {
    return;
  }
  Array.from(menu.children).forEach((el, i) => el.classList.toggle('active', i === activeSugIdx));
}

function openDrugFromSearch(cmpdName) {
  switchTab('tab-clinical');
  switchSub('clin-sub', 'clin-drugs', document.getElementById('seg-clin-drugs'));
  selectClinicalDrug(cmpdName);
}
function openFormulaFromSearch(eqId) {
  switchTab('tab-docs');
  switchSub('doc-sub', 'doc-eq', document.getElementById('seg-doc-eq'));
  renderFormulaGallery();
  setTimeout(() => {
    const el = document.getElementById('fcard-' + eqId);
    if (el) el.scrollIntoView({ behavior: 'smooth', block: 'center' });
  }, 60);
}
function loadPdbInExplorer(geneId, pdbId) {
  jumpToGene(geneId);
  setTimeout(() => {
    const sel = document.getElementById('mol3d-struct-sel');
    if (sel) {
      for (const opt of sel.options) {
        if (opt.value.includes(pdbId)) { sel.value = opt.value; onChange3DStructure(); break; }
      }
    }
  }, 120);
}

/* ---------------- Offline 3D Chunk Loader & 3Dmol.js Docked-Pose Engine ---------------- */
const pendingStructLoads = {};
function loadBundledStructChunk(key) {
  if (window.BPS_STRUCT3D_CACHE && window.BPS_STRUCT3D_CACHE[key]) {
    return Promise.resolve(window.BPS_STRUCT3D_CACHE[key]);
  }
  if (pendingStructLoads[key]) return pendingStructLoads[key];
  pendingStructLoads[key] = new Promise((resolve, reject) => {
    const s = document.createElement('script');
    s.src = `struct3d/${encodeURIComponent(key)}.js`;
    s.onload = () => {
      delete pendingStructLoads[key];
      if (window.BPS_STRUCT3D_CACHE && window.BPS_STRUCT3D_CACHE[key]) resolve(window.BPS_STRUCT3D_CACHE[key]);
      else reject(new Error('Chunk loaded without key ' + key));
    };
    s.onerror = () => { delete pendingStructLoads[key]; reject(new Error('Failed to load struct3d/' + key + '.js')); };
    document.head.appendChild(s);
  });
  return pendingStructLoads[key];
}

function populate3DControlsForGene(g, det, preferredLigand = null) {
  const sSel = document.getElementById('mol3d-struct-sel');
  const pSel = document.getElementById('mol3d-pose-sel');
  if (!sSel || !pSel) return;

  const mf = D.struct3d_manifest || {};
  const g2k = mf.gene_to_key || {};
  const p2k = mf.pdb_to_key || {};
  const u2k = mf.uniprot_to_key || {};
  const opts = [];
  const seenVals = new Set();
  const pushOpt = (val, lbl) => {
    if (!seenVals.has(val)) { seenVals.add(val); opts.push({ val, lbl }); }
  };

  if (g2k[g.Gene]) {
    const bKey = g2k[g.Gene];
    pushOpt(`bundled:${bKey}`, `Offline 3D: ${g.Symbol || bKey}`);
  }
  if (det.pdb_structures && det.pdb_structures.length) {
    det.pdb_structures.forEach(p => {
      if (p2k[p.pdb_id]) {
        pushOpt(`bundled:${p2k[p.pdb_id]}`, `Offline PDB: ${p.pdb_id} (${p.bound_ligands || (p.resolution_A ? p.resolution_A + ' Å' : 'X-ray')})`);
      } else {
        pushOpt(`rcsb:${p.pdb_id}`, `RCSB PDB: ${p.pdb_id} (${p.resolution_A || '—'} Å${p.bound_ligands ? ' · ' + smartTrunc(p.bound_ligands, 14) : ''})`);
      }
    });
  } else if (g.PDB) {
    g.PDB.split(';').map(x => x.trim()).filter(Boolean).slice(0, 5).forEach(pid => {
      if (p2k[pid]) pushOpt(`bundled:${p2k[pid]}`, `Offline PDB: ${pid}`);
      else pushOpt(`rcsb:${pid}`, `RCSB PDB: ${pid}`);
    });
  }
  if (g.UniProt && g.UniProt !== 'Q63P43') {
    const up = g.UniProt.split(';')[0].trim();
    if (u2k[up]) {
      pushOpt(`bundled:${u2k[up]}`, `Offline AlphaFold: AF-${up}`);
    } else if (!opts.some(o => o.lbl.includes(up))) {
      pushOpt(`afdb:${up}`, `AlphaFold DB: AF-${up}-F1`);
    }
  }
  pushOpt(`bundled:ATP5F1B_human`, `Human Counter-Screen: ATP5F1B`);

  sSel.innerHTML = opts.map(o => `<option value="${escAttr(o.val)}">${esc(o.lbl)}</option>`).join('');
  sSel.dataset.prefLig = preferredLigand || '';
  onChange3DStructure();
}

function clearViewerWithMessage(msgHtml, hudTxt) {
  active3dPayload = null;
  activeRecModel = null;
  activeLigModel = null;
  activePocketResi = [];
  if (viewer3d) {
    try { viewer3d.clear(); viewer3d.render(); } catch (e) {}
    viewer3d = null;
  }
  const canvasEl = document.getElementById('mol3d-canvas');
  const hud = document.getElementById('mol3d-hud');
  if (canvasEl) {
    canvasEl.innerHTML = `<div style="padding:28px 26px;color:#cbd5e1;font-size:0.82rem;line-height:1.65;max-width:560px;">${msgHtml}</div>`;
  }
  if (hud) hud.textContent = hudTxt || 'Structure Notice';
}

function onChange3DStructure() {
  const sSel = document.getElementById('mol3d-struct-sel');
  const pSel = document.getElementById('mol3d-pose-sel');
  const hud = document.getElementById('mol3d-hud');
  const canvasEl = document.getElementById('mol3d-canvas');
  if (!sSel || !canvasEl) return;

  const reqId = ++struct3dReqSeq;

  if (currentGene && currentGene.UniProt === 'Q63P43' && (!sSel.value || sSel.value.startsWith('afdb:'))) {
    pSel.style.display = 'none';
    clearViewerWithMessage(
      '<strong>Q63P43 (tssM, 1,302 aa)</strong> exceeds the 1,280-residue bacterial TrEMBL single-chain cutoff in AlphaFold DB v6. Inspect its InterPro domain architecture in the dual biological track above, or switch the dropdown above to <strong>Human Counter-Screen: ATP5F1B</strong> / another locus.',
      'tssM (Q63P43 · 1,302 aa — exceeds AFDB 1,280-aa cutoff)'
    );
    return;
  }

  const val = sSel.value || '';
  const prefLig = sSel.dataset.prefLig || '';
  sSel.dataset.prefLig = '';

  if (val.startsWith('bundled:')) {
    const key = val.slice(8);
    hud.textContent = `Loading offline 3D coordinates (${key})...`;
    loadBundledStructChunk(key).then(payload => {
      if (reqId !== struct3dReqSeq) return;
      active3dPayload = payload;
      const poseNames = Object.keys(payload.poses || {});
      if (poseNames.length) {
        pSel.style.display = '';
        pSel.innerHTML = `<option value="NONE">Receptor Only (Apo / Cartoon)</option>` +
          poseNames.map(cn => {
            const po = payload.poses[cn];
            const tag = po.ddg_human !== null && po.ddg_human !== undefined
              ? `ΔΔG ${po.ddg_human >= 0 ? '+' : ''}${po.ddg_human.toFixed(1)}`
              : `Glide ${po.dock.toFixed(2)}`;
            return `<option value="${escAttr(cn)}">Pose: ${esc(cn)} (${tag})</option>`;
          }).join('');
        pSel.value = (prefLig && payload.poses[prefLig]) ? prefLig : poseNames[0];
      } else {
        pSel.innerHTML = '<option value="NONE">Co-Crystal / Receptor</option>';
        pSel.style.display = 'none';
      }
      refresh3DScene();
      if (show2dContactMap) draw2DContactCanvas();
    }).catch(err => {
      if (reqId !== struct3dReqSeq) return;
      clearViewerWithMessage(`Could not load offline 3D bundle <code>${esc(key)}</code>: ${esc(err.message)}`, 'Offline bundle error');
    });
  } else if (val.startsWith('rcsb:')) {
    const pdbId = val.slice(5);
    pSel.style.display = 'none';
    hud.textContent = `Fetching RCSB PDB ${pdbId}...`;
    fetch(`https://files.rcsb.org/download/${pdbId}.pdb`)
      .then(r => r.ok ? r.text().then(t => ({ txt: t, fmt: 'pdb' })) : Promise.reject())
      .catch(() => fetch(`https://files.rcsb.org/download/${pdbId}.cif`).then(r2 => {
        if (!r2.ok) throw new Error('HTTP ' + r2.status);
        return r2.text().then(t => ({ txt: t, fmt: 'cif' }));
      }))
      .then(({ txt, fmt }) => {
        if (reqId !== struct3dReqSeq) return;
        active3dPayload = {
          key: pdbId, symbol: (currentGene && currentGene.Symbol) || pdbId,
          accession: pdbId, source: 'pdb', format: fmt,
          pocket: `RCSB ${pdbId}`, pdb: txt,
          ca: fmt === 'pdb' ? parseCaFromPdb(txt) : [], poses: {}
        };
        refresh3DScene();
        if (show2dContactMap) draw2DContactCanvas();
      }).catch(() => {
        if (reqId !== struct3dReqSeq) return;
        clearViewerWithMessage(
          `External RCSB download for <strong>${esc(pdbId)}</strong> was blocked or offline. Select an <strong>Offline 3D / Offline PDB</strong> option in the structure menu above or open <a href="https://www.rcsb.org/structure/${encodeURIComponent(pdbId)}" target="_blank" rel="noopener" style="color:#38bdf8;">RCSB ${esc(pdbId)} &nearr;</a>.`,
          `Offline / RCSB ${pdbId} unreachable`
        );
      });
  } else if (val.startsWith('afdb:')) {
    const up = val.slice(5);
    pSel.style.display = 'none';
    hud.textContent = `Fetching AlphaFold AF-${up}-F1...`;
    fetch(`https://alphafold.ebi.ac.uk/files/AF-${up}-F1-model_v6.pdb`)
      .then(r => r.ok ? r.text().then(t => ({ txt: t, fmt: 'pdb' })) : Promise.reject())
      .catch(() => fetch(`https://alphafold.ebi.ac.uk/files/AF-${up}-F1-model_v4.pdb`).then(r2 => r2.ok ? r2.text().then(t => ({ txt: t, fmt: 'pdb' })) : Promise.reject()))
      .catch(() => fetch(`https://alphafold.ebi.ac.uk/api/prediction/${up}`).then(r3 => r3.ok ? r3.json() : Promise.reject()).then(arr => {
        const entry = Array.isArray(arr) ? arr[0] : null;
        if (entry && entry.pdbUrl) return fetch(entry.pdbUrl).then(r4 => r4.text()).then(t => ({ txt: t, fmt: 'pdb' }));
        if (entry && entry.cifUrl) return fetch(entry.cifUrl).then(r5 => r5.text()).then(t => ({ txt: t, fmt: 'cif' }));
        throw new Error('No AFDB entry');
      }))
      .then(({ txt, fmt }) => {
        if (reqId !== struct3dReqSeq) return;
        active3dPayload = {
          key: up, symbol: (currentGene && currentGene.Symbol) || up,
          accession: up, source: 'alphafold', format: fmt,
          pocket: `AlphaFold ${up}`, pdb: txt,
          ca: fmt === 'pdb' ? parseCaFromPdb(txt) : [], poses: {}
        };
        refresh3DScene();
        if (show2dContactMap) draw2DContactCanvas();
      }).catch(() => {
        if (reqId !== struct3dReqSeq) return;
        const hasPdb = currentGene && currentGene.PDB;
        clearViewerWithMessage(
          hasPdb
            ? `UniProt accession <strong>${esc(up)}</strong> has no separate AlphaFold DB monomer entry, as this locus is experimentally resolved in RCSB PDB (<strong>${esc(currentGene.PDB)}</strong>). Select an <strong>Offline 3D / PDB</strong> crystal structure from the top-left menu.`
            : `AlphaFold DB coordinate fetch for <strong>${esc(up)}</strong> was unavailable or blocked offline. Open <a href="https://alphafold.ebi.ac.uk/entry/${encodeURIComponent(up)}" target="_blank" rel="noopener" style="color:#38bdf8;">AlphaFold DB (${esc(up)}) &nearr;</a>.`,
          hasPdb ? `${up} covered by X-ray PDB (${currentGene.PDB.split(';')[0]})` : `No AlphaFold structure loaded for ${up}`
        );
      });
  }
}

function parseCaFromPdb(txt) {
  const out = [];
  const seen = new Set();
  const lines = (txt || '').split('\n');
  for (let i = 0; i < lines.length; i++) {
    const ln = lines[i];
    if (!ln.startsWith('ATOM  ') || ln.slice(12, 16).trim() !== 'CA') continue;
    const rn = parseInt(ln.slice(22, 26).trim(), 10);
    if (Number.isNaN(rn) || seen.has(rn)) continue;
    seen.add(rn);
    out.push([rn, ln.slice(17, 20).trim(), parseFloat(ln.slice(30, 38)), parseFloat(ln.slice(38, 46)), parseFloat(ln.slice(46, 54)), parseFloat(ln.slice(60, 66)) || 80]);
  }
  return out;
}

function ensureViewer3D() {
  const el = document.getElementById('mol3d-canvas');
  if (!el || typeof $3Dmol === 'undefined') return null;
  if (!viewer3d || !el.querySelector('canvas')) {
    el.innerHTML = '';
    viewer3d = $3Dmol.createViewer(el, { backgroundColor: '#111315', antialias: true });
  }
  return viewer3d;
}

function refresh3DScene() {
  const v = ensureViewer3D();
  const hud = document.getElementById('mol3d-hud');
  const leg = document.getElementById('mol3d-legend');
  if (!v || !active3dPayload || !active3dPayload.pdb) return;

  try {
    v.clear();
    v.removeAllShapes();
    v.removeAllSurfaces();
    v.removeAllLabels();

    const p = active3dPayload;
    const fmt = p.format || 'pdb';
    const recModel = v.addModel(p.pdb, fmt);
    activeRecModel = recModel;
    activeLigModel = null;

    const colMode = document.getElementById('mol3d-color').value;
    const det = (D.details && currentGene && D.details[currentGene.Gene]) ? D.details[currentGene.Gene] : {};
    const domains = det.interpro || [];
    const domColors = ['#0ea5e9', '#10b981', '#f59e0b', '#a855f7', '#ec4899', '#14b8a6'];

    const poseSelEl = document.getElementById('mol3d-pose-sel');
    const poseKey = (poseSelEl && poseSelEl.style.display !== 'none') ? poseSelEl.value : 'NONE';
    const pose = (p.poses && poseKey && poseKey !== 'NONE') ? p.poses[poseKey] : null;

    if (colMode === 'plddt') {
      if (p.source === 'pdb') {
        recModel.setStyle({ hetflag: false }, {
          cartoon: {
            colorfunc: a => a.b <= 20 ? '#0053d6' : (a.b <= 38 ? '#65cbf3' : (a.b <= 55 ? '#ffdb13' : '#ff7d45'))
          }
        });
      } else {
        recModel.setStyle({ hetflag: false }, {
          cartoon: {
            colorfunc: a => a.b >= 90 ? '#0053d6' : (a.b >= 70 ? '#65cbf3' : (a.b >= 50 ? '#ffdb13' : '#ff7d45'))
          }
        });
      }
    } else if (colMode === 'domain' && domains.length) {
      recModel.setStyle({ hetflag: false }, { cartoon: { color: '#475569' } });
      domains.slice(0, 6).forEach((d, idx) => {
        if (d.start_pos && d.end_pos) {
          const range = [];
          for (let r = d.start_pos; r <= d.end_pos; r++) range.push(r);
          recModel.setStyle({ hetflag: false, resi: range }, { cartoon: { color: domColors[idx % domColors.length] } });
        }
      });
    } else if (colMode === 'pocket') {
      recModel.setStyle({ hetflag: false }, { cartoon: { color: '#3b4758', opacity: 0.85 } });
    } else {
      recModel.setStyle({ hetflag: false }, { cartoon: { color: 'spectrum' } });
    }

    // Show crystallographic HETATM ligands when no separate Glide SDF pose is overlaid
    if (!pose) {
      recModel.setStyle({ hetflag: true }, {
        stick: { radius: 0.22, colorscheme: 'greenCarbon' },
        sphere: { scale: 0.24, colorscheme: 'greenCarbon' }
      });
    } else {
      recModel.setStyle({ hetflag: true }, {});
    }

    let pocketResNums = [];
    if (pose && pose.contacts && pose.contacts.length) {
      pocketResNums = pose.contacts;
    } else if (det.sitemap && det.sitemap[0] && det.sitemap[0].Pocket_Residues && p.key !== 'ATP5F1B_human') {
      pocketResNums = (det.sitemap[0].Pocket_Residues.match(/\d+/g) || []).map(Number);
    }
    activePocketResi = pocketResNums;

    // IMPORTANT: 3Dmol GLModel uses setStyle(sel, style, add=true) to overlay sticks onto cartoon
    if (pocketResNums.length && (show3dContacts || colMode === 'pocket')) {
      recModel.setStyle(
        { hetflag: false, resi: pocketResNums },
        { stick: { radius: 0.14, colorscheme: 'orangeCarbon' } },
        true
      );
    }

    if (pose && pose.sdf) {
      const ligModel = v.addModel(pose.sdf, 'sdf');
      activeLigModel = ligModel;
      ligModel.setStyle({}, {
        stick: { radius: 0.25, colorscheme: 'greenCarbon' },
        sphere: { scale: 0.27, colorscheme: 'greenCarbon' }
      });
      if (show3dContacts && pose.hbonds && pose.hbonds.length) {
        pose.hbonds.forEach(hb => {
          v.addCylinder({
            start: { x: hb[0], y: hb[1], z: hb[2] },
            end: { x: hb[3], y: hb[4], z: hb[5] },
            radius: 0.065,
            color: '#ef4444',
            dashed: true,
            fromCap: 1,
            toCap: 1
          });
          v.addLabel(`${hb[6]} (${hb[7]}Å)`, {
            position: { x: hb[3], y: hb[4], z: hb[5] },
            fontSize: 10.5,
            fontColor: '#fde68a',
            backgroundColor: 'rgba(17,19,21,0.78)',
            borderThickness: 0
          });
        });
      }
    }

    if (show3dSurface) {
      const surfSel = pocketResNums.length
        ? { model: recModel, hetflag: false, resi: pocketResNums }
        : { model: recModel, hetflag: false };
      v.addSurface($3Dmol.SurfaceType.VDW, { opacity: 0.56, color: '#38bdf8' }, surfSel);
    }

    if (leg) {
      const confBadge = p.source === 'pdb'
        ? `<span><i class="swatch" style="background:#0053d6;"></i>B-factor &le;20 &Aring;&sup2;</span><span><i class="swatch" style="background:#65cbf3;"></i>20&ndash;38</span><span><i class="swatch" style="background:#ffdb13;"></i>38&ndash;55</span>`
        : `<span><i class="swatch" style="background:#0053d6;"></i>pLDDT &ge;90</span><span><i class="swatch" style="background:#65cbf3;"></i>70&ndash;90</span><span><i class="swatch" style="background:#ffdb13;"></i>50&ndash;70</span>`;
      leg.innerHTML = `${confBadge}<span><i class="swatch" style="background:#10b981;"></i>Docked / Co-Crystal Ligand</span><span><i class="swatch" style="background:#f59e0b;"></i>4.5 &Aring; Pocket Shell</span><span><i class="swatch" style="background:#ef4444;"></i>Polar H-Bond (&le;3.5 &Aring;)</span>`;
    }

    v.resize();
    if (pose && activeLigModel) {
      if (pocketResNums.length >= 3) {
        v.zoomTo({ model: recModel, resi: pocketResNums }, 0);
        v.zoom(0.86);
      } else {
        v.zoomTo({ model: activeLigModel }, 0);
        v.zoom(0.65);
      }
      const mmTxt = pose.mmgbsa !== null ? ` · MM-GBSA ${pose.mmgbsa} kcal/mol` : '';
      const ddgTxt = (pose.ddg_human !== null && pose.ddg_human !== undefined)
        ? ` · ΔΔG vs ATP5F1B ${pose.ddg_human >= 0 ? '+' : ''}${pose.ddg_human} kcal/mol`
        : '';
      hud.textContent = `${p.symbol} (${p.accession}) + ${poseKey} · Glide ${pose.dock}${mmTxt}${ddgTxt}`;
    } else {
      v.zoomTo({ model: recModel }, 0);
      const aaCnt = (p.ca && p.ca.length) ? ` · ${p.ca.length} aa` : '';
      hud.textContent = `${p.symbol} (${p.accession}) · ${smartTrunc(p.pocket || p.source, 54)}${aaCnt}`;
    }
    v.spin(spin3dActive ? 'y' : false);
    v.render();
  } catch (err) {
    console.error('3Dmol scene error:', err);
    if (hud) hud.textContent = '3D scene notice: ' + err.message;
  }
}

function zoomToPocket3D() {
  if (!viewer3d || !active3dPayload) return;
  if (activeLigModel && activePocketResi.length >= 3 && activeRecModel) {
    viewer3d.zoomTo({ model: activeRecModel, resi: activePocketResi }, 360);
  } else if (activeLigModel) {
    viewer3d.zoomTo({ model: activeLigModel }, 360);
  } else if (active3dPayload.center) {
    const [x, y, z] = active3dPayload.center;
    viewer3d.zoomTo({ within: { distance: 11, sel: { x, y, z } } }, 360);
  } else if (activePocketResi.length && activeRecModel) {
    viewer3d.zoomTo({ model: activeRecModel, resi: activePocketResi }, 360);
  } else if (activeRecModel) {
    viewer3d.zoomTo({ model: activeRecModel, hetflag: true }, 360);
  }
  viewer3d.render();
}
function resetFull3D() {
  if (!viewer3d) return;
  viewer3d.zoomTo(activeRecModel ? { model: activeRecModel } : {}, 340);
  viewer3d.render();
}
function toggleContacts3D() {
  show3dContacts = !show3dContacts;
  document.getElementById('btn-3d-contacts').classList.toggle('active-vp', show3dContacts);
  refresh3DScene();
}
function toggleSurface3D() {
  show3dSurface = !show3dSurface;
  document.getElementById('btn-3d-surf').classList.toggle('active-vp', show3dSurface);
  refresh3DScene();
}
function toggleSpin3D() {
  spin3dActive = !spin3dActive;
  document.getElementById('btn-3d-spin').classList.toggle('active-vp', spin3dActive);
  if (viewer3d) viewer3d.spin(spin3dActive ? 'y' : false);
}
function toggleTheatre3D() {
  const wb = document.getElementById('explorer-workbench');
  wb.classList.toggle('theatre');
  document.getElementById('btn-3d-expand').classList.toggle('active-vp', wb.classList.contains('theatre'));
  setTimeout(() => { if (viewer3d) { viewer3d.resize(); viewer3d.render(); } }, 200);
}
function loadHumanCounterScreen3D() {
  const sSel = document.getElementById('mol3d-struct-sel');
  const curLig = document.getElementById('mol3d-pose-sel').value;
  sSel.dataset.prefLig = (curLig && curLig !== 'NONE') ? curLig : 'Ceftazidime';
  sSel.value = 'bundled:ATP5F1B_human';
  onChange3DStructure();
}
function download3DPNG() {
  if (!viewer3d) return;
  const uri = viewer3d.pngURI();
  const a = document.createElement('a');
  a.href = uri;
  a.download = `BPS_3D_${active3dPayload ? active3dPayload.symbol : 'structure'}.png`;
  a.click();
}
function downloadActivePoseSDF() {
  if (!active3dPayload) return;
  const pk = document.getElementById('mol3d-pose-sel').value;
  if (active3dPayload.poses && active3dPayload.poses[pk]) {
    downloadBlob(active3dPayload.poses[pk].sdf, `${active3dPayload.symbol}_${pk}_GlideSP.sdf`, 'chemical/x-mdl-sdfile');
  } else {
    downloadBlob(active3dPayload.pdb, `${active3dPayload.symbol}_${active3dPayload.accession}.pdb`, 'chemical/x-pdb');
  }
}

/* ---------------- 2D C-alpha Contact Matrix Overlay ---------------- */
function toggleContactMap2D() {
  show2dContactMap = !show2dContactMap;
  document.getElementById('contact-hud').classList.toggle('open', show2dContactMap);
  document.getElementById('btn-3d-2dmap').classList.toggle('active-vp', show2dContactMap);
  if (show2dContactMap) draw2DContactCanvas();
}
function draw2DContactCanvas() {
  const c = document.getElementById('contact-canvas');
  if (!c || !active3dPayload || !active3dPayload.ca || !active3dPayload.ca.length) return;
  const ca = active3dPayload.ca;
  const n = ca.length;
  document.getElementById('contact-max-lbl').textContent = `${n} aa`;
  const ctx = c.getContext('2d');
  const W = c.width, H = c.height;
  const img = ctx.createImageData(W, H);
  const data = img.data;
  for (let py = 0; py < H; py++) {
    const i = Math.min(n - 1, Math.floor((py / H) * n));
    const xi = ca[i][2], yi = ca[i][3], zi = ca[i][4];
    for (let px = 0; px < W; px++) {
      const j = Math.min(n - 1, Math.floor((px / W) * n));
      const dx = xi - ca[j][2], dy = yi - ca[j][3], dz = zi - ca[j][4];
      const dist = Math.sqrt(dx * dx + dy * dy + dz * dz);
      const off = (py * W + px) * 4;
      if (dist <= 8.0) {
        data[off] = 18; data[off + 1] = 191; data[off + 2] = 169; data[off + 3] = 255;
      } else if (dist <= 16.0) {
        const f = 1 - (dist - 8) / 8;
        data[off] = Math.round(18 * f + 19 * (1 - f));
        data[off + 1] = Math.round(130 * f + 45 * (1 - f));
        data[off + 2] = Math.round(155 * f + 64 * (1 - f));
        data[off + 3] = 255;
      } else if (dist <= 24.0) {
        data[off] = 22; data[off + 1] = 32; data[off + 2] = 44; data[off + 3] = 255;
      } else {
        data[off] = 15; data[off + 1] = 17; data[off + 2] = 21; data[off + 3] = 255;
      }
    }
  }
  ctx.putImageData(img, 0, 0);
}
function handleContactCanvasClick(e) {
  if (!viewer3d || !active3dPayload || !active3dPayload.ca || !active3dPayload.ca.length) return;
  const r = e.target.getBoundingClientRect();
  const frac = Math.max(0, Math.min(1, (e.clientX - r.left) / r.width));
  const idx = Math.min(active3dPayload.ca.length - 1, Math.floor(frac * active3dPayload.ca.length));
  const resnum = active3dPayload.ca[idx][0];
  viewer3d.zoomTo({ resi: resnum }, 350);
  viewer3d.render();
}
"""
