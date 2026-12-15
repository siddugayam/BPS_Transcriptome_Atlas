#!/usr/bin/env python3
"""portal_ui_css.py — Clean, high-craft scientific workbench CSS stylesheet for
BPS Transcriptome Atlas (v1.4.0), matching miRBioGenAtlas visual precision."""

PORTAL_CSS = r"""
  :root {
    --bg: #ffffff;
    --canvas: #f8f9fa;
    --surface: #ffffff;
    --subtle: #f1f3f5;
    --ink: #202124;
    --ink-2: #5f6368;
    --ink-3: #80868b;
    --line: #dadce0;
    --line-soft: #ebeef2;
    --accent: #00709b;
    --accent-dark: #00587c;
    --accent-soft: rgba(0, 112, 155, 0.08);
    --crimson: #c5221f;
    --crimson-soft: rgba(197, 34, 31, 0.09);
    --amber: #b06000;
    --amber-soft: rgba(176, 96, 0, 0.10);
    --emerald: #137333;
    --emerald-soft: rgba(19, 115, 51, 0.10);
    --sans: -apple-system, BlinkMacSystemFont, "SF Pro Text", "Inter", "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
    --mono: "SF Mono", "JetBrains Mono", ui-monospace, Menlo, Consolas, monospace;
    --z-topbar: 40;
    --z-dropdown: 60;
    --z-drawer: 95;
    --z-lightbox: 120;
    --z-tooltip: 150;
  }
  * { box-sizing: border-box; }
  html {
    -webkit-font-smoothing: antialiased;
    -moz-osx-font-smoothing: grayscale;
    scroll-behavior: smooth;
  }
  body {
    margin: 0;
    font-family: var(--sans);
    background: var(--bg);
    color: var(--ink);
    font-size: 0.875rem;
    line-height: 1.54;
  }
  .skip-link {
    position: absolute;
    left: -9999px;
    top: 6px;
    z-index: 200;
    background: var(--ink);
    color: #ffffff;
    padding: 8px 14px;
    border-radius: 8px;
    font-weight: 600;
    text-decoration: none;
  }
  .skip-link:focus { left: 12px; }
  :focus-visible {
    outline: 2px solid var(--accent);
    outline-offset: 2px;
  }
  .wrap { max-width: 1500px; margin: 0 auto; padding: 0 24px; }
  @media (max-width: 640px) {
    .wrap { padding: 0 14px; }
    input, select, textarea { font-size: 16px !important; }
  }

  /* Top Sticky Navigation Bar */
  .topbar {
    position: sticky;
    top: 0;
    z-index: var(--z-topbar);
    background: rgba(255, 255, 255, 0.94);
    backdrop-filter: saturate(180%) blur(16px);
    -webkit-backdrop-filter: saturate(180%) blur(16px);
    border-bottom: 1px solid var(--line-soft);
    min-height: 58px;
  }
  .topbar-inner {
    min-height: 58px;
    display: flex;
    align-items: center;
    justify-content: space-between;
    gap: 14px;
    padding: 5px 0;
  }
  .brand {
    display: inline-flex;
    align-items: center;
    gap: 8px;
    font-size: 0.97rem;
    font-weight: 650;
    letter-spacing: -0.02em;
    color: var(--ink);
    cursor: pointer;
    white-space: nowrap;
    text-decoration: none;
    flex-shrink: 0;
  }
  .brand-dot {
    width: 9px;
    height: 9px;
    border-radius: 50%;
    background: #009f4d;
    box-shadow: 11px 0 0 var(--accent);
    margin-right: 11px;
    flex-shrink: 0;
  }
  .ver-pill {
    font-family: var(--mono);
    font-size: 0.68rem;
    font-weight: 600;
    color: var(--accent);
    background: var(--accent-soft);
    padding: 2px 7px;
    border-radius: 999px;
    font-variant-numeric: tabular-nums;
  }
  .nav-tabs {
    display: flex;
    align-items: center;
    justify-content: center;
    flex: 1;
    min-width: 0;
    gap: 4px;
    overflow-x: auto;
    scrollbar-width: none;
  }
  .nav-tabs::-webkit-scrollbar { display: none; }
  .nav-tab {
    border: none;
    background: transparent;
    padding: 6.5px 11px;
    border-radius: 999px;
    font-family: var(--sans);
    font-size: 0.80rem;
    font-weight: 500;
    color: var(--ink-2);
    cursor: pointer;
    white-space: nowrap;
    flex-shrink: 0;
    transition: background 0.16s ease, color 0.16s ease, transform 0.12s ease;
  }
  .nav-tab:hover { background: var(--subtle); color: var(--ink); }
  .nav-tab:active { transform: translateY(1px); }
  .nav-tab.active {
    background: var(--accent-soft);
    color: var(--accent);
    font-weight: 600;
  }
  .top-links {
    display: flex;
    align-items: center;
    gap: 11px;
    font-size: 0.78rem;
    white-space: nowrap;
    flex-shrink: 0;
  }
  .top-links a { color: var(--ink-2); text-decoration: none; font-weight: 500; }
  .top-links a:hover { color: var(--accent); text-decoration: none; }
  @media (max-width: 1200px) {
    .topbar-inner { flex-wrap: wrap; gap: 6px 12px; padding: 8px 0; }
    .nav-tabs { order: 3; flex: 0 0 100%; justify-content: flex-start; padding-top: 2px; }
  }

  /* Dedicated Sub-Header Public Datasets Ribbon */
  .public-bar {
    background: #f8fafc;
    border-bottom: 1px solid var(--line-soft);
    padding: 6px 0;
    font-size: 0.72rem;
  }
  .public-bar-inner {
    display: flex;
    align-items: center;
    justify-content: space-between;
    flex-wrap: wrap;
    gap: 6px 12px;
  }
  .pub-left {
    display: inline-flex;
    align-items: center;
    gap: 7px;
    color: var(--ink-2);
    font-weight: 600;
    white-space: nowrap;
  }
  .pub-links {
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    gap: 5px;
  }
  .xref-pill {
    display: inline-flex;
    align-items: center;
    gap: 4px;
    padding: 2px 9px;
    border-radius: 999px;
    border: 1px solid var(--line-soft);
    background: #ffffff;
    color: var(--ink-2);
    text-decoration: none;
    font-size: 0.7rem;
    transition: border-color 0.14s ease, color 0.14s ease, background 0.14s ease;
    white-space: nowrap;
  }
  .xref-pill:hover {
    border-color: var(--accent);
    color: var(--accent);
    background: var(--accent-soft);
  }

  /* Centered Omni-Search Hero */
  .search-hero {
    padding: 24px 0 18px;
    text-align: center;
    border-bottom: 1px solid var(--line-soft);
    background: var(--bg);
  }
  .hero-kicker {
    font-size: 0.78rem;
    color: var(--ink-2);
    margin-bottom: 10px;
    font-weight: 500;
  }
  .hero-kicker em { font-style: italic; color: var(--ink); font-weight: 600; }
  .search-shell {
    position: relative;
    max-width: 780px;
    margin: 0 auto;
  }
  .search-box {
    display: flex;
    align-items: center;
    height: 48px;
    padding: 0 14px 0 17px;
    background: #ffffff;
    border: 1px solid var(--line);
    border-radius: 999px;
    box-shadow: 0 1px 6px rgba(0, 56, 82, 0.07);
    transition: box-shadow 0.18s ease, border-color 0.18s ease;
  }
  .search-box:focus-within {
    border-color: rgba(0, 112, 155, 0.58);
    box-shadow: 0 3px 14px rgba(0, 112, 155, 0.15);
  }
  .search-icon {
    width: 17px;
    height: 17px;
    color: var(--ink-3);
    margin-right: 10px;
    flex-shrink: 0;
  }
  .search-box input {
    flex: 1;
    border: none;
    outline: none;
    font-size: 0.92rem;
    font-family: var(--sans);
    color: var(--ink);
    background: transparent;
  }
  .search-kbd {
    font-family: var(--mono);
    font-size: 0.68rem;
    color: var(--ink-3);
    border: 1px solid var(--line);
    border-radius: 5px;
    padding: 1px 6px;
    margin-left: 8px;
    white-space: nowrap;
  }
  .suggest-menu {
    position: absolute;
    top: 54px;
    left: 0;
    right: 0;
    background: #ffffff;
    border: 1px solid var(--line);
    border-radius: 14px;
    box-shadow: 0 12px 30px rgba(15, 23, 42, 0.14);
    text-align: left;
    padding: 6px;
    z-index: var(--z-dropdown);
    display: none;
    max-height: 390px;
    overflow-y: auto;
  }
  .suggest-menu.open { display: block; }
  .sug-row {
    display: flex;
    justify-content: space-between;
    align-items: center;
    gap: 10px;
    padding: 8px 12px;
    border-radius: 8px;
    cursor: pointer;
    font-size: 0.82rem;
  }
  .sug-row:hover, .sug-row.active { background: var(--canvas); }
  .sug-cat {
    font-family: var(--mono);
    font-size: 0.66rem;
    color: var(--accent);
    background: var(--accent-soft);
    padding: 1px 7px;
    border-radius: 999px;
    white-space: nowrap;
  }
  .quick-row {
    display: flex;
    justify-content: center;
    align-items: center;
    flex-wrap: wrap;
    gap: 6px;
    max-width: 1120px;
    margin: 11px auto 0;
  }
  .chip {
    border: 1px solid var(--line-soft);
    background: var(--canvas);
    color: var(--ink-2);
    font-size: 0.75rem;
    padding: 4px 11px;
    border-radius: 999px;
    cursor: pointer;
    transition: border-color 0.14s ease, color 0.14s ease, background 0.14s ease, transform 0.1s ease;
  }
  .chip:hover {
    border-color: var(--accent);
    color: var(--accent);
    background: #ffffff;
  }
  .chip:active { transform: scale(0.98); }
  .stat-ribbon {
    margin-top: 11px;
    display: flex;
    justify-content: center;
    align-items: center;
    flex-wrap: wrap;
    gap: 6px 12px;
    font-size: 0.76rem;
    color: var(--ink-3);
    font-variant-numeric: tabular-nums;
  }
  .stat-ribbon > span + span::before {
    content: "·";
    margin-right: 12px;
    color: #cbd5e1;
  }
  .stat-ribbon strong { color: var(--ink-2); font-weight: 600; }

  /* Workspace, Panels & Segmented Sub-Views */
  main.workspace {
    background: var(--canvas);
    min-height: calc(100dvh - 210px);
    padding: 22px 0 48px;
  }
  .panel { display: none; }
  .panel.active { display: block; }
  .subpanel { display: none; }
  .subpanel.active { display: block; }

  .view-bar {
    display: flex;
    justify-content: space-between;
    align-items: center;
    flex-wrap: wrap;
    gap: 10px;
    margin-bottom: 14px;
  }
  .seg-group {
    display: inline-flex;
    flex-wrap: wrap;
    gap: 2px;
    background: #e9ecef;
    padding: 3.5px;
    border-radius: 10px;
  }
  .seg-btn {
    border: none;
    background: transparent;
    padding: 6.5px 13px;
    border-radius: 7px;
    font-family: var(--sans);
    font-size: 0.8rem;
    font-weight: 500;
    color: var(--ink-2);
    cursor: pointer;
    transition: background 0.14s ease, color 0.14s ease, box-shadow 0.14s ease;
  }
  .seg-btn:hover { color: var(--ink); }
  .seg-btn.active {
    background: #ffffff;
    color: var(--ink);
    font-weight: 600;
    box-shadow: 0 1px 3px rgba(0, 38, 60, 0.09);
  }
  .guide-btn {
    display: inline-flex;
    align-items: center;
    gap: 6px;
    height: 33px;
    padding: 0 13px;
    border-radius: 999px;
    border: 1px solid var(--line);
    background: #ffffff;
    color: var(--ink-2);
    font-size: 0.77rem;
    font-weight: 500;
    cursor: pointer;
    transition: border-color 0.14s ease, color 0.14s ease;
  }
  .guide-btn:hover { border-color: var(--accent); color: var(--accent); }

  /* Cards & Layouts */
  .card {
    background: var(--surface);
    border: 1px solid var(--line-soft);
    border-radius: 14px;
    padding: 18px 20px;
    box-shadow: 0 1px 3px rgba(0, 40, 64, 0.03);
    margin-bottom: 16px;
    min-width: 0;
    max-width: 100%;
  }
  .card-head {
    display: flex;
    justify-content: space-between;
    align-items: center;
    flex-wrap: wrap;
    gap: 10px;
    margin-bottom: 12px;
  }
  .card-head h2 {
    margin: 0;
    font-size: 1rem;
    font-weight: 650;
    letter-spacing: -0.015em;
    line-height: 1.28;
  }
  .meta-note { font-size: 0.76rem; color: var(--ink-3); line-height: 1.45; }
  .grid-2 {
    display: grid;
    grid-template-columns: minmax(0, 1.08fr) minmax(0, 1fr);
    gap: 16px;
    align-items: start;
  }
  .grid-equal {
    display: grid;
    grid-template-columns: minmax(0, 1fr) minmax(0, 1fr);
    gap: 16px;
    align-items: start;
  }
  .grid-2 > *, .grid-equal > *, .workbench > * {
    min-width: 0;
  }
  @media (max-width: 1080px) {
    .grid-2, .grid-equal { grid-template-columns: minmax(0, 1fr); }
  }

  /* Controls & Buttons */
  .controls {
    display: flex;
    flex-wrap: wrap;
    gap: 9px;
    align-items: center;
    margin-bottom: 12px;
  }
  select, input[type="text"].ctrl-input, input[type="search"].ctrl-input {
    height: 34px;
    padding: 0 11px;
    border: 1px solid var(--line);
    border-radius: 8px;
    font-size: 0.81rem;
    font-family: var(--sans);
    color: var(--ink);
    background: #ffffff;
  }
  select {
    white-space: nowrap;
    overflow: hidden;
    text-overflow: ellipsis;
    line-height: 32px;
  }
  textarea.batch-area {
    width: 100%;
    min-height: 96px;
    padding: 10px 12px;
    border: 1px solid var(--line);
    border-radius: 10px;
    font-size: 0.8rem;
    font-family: var(--mono);
    color: var(--ink);
    background: #ffffff;
    resize: vertical;
    line-height: 1.5;
  }
  .btn-action {
    height: 34px;
    background: var(--ink);
    color: #ffffff;
    border: none;
    padding: 0 14px;
    border-radius: 8px;
    font-size: 0.8rem;
    font-weight: 550;
    cursor: pointer;
    transition: opacity 0.14s ease, transform 0.1s ease;
  }
  .btn-action:hover { opacity: 0.88; }
  .btn-action:active { transform: translateY(1px); }
  .btn-accent {
    height: 34px;
    background: var(--accent);
    color: #ffffff;
    border: none;
    padding: 0 14px;
    border-radius: 8px;
    font-size: 0.8rem;
    font-weight: 550;
    cursor: pointer;
    transition: background 0.14s ease, transform 0.1s ease;
  }
  .btn-accent:hover { background: var(--accent-dark); }
  .btn-subtle {
    height: 31px;
    background: #ffffff;
    color: var(--ink-2);
    border: 1px solid var(--line);
    padding: 0 11px;
    border-radius: 7px;
    font-size: 0.76rem;
    font-weight: 500;
    cursor: pointer;
    display: inline-flex;
    align-items: center;
    gap: 5px;
    text-decoration: none;
    transition: background 0.14s ease, color 0.14s ease, border-color 0.14s ease;
  }
  .btn-subtle:hover { color: var(--ink); background: var(--canvas); border-color: #bdc1c6; text-decoration: none; }
  .step-group {
    display: inline-flex;
    align-items: center;
    border: 1px solid var(--line);
    border-radius: 8px;
    overflow: hidden;
    background: #ffffff;
  }
  .step-btn {
    height: 32px;
    width: 28px;
    border: none;
    background: #ffffff;
    color: var(--ink-2);
    font-size: 15px;
    cursor: pointer;
    padding: 0;
  }
  .step-btn:hover { background: var(--canvas); color: var(--accent); }

  /* Dual Track SVG & Dark 3D Workbench */
  .svg-track {
    position: relative;
    width: 100%;
    overflow-x: auto;
    border: 1px solid var(--line-soft);
    border-radius: 11px;
    background: #fbfcfd;
    padding: 8px 10px 6px;
    margin-bottom: 14px;
  }
  .svg-track svg { display: block; user-select: none; }
  .svg-track.is-zoomed svg { cursor: grab; }
  .svg-track.is-panning svg { cursor: grabbing; }

  .plot-legend {
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    gap: 6px 14px;
    padding: 6px 10px 3px;
    margin-top: 4px;
    border-top: 1px solid var(--line-soft);
    font-size: 0.72rem;
    color: var(--ink-2);
    font-variant-numeric: tabular-nums;
  }
  .leg-item {
    display: inline-flex;
    align-items: center;
    gap: 5px;
    white-space: nowrap;
  }
  .leg-dot {
    display: inline-block;
    width: 8.5px;
    height: 8.5px;
    border-radius: 50%;
    flex-shrink: 0;
  }
  .leg-box {
    display: inline-block;
    width: 10px;
    height: 8px;
    border-radius: 2px;
    flex-shrink: 0;
  }
  .leg-line {
    display: inline-block;
    width: 14px;
    height: 2.2px;
    border-radius: 2px;
    flex-shrink: 0;
  }
  .mini-seg {
    display: inline-flex;
    background: var(--subtle);
    padding: 2px;
    border-radius: 7px;
    gap: 2px;
  }
  .mini-seg button {
    border: none;
    background: transparent;
    padding: 2px 8px;
    border-radius: 5px;
    font-size: 0.69rem;
    font-weight: 600;
    color: var(--ink-2);
    cursor: pointer;
    font-family: var(--sans);
  }
  .mini-seg button.active {
    background: #ffffff;
    color: var(--accent);
    box-shadow: 0 1px 2px rgba(0, 0, 0, 0.08);
  }

  .workbench {
    display: grid;
    grid-template-columns: minmax(0, 1.42fr) minmax(0, 1fr);
    gap: 18px;
    align-items: stretch;
  }
  .workbench.theatre { grid-template-columns: minmax(0, 1fr); }
  @media (max-width: 1100px) { .workbench { grid-template-columns: minmax(0, 1fr); } }

  .vp-shell {
    border-radius: 13px;
    overflow: hidden;
    background: #111315;
    border: 1px solid #26292e;
    box-shadow: 0 4px 18px rgba(10, 18, 28, 0.12);
    display: flex;
    flex-direction: column;
    min-width: 0;
  }
  .vp-bar {
    background: #181b20;
    border-bottom: 1px solid #262a30;
    padding: 8px 10px;
    display: flex;
    flex-direction: column;
    gap: 6px;
  }
  .vp-row {
    display: flex;
    align-items: center;
    justify-content: space-between;
    gap: 6px;
    flex-wrap: wrap;
    width: 100%;
  }
  .vp-selects {
    display: flex;
    align-items: center;
    gap: 6px;
    flex: 1;
    min-width: 0;
    flex-wrap: wrap;
  }
  .vp-actions {
    display: flex;
    align-items: center;
    gap: 4.5px;
    flex-wrap: wrap;
  }
  .vp-bar select {
    height: 28px;
    background: #252930;
    color: #f1f3f4;
    border: 1px solid #3c4043;
    font-size: 0.73rem;
    border-radius: 6px;
    padding: 0 8px;
    max-width: 245px;
    text-overflow: ellipsis;
  }
  .vp-btn {
    height: 27px;
    background: #252930;
    color: #e8eaed;
    border: 1px solid #3c4043;
    border-radius: 6px;
    padding: 0 8.5px;
    font-size: 0.72rem;
    font-weight: 500;
    white-space: nowrap;
    cursor: pointer;
    transition: background 0.12s ease, border-color 0.12s ease;
  }
  .vp-btn:hover { background: #353a42; }
  .vp-btn.active-vp { background: var(--accent); border-color: var(--accent); color: #ffffff; }
  .mol3d-stage {
    position: relative;
    width: 100%;
    height: 570px;
    background: #111315;
    transition: height 0.18s ease;
  }
  .workbench.theatre .mol3d-stage { height: 730px; }
  @media (max-width: 720px) { .mol3d-stage { height: 410px; } }
  .mol3d-hud {
    position: absolute;
    top: 11px;
    left: 13px;
    max-width: calc(100% - 240px);
    color: #e8eaed;
    font-family: var(--mono);
    font-size: 0.71rem;
    background: rgba(22, 25, 30, 0.84);
    border: 1px solid rgba(255, 255, 255, 0.08);
    padding: 5px 10px;
    border-radius: 7px;
    pointer-events: none;
    z-index: 5;
  }
  .mol3d-legend {
    position: absolute;
    bottom: 11px;
    left: 13px;
    right: 13px;
    background: rgba(20, 22, 26, 0.86);
    color: #dadce0;
    padding: 6px 11px;
    border-radius: 7px;
    font-size: 0.71rem;
    display: flex;
    flex-wrap: wrap;
    gap: 6px 14px;
    z-index: 5;
  }
  .swatch { display: inline-block; width: 8px; height: 8px; border-radius: 50%; margin-right: 5px; }
  .contact-hud {
    position: absolute;
    top: 11px;
    right: 13px;
    width: 208px;
    background: rgba(20, 22, 26, 0.93);
    border: 1px solid #3c4043;
    border-radius: 10px;
    padding: 8px 9px;
    z-index: 8;
    display: none;
    box-shadow: 0 8px 24px rgba(0, 0, 0, 0.42);
  }
  .contact-hud.open { display: block; }

  /* Right-Hand Gene Scorecard */
  .scorecard {
    border: 1px solid var(--line-soft);
    border-radius: 13px;
    padding: 18px 20px;
    background: #ffffff;
    display: flex;
    flex-direction: column;
    gap: 12px;
  }
  .metric-tiles {
    display: grid;
    grid-template-columns: repeat(3, 1fr);
    gap: 8px;
  }
  @media (max-width: 560px) { .metric-tiles { grid-template-columns: repeat(2, 1fr); } }
  .m-tile {
    background: var(--canvas);
    border: 1px solid var(--line-soft);
    border-radius: 9px;
    padding: 9px 11px;
  }
  .m-lbl { font-size: 0.7rem; color: var(--ink-3); display: block; margin-bottom: 2px; }
  .m-val { font-size: 1.02rem; font-weight: 650; color: var(--ink); font-variant-numeric: tabular-nums; font-family: var(--mono); }
  .m-sub { font-size: 0.69rem; color: var(--ink-2); margin-top: 2px; }

  /* Badges & Pills */
  .pill {
    display: inline-flex;
    align-items: center;
    gap: 4px;
    font-size: 0.7rem;
    font-weight: 600;
    padding: 2px 8px;
    border-radius: 6px;
    white-space: nowrap;
    font-variant-numeric: tabular-nums;
  }
  .pill-ok { background: var(--emerald-soft); color: var(--emerald); }
  .pill-warn { background: var(--amber-soft); color: var(--amber); }
  .pill-bad { background: var(--crimson-soft); color: var(--crimson); }
  .pill-info { background: var(--accent-soft); color: var(--accent); }
  .pill-neutral { background: var(--subtle); color: var(--ink-2); }
  .mono { font-family: var(--mono); font-variant-numeric: tabular-nums; }

  /* Universal Sortable Tables */
  .table-guide {
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    justify-content: space-between;
    gap: 6px 14px;
    padding: 8px 12px;
    margin-bottom: 10px;
    background: var(--canvas);
    border: 1px solid var(--line-soft);
    border-left: 3px solid var(--accent);
    border-radius: 8px;
    font-size: 0.75rem;
    color: var(--ink-2);
    line-height: 1.45;
  }
  .table-wrap {
    width: 100%;
    max-width: 100%;
    overflow-x: auto;
    max-height: 480px;
    overflow-y: auto;
    border: 1px solid var(--line-soft);
    border-radius: 10px;
    background: #ffffff;
  }
  table {
    width: 100%;
    border-collapse: collapse;
    font-size: 0.77rem;
    font-variant-numeric: tabular-nums;
  }
  th, td {
    padding: 7px 9px;
    border-bottom: 1px solid var(--line-soft);
    text-align: left;
    vertical-align: middle;
  }
  #mmgbsa-table th, #mmgbsa-table td {
    padding: 5px 5px;
    font-size: 0.72rem;
  }
  #mmgbsa-table th { font-size: 0.69rem; }
  #mmgbsa-table td:nth-child(2) { max-width: 78px; overflow: hidden; text-overflow: ellipsis; white-space: nowrap; }
  #mmgbsa-table td:nth-child(3) { max-width: 108px; overflow: hidden; text-overflow: ellipsis; white-space: nowrap; }
  #mmgbsa-table .pill { padding: 2px 6px; font-size: 0.67rem; }
  th {
    background: #fafafa;
    position: sticky;
    top: 0;
    z-index: 2;
    font-size: 0.72rem;
    font-weight: 600;
    color: var(--ink-2);
    border-bottom: 1px solid var(--line);
    white-space: nowrap;
  }
  th.sortable { cursor: pointer; user-select: none; }
  th.sortable:hover { background: #f1f3f5; color: var(--ink); }
  th.sortable::after { content: " ↕"; font-size: 10px; color: #bdc1c6; font-weight: 400; }
  th.sortable.sort-asc { color: var(--accent); }
  th.sortable.sort-asc::after { content: " ▲"; color: var(--accent); font-size: 9.5px; }
  th.sortable.sort-desc { color: var(--accent); }
  th.sortable.sort-desc::after { content: " ▼"; color: var(--accent); font-size: 9.5px; }
  tbody tr:hover td { background: #f8fafd; }
  tr.clickable { cursor: pointer; }
  a { color: var(--accent); text-decoration: none; }
  a:hover { text-decoration: underline; }

  /* Universal Plot HUD & Dynamic Control Strip */
  .plot-hud-bar {
    position: absolute;
    top: 7px;
    right: 9px;
    display: inline-flex;
    align-items: center;
    gap: 3px;
    padding: 3px 5px;
    border-radius: 8px;
    background: rgba(255, 255, 255, 0.92);
    border: 1px solid rgba(203, 213, 225, 0.9);
    box-shadow: 0 2px 8px rgba(15, 23, 42, 0.07);
    opacity: 0;
    pointer-events: none;
    transition: opacity 0.16s ease;
    z-index: 6;
  }
  .svg-track:hover .plot-hud-bar, .plot-hud-bar:focus-within { opacity: 0.98; pointer-events: auto; }
  .plot-hud-btn {
    height: 22px;
    padding: 0 6px;
    border: 1px solid transparent;
    border-radius: 5px;
    background: transparent;
    color: var(--ink-2);
    font-family: var(--mono);
    font-size: 0.66rem;
    font-weight: 600;
    cursor: pointer;
  }
  .plot-hud-btn:hover {
    background: var(--accent-soft);
    color: var(--accent);
    border-color: rgba(0, 112, 155, 0.25);
  }
  .dyn-ctrl-strip {
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    gap: 8px 14px;
    padding: 7px 12px;
    margin-bottom: 10px;
    background: #f8fafd;
    border: 1px solid rgba(0, 112, 155, 0.16);
    border-radius: 8px;
    font-size: 0.74rem;
    color: var(--ink-2);
    font-variant-numeric: tabular-nums;
  }
  .dyn-ctrl-strip label {
    display: inline-flex;
    align-items: center;
    gap: 6px;
    font-weight: 500;
    white-space: nowrap;
  }
  .dyn-range { width: 105px; accent-color: var(--accent); cursor: pointer; }
  .dyn-val-pill {
    display: inline-block;
    min-width: 38px;
    text-align: center;
    padding: 1px 7px;
    border-radius: 999px;
    background: #ffffff;
    border: 1px solid var(--line);
    font-family: var(--mono);
    font-size: 0.69rem;
    font-weight: 700;
    color: var(--accent);
  }

  /* 2D RDKit Chemical Structure Gallery & Pair Cards */
  .chem-grid {
    display: grid;
    grid-template-columns: repeat(auto-fill, minmax(210px, 1fr));
    gap: 12px;
    margin-bottom: 16px;
  }
  .chem-card {
    border: 1px solid var(--line-soft);
    border-radius: 11px;
    padding: 10px 12px;
    background: #ffffff;
    cursor: pointer;
    display: flex;
    flex-direction: column;
    justify-content: space-between;
    transition: border-color 0.14s ease, box-shadow 0.14s ease, transform 0.12s ease;
  }
  .chem-card:hover, .chem-card.active {
    border-color: var(--accent);
    box-shadow: 0 4px 14px rgba(0, 112, 155, 0.10);
  }
  .chem-svg-box {
    width: 100%;
    height: 132px;
    display: flex;
    align-items: center;
    justify-content: center;
    background: #fcfcfd;
    border-radius: 8px;
    overflow: hidden;
    margin-bottom: 8px;
  }
  .chem-svg-box svg { max-width: 100%; max-height: 128px; height: auto; }
  .cliff-pair-box {
    display: grid;
    grid-template-columns: 1fr auto 1fr;
    gap: 10px;
    align-items: center;
    padding: 12px;
    background: var(--canvas);
    border: 1px solid var(--line-soft);
    border-radius: 11px;
    margin-bottom: 12px;
  }
  @media (max-width: 680px) { .cliff-pair-box { grid-template-columns: 1fr; } }

  /* Dotted KaTeX Hover Terms, Popover, Tooltip, Drawer & Lightbox */
  [data-term] { border-bottom: 1px dotted rgba(95, 99, 104, 0.55); cursor: help; }
  th.sortable[data-term] { cursor: pointer; }
  [data-term]:hover { color: var(--accent); border-bottom-color: var(--accent); }

  .popover {
    position: fixed;
    z-index: var(--z-tooltip);
    width: 410px;
    max-width: calc(100vw - 24px);
    background: #ffffff;
    color: var(--ink);
    border: 1px solid var(--line);
    border-radius: 13px;
    padding: 13px 15px;
    box-shadow: 0 12px 32px rgba(15, 23, 42, 0.16);
    display: none;
  }
  .popover.visible { display: block; }
  .pop-cat { font-family: var(--mono); font-size: 0.63rem; text-transform: uppercase; letter-spacing: 0.05em; color: var(--accent); }
  .pop-title { font-size: 0.88rem; font-weight: 650; margin: 2px 0 5px; }
  .pop-desc { font-size: 0.77rem; color: var(--ink-2); margin-bottom: 8px; }
  .pop-math { background: var(--canvas); border: 1px solid var(--line-soft); border-radius: 8px; padding: 7px 10px; margin-bottom: 7px; overflow-x: auto; text-align: center; }
  .pop-thresh { font-size: 0.72rem; color: var(--ink-3); }
  .pop-cite { margin-top: 6px; padding-top: 6px; border-top: 1px solid var(--line-soft); font-size: 0.69rem; color: var(--ink-3); display: flex; justify-content: space-between; gap: 6px; }

  #dyn-plot-tip {
    position: fixed;
    z-index: var(--z-tooltip);
    pointer-events: none;
    background: rgba(15, 20, 28, 0.96);
    color: #f8fafc;
    border: 1px solid rgba(148, 163, 184, 0.30);
    border-radius: 9px;
    padding: 8px 11px;
    max-width: 360px;
    box-shadow: 0 12px 28px rgba(0, 0, 0, 0.34);
    font-size: 0.72rem;
    line-height: 1.48;
    display: none;
  }
  #dyn-plot-tip .dt-head { font-weight: 700; color: #7dd3fc; margin-bottom: 2px; font-size: 0.76rem; }
  #dyn-plot-tip .dt-row { color: #e2e8f0; font-family: var(--mono); font-size: 0.68rem; }

  .drawer-backdrop {
    position: fixed;
    inset: 0;
    background: rgba(15, 23, 42, 0.28);
    z-index: 90;
    display: none;
  }
  .drawer-backdrop.open { display: block; }
  .drawer {
    position: fixed;
    top: 0;
    right: 0;
    bottom: 0;
    width: 450px;
    max-width: 92vw;
    background: #ffffff;
    border-left: 1px solid var(--line);
    box-shadow: -8px 0 28px rgba(15, 23, 42, 0.14);
    z-index: var(--z-drawer);
    padding: 22px 24px;
    overflow-y: auto;
    transform: translateX(100%);
    transition: transform 0.22s cubic-bezier(0.22, 1, 0.36, 1);
  }
  .drawer.open { transform: translateX(0); }

  .lightbox-backdrop {
    position: fixed;
    inset: 0;
    z-index: var(--z-lightbox);
    background: rgba(15, 23, 42, 0.68);
    backdrop-filter: blur(3px);
    display: none;
    align-items: center;
    justify-content: center;
    padding: 20px;
  }
  .lightbox-backdrop.open { display: flex; }
  .lightbox-card {
    width: min(1360px, 96vw);
    max-height: 92vh;
    overflow: auto;
    background: #ffffff;
    border-radius: 14px;
    padding: 18px 20px;
    box-shadow: 0 24px 64px rgba(0, 0, 0, 0.38);
  }

  /* KaTeX Equations Gallery */
  .eq-grid {
    display: grid;
    grid-template-columns: repeat(2, minmax(0, 1fr));
    gap: 15px;
  }
  .eq-grid > * { min-width: 0; }
  @media (max-width: 1024px) { .eq-grid { grid-template-columns: minmax(0, 1fr); } }
  .eq-card {
    background: #ffffff;
    border: 1px solid var(--line-soft);
    border-radius: 12px;
    padding: 16px 18px;
    display: flex;
    flex-direction: column;
    justify-content: space-between;
    gap: 10px;
    min-width: 0;
  }
  .eq-math-box {
    background: var(--canvas);
    border-radius: 9px;
    padding: 12px 10px;
    overflow-x: auto;
    max-width: 100%;
    text-align: center;
    min-height: 56px;
  }
  .eq-vars {
    padding: 8px 10px;
    background: #fafbfc;
    border: 1px solid var(--line-soft);
    border-radius: 8px;
    display: flex;
    flex-direction: column;
    gap: 4px;
    font-size: 0.73rem;
  }

  /* ORA Enrichment Bars & Alert Banners */
  .enrichr-row {
    position: relative;
    min-height: 28px;
    background: #f3f5f8;
    border-radius: 6px;
    overflow: hidden;
    display: flex;
    align-items: center;
    justify-content: space-between;
    padding: 4px 10px;
    font-size: 0.76rem;
    margin-bottom: 5px;
    border: 1px solid transparent;
  }
  .enrichr-row:hover { border-color: var(--accent); }
  .enrichr-fill { position: absolute; left: 0; top: 0; bottom: 0; border-radius: 5px; z-index: 0; }
  .enrichr-lbl, .enrichr-val { position: relative; z-index: 1; font-variant-numeric: tabular-nums; }

  .notice-banner {
    padding: 10px 14px;
    border-radius: 9px;
    border: 1px solid #bae6fd;
    border-left: 4px solid var(--accent);
    background: #f8fcff;
    font-size: 0.78rem;
    color: var(--ink);
    margin-bottom: 12px;
    line-height: 1.5;
  }
  .notice-banner.warn {
    border-color: #fde68a;
    border-left-color: var(--amber);
    background: #fffdf5;
  }
  .code-box {
    background: #161b22;
    color: #e6edf3;
    border-radius: 9px;
    padding: 12px 14px;
    font-family: var(--mono);
    font-size: 0.75rem;
    overflow-x: auto;
    white-space: pre;
    line-height: 1.5;
  }

  /* About & Footer */
  .about-section {
    background: #ffffff;
    border-top: 1px solid var(--line-soft);
    padding: 34px 0 30px;
  }
  footer {
    border-top: 1px solid var(--line-soft);
    background: var(--canvas);
    padding: 18px 0;
    color: var(--ink-2);
    font-size: 0.77rem;
  }

  @media print {
    .topbar, .public-bar, .search-hero, .view-bar, .about-section, footer, .vp-bar, .plot-hud-bar, .no-print { display: none !important; }
    main.workspace { background: #ffffff; padding: 0; }
    .card { border: none; box-shadow: none; padding: 0; }
    .table-wrap { max-height: none !important; overflow: visible !important; }
  }
"""
