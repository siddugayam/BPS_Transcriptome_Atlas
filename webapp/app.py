#!/usr/bin/env python3
"""
BPS Transcriptome Atlas — public database web interface (Streamlit).
A polished, AlphaFold/UniProt-style front-end over the bundled SQLite database.
    streamlit run webapp/app.py
"""
import os, re, sqlite3
import numpy as np
import pandas as pd
import requests
import streamlit as st
import streamlit.components.v1 as components
import plotly.express as px

st.set_page_config(page_title="BPS Transcriptome Atlas", page_icon="🧬",
                   layout="wide", initial_sidebar_state="expanded")

# ----------------------------------------------------------------- styling
st.markdown("""
<style>
@import url('https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700;800&display=swap');
html, body, [class*="css"] { font-family: 'Inter', sans-serif; }
#MainMenu, footer { visibility: hidden; }
/* clear Streamlit's fixed top header so the hero isn't clipped */
.block-container { padding-top: 3.4rem !important; max-width: 1280px; }
.hero { background: linear-gradient(135deg,#062a32 0%,#0e7490 55%,#0891b2 100%);
        border-radius: 18px; padding: 2.8rem 2.4rem 2.4rem 2.4rem; color:#fff; margin-bottom:1.4rem;
        box-shadow:0 10px 30px rgba(8,60,75,.25); overflow:visible; }
.hero h1 { font-size:2.5rem; font-weight:800; margin:0 0 .5rem 0; line-height:1.3;
           padding-bottom:.1rem; color:#fff; }
.hero p  { font-size:1.06rem; line-height:1.55; opacity:.95; margin:0; max-width:780px; }
.hero .pill { display:inline-block; background:rgba(255,255,255,.18); padding:.3rem .75rem;
        border-radius:999px; font-size:.8rem; margin-top:1rem; margin-right:.4rem; }
.statgrid { display:grid; grid-template-columns:repeat(4,1fr); gap:1rem; margin:.4rem 0 1.2rem 0; }
.stat { background:#fff; border:1px solid #cfe6ea; border-radius:14px; padding:1.05rem 1.15rem;
        box-shadow:0 2px 8px rgba(10,60,75,.05); }
.stat .num { font-size:1.85rem; font-weight:800; color:#0e7490; line-height:1.1; }
.stat .lab { color:#46606a; font-size:.8rem; margin-top:.35rem; line-height:1.35; }
.tile { background:#fff; border:1px solid #cfe6ea; border-radius:14px; padding:1.1rem 1.2rem;
        height:100%; box-shadow:0 2px 8px rgba(10,60,75,.05); }
.tile h4 { margin:.1rem 0 .35rem 0; color:#0e7490; font-size:1.05rem; }
.tile p { color:#46606a; font-size:.86rem; margin:0; line-height:1.4; }
.section-title { color:#0b5563; font-weight:700; font-size:1.32rem; margin:.7rem 0 .2rem 0; }
.badge { display:inline-block; padding:.2rem .6rem; border-radius:999px; font-size:.78rem;
         font-weight:600; margin-right:.35rem; }
.b-vir{background:#fde8e8;color:#b42318;} .b-amr{background:#fff3e0;color:#b54708;}
.b-broad{background:#e7f5ee;color:#067647;} .b-drug{background:#e0f2fe;color:#075985;}
.entry-head{background:#e8f6f8;border:1px solid #cfe6ea;border-radius:14px;padding:1.1rem 1.3rem;margin-bottom:.8rem;}
.entry-head .sym{font-size:1.7rem;font-weight:800;color:#0b5563;}
.entry-head .loc{color:#46606a;font-family:monospace;}
small.src{color:#6b7f88;}
[data-testid="stSidebar"]{background:#062a32;}
[data-testid="stSidebar"] *{color:#d6eef2;}
[data-testid="stSidebar"] h1,[data-testid="stSidebar"] h2,[data-testid="stSidebar"] h3{color:#fff;}
</style>
""", unsafe_allow_html=True)

# ----------------------------------------------------------------- DB
def find_db():
    here = os.path.dirname(os.path.abspath(__file__))
    for p in [os.path.join(here, "..", "database", "bps_transcriptome.db"),
              "database/bps_transcriptome.db"]:
        if os.path.exists(p):
            return os.path.abspath(p)
    return None
DB = find_db()
if not DB:
    st.error("Database not found (database/bps_transcriptome.db)."); st.stop()

@st.cache_resource
def get_con():
    return sqlite3.connect(DB, check_same_thread=False)
@st.cache_data(show_spinner=False)
def q(sql, params=None):
    return pd.read_sql(sql, get_con(), params=params)

# friendly condition labels (no underscores / abbreviations)
CLASS_LABEL = {
    "Pure_Bacterial": "Pure culture (in vitro)", "Mouse_Infection": "Mouse infection (in vivo)",
    "Human_Associated": "Ex-vivo human serum", "Stress_Response": "Stress response (in vitro)",
    "Mutant_Study": "Genetic mutant panel", "Biofilm": "Biofilm"}
def friendly(s):
    if pd.isna(s):
        return s
    return CLASS_LABEL.get(s, str(s).replace("_", " "))
def _pretty_joined(v):
    return "; ".join(friendly(x.strip()) for x in str(v).split(";")) if pd.notna(v) else v
def label_class(df, col="Study_Class", new="Condition"):
    if col in df.columns:
        df = df.copy(); df[new] = df[col].map(friendly)
    return df
def prettify(df):
    """Replace coded condition values (Pure_Bacterial → Pure culture …) for display."""
    df = df.copy()
    for c in list(df.columns):
        cl = c.lower()
        if cl in ("study_class", "condition"):
            df[c] = df[c].map(friendly)
        elif cl in ("study_classes", "conditions"):
            df[c] = df[c].map(_pretty_joined)
    if "Study_Class" in df.columns and "Condition" in df.columns:
        df = df.drop(columns=["Study_Class"])
    elif "Study_Class" in df.columns:
        df = df.rename(columns={"Study_Class": "Condition"})
    return df
def show(df, **kw):
    """Display a dataframe with readable labels, blanks as '—', and 1-based numbering."""
    d = prettify(df).reset_index(drop=True)
    for col in d.columns:                      # tidy blank text cells (keep numeric NaN sortable)
        if d[col].dtype == object:
            d[col] = d[col].map(lambda v: "—" if (v is None or (isinstance(v, float) and pd.isna(v))
                                or str(v).strip().lower() in ("", "nan", "none")) else v)
    d.index = d.index + 1; d.index.name = "#"
    st.dataframe(d, **kw)

@st.cache_data(show_spinner=False, ttl=86400)
def pubmed(query, n=6):
    """Recent PubMed papers for a query (NCBI E-utilities, cached 24h)."""
    try:
        eu = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
        ids = requests.get(f"{eu}/esearch.fcgi", params={"db": "pubmed", "term": query, "retmax": n,
                           "sort": "date", "retmode": "json"}, timeout=15).json()["esearchresult"]["idlist"]
        if not ids:
            return []
        s = requests.get(f"{eu}/esummary.fcgi", params={"db": "pubmed", "id": ",".join(ids),
                         "retmode": "json"}, timeout=15).json()["result"]
        return [{"pmid": i, "title": s[i].get("title", ""), "journal": s[i].get("source", ""),
                 "year": (s[i].get("pubdate", "") or "")[:4]} for i in ids if i in s]
    except Exception:
        return []

@st.cache_data(show_spinner=False)
def alphafold_pdb(uniprot):
    """Resolve the current AlphaFold model URL via the API and return PDB text (cached)."""
    try:
        api = requests.get(f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot}", timeout=20)
        if api.status_code != 200 or not api.json():
            return None
        pdb = requests.get(api.json()[0]["pdbUrl"], timeout=30)
        return pdb.text if pdb.status_code == 200 else None
    except Exception:
        return None

_VIEWER_HTML = """
<script src="https://3Dmol.org/build/3Dmol-min.js"></script>
<div id="mol" style="height:430px;width:100%;position:relative;border:1px solid #cfe6ea;border-radius:10px;"></div>
<script>
  var pdb = `__PDB__`;
  var v = $3Dmol.createViewer(document.getElementById("mol"), {backgroundColor:"white"});
  v.addModel(pdb, "pdb");
  v.setStyle({}, {cartoon:{colorscheme:"spectrum"}});
  v.zoomTo(); v.render();
</script>"""

def structure_viewer(uniprot):
    """Interactive 3D AlphaFold structure, fetched server-side and embedded (3Dmol.js)."""
    pdb = alphafold_pdb(uniprot)
    if not pdb:
        st.info("No AlphaFold 3D model available for this protein.")
        return
    safe = pdb.replace("\\", "\\\\").replace("`", "\\`")
    components.html(_VIEWER_HTML.replace("__PDB__", safe), height=450)

STATS = q("SELECT (SELECT COUNT(*) FROM samples) s,(SELECT COUNT(*) FROM genes) g,"
          "(SELECT COUNT(DISTINCT study_accession) FROM samples) st,"
          "(SELECT COUNT(*) FROM genes WHERE UniProt IS NOT NULL) u,"
          "(SELECT COUNT(*) FROM drug_target_prioritization) d").iloc[0]

PAGES = ["Home", "Gene Explorer", "Compare Genes", "Bulk Lookup", "Sample Atlas", "Gene Atlas",
         "Differential Expression", "Host & Infection", "Host Response", "Target Scorecard",
         "Drug Targets", "Drugs", "Clinical Trials & Literature", "Resistance (AMR)",
         "Network Explorer", "Pathway Enrichment", "Downloads", "About", "SQL Console"]
if "nav" not in st.session_state:
    st.session_state.nav = "Home"
if "_pending" in st.session_state:
    for k, v in st.session_state.pop("_pending").items():
        st.session_state[k] = v
# inbound permalink:  ...?gene=BPS_RS26365  opens that gene directly
_qp = st.query_params
if _qp.get("gene") and not st.session_state.get("_qp_consumed"):
    st.session_state._qp_consumed = True
    st.session_state.nav = "Gene Explorer"
    st.session_state.ge_search = _qp.get("gene")
def goto(page, **kw):
    st.session_state._pending = {"nav": page, **kw}
    st.rerun()
def has_table(t):
    return len(q("SELECT 1 FROM sqlite_master WHERE type='table' AND name=?", params=[t])) > 0

with st.sidebar:
    st.markdown("## 🧬 BPS Atlas")
    st.caption("*Burkholderia pseudomallei* transcriptome database")
    st.radio("Navigate", PAGES, key="nav", label_visibility="collapsed")
    st.markdown("---")
    st.metric("Samples", int(STATS.s)); st.metric("Genes", int(STATS.g)); st.metric("Studies", int(STATS.st))
    with st.expander("📖 Glossary (plain English)"):
        st.markdown("""
- **Gene / locus tag** — a bacterial gene (e.g. *sctN* = `BPS_RS26365`).
- **Expression (TPM)** — how active a gene is; higher = more switched on.
- **Host-induced (log₂FC>1, padj<0.05)** — significantly up-regulated in host/serum vs non-host conditions.
- **Virulence factor** — helps the bacterium cause disease.
- **AMR** — antibiotic-resistance-related gene.
- **Drug target** — a protein a drug could attack; **druggable family** = belongs to a class with known antibiotics.
- **Broad-spectrum** — conserved in other pathogens, so a drug might work widely.
- **Module / cluster** — a group of genes switched on together (often same job).
- **padj** — statistical confidence (smaller = stronger; <0.05 = significant).
""")
    st.caption("Open data · cite the original BioProjects")
PAGE = st.session_state.nav

def header(title, subtitle=""):
    st.markdown(f"<div class='section-title'>{title}</div>", unsafe_allow_html=True)
    if subtitle:
        st.caption(subtitle)

# ================================================================ HOME
if PAGE == "Home":
    st.markdown(f"""
    <div class='hero'>
      <h1>🧬 BPS Transcriptome Atlas</h1>
      <p>A unified, openly queryable atlas of the <i>Burkholderia pseudomallei</i> transcriptome —
      gene expression, differential expression, co-expression networks, adaptive states, the
      pathogen-in-host programme, antimicrobial resistance and prioritised drug targets — across
      {int(STATS.st)} public RNA-seq studies, fully annotated to UniProt, GO and KEGG.
      <i>B. pseudomallei</i> causes melioidosis, a severe, antibiotic-resistant infection.</p>
      <span class='pill'>{int(STATS.s)} RNA-seq samples</span>
      <span class='pill'>{int(STATS.g):,} genes</span>
      <span class='pill'>{int(STATS.u):,} UniProt-mapped</span>
      <span class='pill'>open / reproducible</span>
    </div>""", unsafe_allow_html=True)

    c1, c2 = st.columns([5, 1])
    with c1:
        term = st.text_input("search", placeholder="Search a gene — symbol (sctN, gyrA), product or function…",
                             label_visibility="collapsed", key="home_search")
    with c2:
        if st.button("Search", type="primary", width="stretch") and term.strip():
            goto("Gene Explorer", ge_search=term.strip())
    st.caption("Try:  " + " · ".join(f"`{x}`" for x in ["sctN", "gyrA", "rpoB", "bsaZ", "tssH"]) +
               "  —  or open a section below.")

    st.markdown(f"""<div class='statgrid'>
      <div class='stat'><div class='num'>{int(STATS.s)}</div><div class='lab'>RNA-seq runs from {int(STATS.st)} public BioProjects — pure culture, stress, biofilm, mutants & infection</div></div>
      <div class='stat'><div class='num'>{int(STATS.g):,}</div><div class='lab'>annotated genes (6,375 quantified across raw counts, CPM, TPM &amp; batch-corrected VST)</div></div>
      <div class='stat'><div class='num'>{int(STATS.u):,}</div><div class='lab'>genes mapped to UniProt (name, function, EC, GO, KEGG, Pfam)</div></div>
      <div class='stat'><div class='num'>{int(STATS.d):,}</div><div class='lab'>candidate drug targets scored &amp; tiered by the pipeline</div></div>
    </div>""", unsafe_allow_html=True)

    with st.expander("ℹ️  How to read this atlas (start here)"):
        st.markdown("""
- **Gene Explorer** — look up any gene: what it is, its function, how it behaves across conditions, and whether it's a drug target / virulence factor / resistance gene.
- **Sample / Gene Atlas** — interactive maps. Samples that behave alike cluster together; genes that switch on/off together cluster together (clusters are labelled by function).
- **Differential Expression** — which genes change between conditions (e.g. inside the host vs in a flask).
- **Host & Infection** — where the samples come from and what the bacterium turns on during infection.
- **Drug Targets / Resistance** — prioritised antibacterial targets and antibiotic-resistance genes.

**Expression units.**  *TPM* (transcripts per million) is best for comparing a gene across samples;
*CPM* is library-size-normalised counts; *VST* is used for clustering/networks.
        """)

    st.markdown("<div class='section-title'>Explore the database</div>", unsafe_allow_html=True)
    tiles = [("🗺️ Sample Atlas", "Map of all 212 transcriptomes — which samples resemble which, by condition & quality", "Sample Atlas"),
             ("🧬 Gene Atlas", "Co-expression map; 12 gene clusters each labelled by function (e.g. ribosome, flagella)", "Gene Atlas"),
             ("📊 Differential Expression", "Genes that change between conditions, incl. 6 DESeq2 contrasts & mouse_vs_pure", "Differential Expression"),
             ("🛡️ Host Response & HDT", "Dual RNA-seq host immunity, Reactome pathways & Open Targets host-directed therapies", "Host Response"),
             ("🎯 Drug Targets & PDB", "Scorecard, 333 experimental PDB structures, Schrödinger docking & ChEMBL IC50/Ki", "Drug Targets"),
             ("🏥 Clinical Trials & Drugs", "13 ClinicalTrials.gov studies, FDA pharmacology, CNS MPO & 578 ChEMBL MICs", "Clinical Trials & Literature")]
    cols = st.columns(3)
    for i, (t, d, pg) in enumerate(tiles):
        with cols[i % 3]:
            st.markdown(f"<div class='tile'><h4>{t}</h4><p>{d}</p></div>", unsafe_allow_html=True)
            if st.button("Open →", key=f"tile{i}", width="stretch"):
                goto(pg)
    st.markdown("<br><small class='src'>Built from public SRA/ENA data aligned to <i>B. pseudomallei</i> "
                "K96243. Annotation: UniProt · GO · KEGG · CARD · VFDB. See <b>About</b> for methods, "
                "formulas &amp; citation.</small>", unsafe_allow_html=True)

# ================================================================ GENE EXPLORER
elif PAGE == "Gene Explorer":
    header("Gene Explorer",
           "Look up any gene by its symbol (e.g. sctN, gyrA), product or function. "
           "The locus-tag ID is shown in the results, not in the picker.")
    if "ge_search" not in st.session_state:
        st.session_state.ge_search = "sctN"
    term = st.text_input("Search", key="ge_search")
    like = f"%{term.strip()}%"
    hits = q("""SELECT Gene, Gene_Name_Final AS Symbol, Product_Final AS Product
                FROM genes WHERE Gene_Name_Final LIKE ? OR Product_Final LIKE ? OR Function LIKE ? OR Gene LIKE ?
                ORDER BY (Gene_Name_Final IS NULL), Gene_Name_Final LIMIT 100""",
             params=[like, like, like, like]) if term.strip() else \
           q("SELECT Gene, Gene_Name_Final AS Symbol, Product_Final AS Product FROM genes "
             "WHERE Gene_Name_Final IS NOT NULL ORDER BY Gene_Name_Final LIMIT 100")
    if not len(hits):
        st.warning("No matches — try another term."); st.stop()
    hits["display"] = hits.apply(lambda r: (str(r.Symbol) if pd.notna(r.Symbol) and str(r.Symbol).strip()
                                            else str(r.Product or "unnamed")), axis=1)
    labels = [f"{d}  ·  {p}" if pd.notna(p) else d for d, p in zip(hits.display, hits.Product)]
    labels = [l if labels.count(l) == 1 else f"{l}  ⟨{i+1}⟩" for i, l in enumerate(labels)]
    hits = hits.assign(_label=labels)
    pick = st.selectbox(f"{len(hits)} matches", hits._label)
    g = hits.loc[hits._label == pick, "Gene"].iloc[0]
    r = q("SELECT * FROM v_gene_summary WHERE Gene=?", params=[g]).iloc[0]

    st.markdown(f"""<div class='entry-head'>
      <span class='sym'>{r.Gene_Name or r.Product[:40]}</span>
      &nbsp; <span class='loc'>{r.Gene}</span> &nbsp; {"· UniProt "+str(r.UniProt) if r.UniProt else ""}
      <div style='margin-top:.3rem;color:#33445e'>{r.Product}</div>
    </div>""", unsafe_allow_html=True)
    badges = ""
    if r.Is_Virulence: badges += "<span class='badge b-vir'>🦠 virulence factor</span>"
    if r.Is_AMR: badges += "<span class='badge b-amr'>💊 resistance homolog</span>"
    if r.Broad_Spectrum: badges += f"<span class='badge b-broad'>🌍 broad-spectrum · {int(r.Conservation_breadth)} species</span>"
    if r.Druggable_Family: badges += f"<span class='badge b-drug'>🎯 {r.Druggable_Family}</span>"
    if badges: st.markdown(badges, unsafe_allow_html=True)

    gx = q("SELECT KEGG, STRING, PDB FROM genes WHERE Gene=?", params=[g]).iloc[0]
    feat = q("SELECT * FROM gene_protein_features WHERE Gene=?", params=[g]) if has_table("gene_protein_features") else pd.DataFrame()
    tab_sum, tab_expr, tab_struct, tab_reg, tab_drug, tab_fn = st.tabs(
        ["📋 Summary", "📈 Expression", "🧬 Structure & sites", "🔗 Regulation & network",
         "💊 Targeting & drugs", "🧠 Function & pathways"])

    # ---------- Summary ----------
    with tab_sum:
        m = st.columns(6)
        m[0].metric("Symbol", str(r.Gene_Name or "—")); m[1].metric("Locus tag", r.Gene)
        m[2].metric("Target Priority", "—" if pd.isna(r.Target_Priority) else f"{r.Target_Priority:.1f} ({r.Target_Tier})",
                    help="Integrated 0–100 drug-target scorecard combining host induction, centrality, virulence, conservation, druggability, structure & accessibility (− AMR).")
        m[3].metric("Host log₂FC", "—" if pd.isna(r.host_log2FC) else f"{r.host_log2FC:.2f}",
                    help="How much more this gene is expressed inside the host vs outside. >1 (padj<0.05) = significantly induced.")
        m[4].metric("Module", str(r.Module or "—")); m[5].metric("EC number", str(r.EC_Number or "—"))
        bullets = []
        if pd.notna(r.Target_Priority):
            bullets.append(f"🎯 **Target Scorecard:** {r.Target_Priority:.1f} / 100 (**{r.Target_Tier}** tier)")
        bullets.append("✅ **Induced inside the host**" if (pd.notna(r.host_log2FC) and r.host_log2FC > 1 and pd.notna(r.host_padj) and r.host_padj < 0.05)
                       else ("🔻 lower inside the host" if (pd.notna(r.host_log2FC) and r.host_log2FC < -1 and pd.notna(r.host_padj) and r.host_padj < 0.05) else "• not strongly host-regulated"))
        if r.Is_Virulence: bullets.append("🦠 **Virulence factor** (VFDB homolog)")
        if r.Is_AMR: bullets.append("💊 **Antibiotic-resistance** homolog (CARD)")
        if r.Druggable_Family: bullets.append(f"🎯 **Druggable family:** {r.Druggable_Family} → {r.Known_Drug_Class}")
        if r.Broad_Spectrum: bullets.append(f"🌍 conserved across {int(r.Conservation_breadth)} pathogen species (broad-spectrum potential)")
        st.markdown("**At a glance**\n\n" + "\n\n".join(f"- {b}" for b in bullets))
        st.write(f"**KEGG:** {r.KEGG or '—'}  ·  **Pfam domains:** {r.Pfam or '—'}")
        if isinstance(r.Function, str) and r.Function.strip():
            st.caption("**Function (UniProt):** " + r.Function[:700])
        if has_table("predicted_function"):
            pf = q("SELECT * FROM predicted_function WHERE Gene=?", params=[g])
            if len(pf):
                p0 = pf.iloc[0]
                st.markdown(f"🔮 **Predicted function (guilt-by-association):** "
                            f"{p0.predicted_theme or p0.predicted_process or '—'}"
                            + (f" — likely *{p0.predicted_pathway}*" if pd.notna(p0.predicted_pathway) else ""))
                st.caption(f"Inferred from {int(p0.n_neighbours)} co-expressed neighbours (max r={p0.max_corr}); "
                           "this gene is otherwise uncharacterised.")
        if has_table("species_comparison"):
            sp = q("SELECT Bthai_ortholog, Bthai_pident, In_Bmallei, Pathogenicity_candidate "
                   "FROM species_comparison WHERE Gene=?", params=[g])
            if len(sp):
                s0 = sp.iloc[0]
                if s0.Pathogenicity_candidate:
                    st.markdown("🧬 **Pathogenicity-determinant candidate** — conserved in pathogenic "
                                "*B. mallei* but **absent in the avirulent model *B. thailandensis***.")
                st.caption("Comparative genomics: *B. thailandensis* ortholog "
                           f"{'yes' if s0.Bthai_ortholog else 'no'}"
                           + (f" ({s0.Bthai_pident:.0f}% id)" if pd.notna(s0.Bthai_pident) else "")
                           + f" · *B. mallei* ortholog {'yes' if s0.In_Bmallei else 'no'}")
        links = []
        if r.UniProt and str(r.UniProt) != "nan":
            links += [f"[UniProt](https://www.uniprot.org/uniprotkb/{r.UniProt})",
                      f"[AlphaFold](https://alphafold.ebi.ac.uk/entry/{r.UniProt})"]
        if pd.notna(gx.KEGG) and str(gx.KEGG).strip():
            links.append(f"[KEGG](https://www.kegg.jp/entry/{str(gx.KEGG).strip().strip(';').split(';')[0]})")
        if pd.notna(gx.STRING) and str(gx.STRING).strip():
            links.append(f"[STRING](https://string-db.org/network/{str(gx.STRING).strip().strip(';').split(';')[0]})")
        links.append(f"[NCBI](https://www.ncbi.nlm.nih.gov/gene/?term={r.Gene})")
        st.markdown("🔗 " + "  ·  ".join(links))
        st.caption(f"Permalink:  `?gene={r.Gene}`  — append to the app URL to open this gene directly.")
        with st.expander("📚 Recent literature (PubMed)"):
            qt = r.Gene_Name if (pd.notna(r.Gene_Name) and str(r.Gene_Name).strip()) else str(r.Product)[:45]
            papers = pubmed(f'"Burkholderia pseudomallei" AND ({qt})')
            if papers:
                for p in papers:
                    st.markdown(f"- [{p['title']}](https://pubmed.ncbi.nlm.nih.gov/{p['pmid']}/) — "
                                f"*{p['journal']}* {p['year']}")
            else:
                st.caption("No recent PubMed hits for this gene + *Burkholderia pseudomallei*.")

    # ---------- Expression ----------
    with tab_expr:
        expr = label_class(q("""SELECT e.tpm, s.Study_Class FROM expression e JOIN samples s
                    ON e.Sample_ID=s.Sample_ID WHERE e.Gene=?""", params=[g]))
        st.caption("Each point is one sample. **TPM** (transcripts per million) lets you compare a gene across samples.")
        st.plotly_chart(px.box(expr, x="Condition", y="tpm", color="Condition", points="all", height=400,
                        labels={"tpm": "Expression (TPM)"}), width="stretch")
        if has_table("bmallei_expression"):
            bm = q("SELECT Bmallei_mean_CPM FROM bmallei_expression WHERE Gene=?", params=[g])
            if len(bm):
                bps_cpm = q("SELECT AVG(cpm) m FROM expression WHERE Gene=?", params=[g]).m[0]
                cc = st.columns(2)
                cc[0].metric("B. pseudomallei mean (CPM)", f"{bps_cpm:.0f}")
                cc[1].metric("B. mallei mean (CPM)", f"{bm.iloc[0].Bmallei_mean_CPM:.0f}",
                             help="Clonal sibling pathogen (6 RNA-seq runs) mapped to the BPS genome for comparison.")
        st.markdown("**Differential expression** — log₂FC = fold-change between groups; padj < 0.05 = significant.")
        show(q("SELECT contrast AS Contrast, ROUND(log2FoldChange,2) AS log2FC, ROUND(padj,4) AS padj "
               "FROM differential_expression WHERE Gene=?", params=[g]), width="stretch")

    # ---------- Structure & sites ----------
    with tab_struct:
        if r.UniProt and str(r.UniProt) != "nan":
            if str(r.UniProt) == "Q63P43":
                st.info("ℹ️ **Q63P43 (`tssM`, 1,302 aa)** exceeds the 1,280-residue bacterial TrEMBL cutoff in AlphaFold DB v6; see InterPro domain coordinates below.")
            else:
                st.markdown(f"**Predicted 3D structure** (AlphaFold, coloured N→C). "
                            f"[Open full viewer](https://alphafold.ebi.ac.uk/entry/{r.UniProt})")
                structure_viewer(r.UniProt)
            if pd.notna(gx.PDB) and str(gx.PDB).strip():
                pdbs = [p for p in str(gx.PDB).replace(";", " ").split() if p]
                st.markdown("**Experimental structures (PDB):** " +
                            " · ".join(f"[{p}](https://www.rcsb.org/structure/{p})" for p in pdbs))
        else:
            st.info("No UniProt mapping / structure for this gene.")
        if has_table("experimental_pdb_structures"):
            epdb = q("SELECT pdb_id AS [PDB], resolution_A AS [Res (Å)], method AS [Method], "
                     "bound_ligands AS [Bound ligands], title AS [Title], rcsb_url AS [RCSB] "
                     "FROM experimental_pdb_structures WHERE Gene=? ORDER BY resolution_A ASC", params=[g])
            if len(epdb):
                st.markdown("**🧪 Experimental RCSB PDB structures**")
                show(epdb, width="stretch", column_config={"RCSB": st.column_config.LinkColumn("RCSB")})
        if has_table("alphafold_pae_domains"):
            paeg = q("SELECT seq_length AS [Length], mean_plddt AS [Mean pLDDT], n_rigid_domains AS [# Rigid domains], "
                     "rigid_domain_boundaries AS [PAE rigid domains], interdomain_pae_summary AS [PAE summary] "
                     "FROM alphafold_pae_domains WHERE Gene=?", params=[g])
            if len(paeg) and pd.notna(paeg.iloc[0]["Mean pLDDT"]):
                st.markdown("**📐 AlphaFold v6 pLDDT & PAE rigid-domain boundaries**")
                show(paeg, width="stretch")
        if has_table("interpro_target_domains"):
            iprg = q("SELECT accession AS [Accession], source_db AS [DB], entry_name AS [Domain / site], "
                     "entry_type AS [Type], start_pos AS [Start], end_pos AS [End], "
                     "CASE WHEN is_interpro_n=1 THEN 'InterPro-N (DL)' ELSE 'Standard' END AS [Source] "
                     "FROM interpro_target_domains WHERE Gene=? ORDER BY start_pos ASC", params=[g])
            if len(iprg):
                st.markdown("**🧩 InterPro & InterPro-N domain / catalytic-site architecture**")
                show(iprg, width="stretch", height=240)
        if has_table("foldseek_structural_homologs"):
            fsg = q("SELECT database AS [DB], target_id AS [Homolog ID], description AS [Homolog description], "
                    "ROUND(prob,3) AS [Prob], ROUND(query_cov,1) AS [Q-Cov %], ROUND(seq_identity,1) AS [SeqId %], evalue AS [E-val] "
                    "FROM foldseek_structural_homologs WHERE Gene=? ORDER BY prob DESC, rank ASC LIMIT 12", params=[g])
            if len(fsg):
                st.markdown("**🔎 Foldseek 3D structural homologs** *(PDB100 / CATH50 / AFDB-SwissProt)*")
                show(fsg, width="stretch", height=240)
        if len(feat):
            f0 = feat.iloc[0]
            st.markdown("**Protein features & druggability**")
            c = st.columns(4)
            c[0].metric("Binding sites", int(f0.get("n_binding_site", 0) or 0))
            c[1].metric("Active sites", int(f0.get("n_active_site", 0) or 0))
            c[2].metric("PTMs", int(f0.get("n_ptm", 0) or 0))
            c[3].metric("Accessibility", str(f0.get("Accessibility", "—")))
            if str(f0.get("binding_ligands") or "").strip():
                st.write(f"**Binds:** {f0.binding_ligands}")
            if str(f0.get("subcellular_location") or "").strip():
                st.caption(f"**Location:** {f0.subcellular_location}")
            if str(f0.get("ptm_detail") or "").strip():
                st.caption(f"**PTMs:** {f0.ptm_detail}")
            st.caption("Surface/secreted or membrane proteins are more accessible to antibody/large-molecule drugs; "
                       "cytoplasmic targets need cell-penetrant small molecules.")
        if has_table("schrodinger_sitemap"):
            smg = q("SELECT Site_Rank AS [#], SiteScore, Dscore, Druggability_Class AS [Druggability], "
                    "Volume_A3 AS [Volume (Å³)], Mean_pLDDT AS [pLDDT], Pocket_Residues AS [Pocket residues] "
                    "FROM schrodinger_sitemap WHERE Gene=? ORDER BY Site_Rank", params=[g])
            if len(smg):
                st.markdown("**🔬 Schrödinger SiteMap binding-pocket druggability** *(Dscore ≥ 0.98 = druggable)*")
                show(smg, width="stretch")
        if has_table("schrodinger_docking"):
            dkg = q("SELECT Compound, Docking_Score_kcal_mol AS [Docking score (kcal/mol)], "
                    "Glide_Emodel AS [Glide Emodel], Glide_HBond AS [H-bond] "
                    "FROM schrodinger_docking WHERE Gene=? ORDER BY Docking_Score_kcal_mol ASC LIMIT 12", params=[g])
            if len(dkg):
                st.markdown("**⚡ Schrödinger Glide SP molecular docking**")
                show(dkg, width="stretch", height=240)
        if has_table("variant_genes"):
            vg = q("SELECT n_variants, max_alt_samples FROM variant_genes WHERE Gene=?", params=[g])
            if len(vg):
                st.caption(f"🧬 **Strain variation:** {int(vg.iloc[0].n_variants)} expressed variants across "
                           f"171 high-coverage samples (up to {int(vg.iloc[0].max_alt_samples)} share one). "
                           "RNA-seq-derived (expressed regions); useful for picking conserved drug-target sites.")

    # ---------- Regulation & network ----------
    with tab_reg:
        if has_table("regulatory_edges"):
            regby = q("""SELECT e.Regulator, g.Gene_Name_Final AS Symbol, g.Product_Final AS Product,
                         ROUND(e.Correlation,2) AS Correlation FROM regulatory_edges e
                         JOIN genes g ON e.Regulator=g.Gene WHERE e.Target=? ORDER BY ABS(e.Correlation) DESC LIMIT 15""",
                      params=[g])
            st.markdown("**Putative regulators (transcription factors) of this gene**")
            if len(regby):
                show(regby, width="stretch", height=220)
            else:
                st.caption("No inferred regulator for this gene in the curated network.")
            ntar = q("SELECT COUNT(*) n FROM regulatory_edges WHERE Regulator=?", params=[g]).n[0]
            if ntar:
                st.success(f"This gene acts as a **regulator** of {int(ntar)} target genes (it is a candidate TF).")
        if has_table("operons"):
            opr = q("""SELECT o.Operon_ID, o.n_genes, o.members FROM operons o
                       JOIN genes g ON g.Operon_ID=o.Operon_ID WHERE g.Gene=?""", params=[g])
            if len(opr) and int(opr.iloc[0].n_genes) > 1:
                o0 = opr.iloc[0]
                st.markdown(f"**Predicted operon ({o0.Operon_ID})** — {int(o0.n_genes)} co-transcribed genes: "
                            f"`{o0.members}`  \n<small>Same strand, short intergenic gaps — likely transcribed together "
                            f"and co-regulated.</small>", unsafe_allow_html=True)
        st.markdown("**Top co-expressed genes** (rise/fall together across samples)")
        neigh = q("""SELECT CASE WHEN source=? THEN target ELSE source END AS Gene, weight
                     FROM coexpression_edges WHERE source=? OR target=? ORDER BY ABS(weight) DESC LIMIT 12""",
                  params=[g, g, g])
        if len(neigh):
            neigh = neigh.merge(q("SELECT Gene, Gene_Name_Final AS Symbol, Product_Final AS Product FROM genes"),
                                on="Gene", how="left")
            show(neigh[["Gene", "Symbol", "Product", "weight"]].rename(columns={"weight": "Co-expression"}),
                 width="stretch", height=220)
        else:
            st.caption("Not a node in the co-expression hub network.")
        if has_table("string_ppi_edges"):
            sppi = q("""SELECT CASE WHEN Gene_A=? THEN Gene_B ELSE Gene_A END AS Partner_Gene,
                        CASE WHEN Gene_A=? THEN Symbol_B ELSE Symbol_A END AS Symbol,
                        ROUND(combined_score,3) AS [STRING score], ROUND(escore,3) AS [Experimental],
                        ROUND(dscore,3) AS [Curated DB], ROUND(nscore,3) AS [Neighborhood],
                        CASE WHEN in_atlas_coexpression=1 THEN 'yes' ELSE '' END AS [Also co-expressed],
                        CASE WHEN same_operon=1 THEN 'yes' ELSE '' END AS [Same operon]
                        FROM string_ppi_edges WHERE Gene_A=? OR Gene_B=? ORDER BY combined_score DESC LIMIT 15""",
                     params=[g, g, g, g])
            if len(sppi):
                st.markdown("**🕸️ STRING physical & functional protein interactions** *(NCBI Taxon 272560)*")
                show(sppi, width="stretch", height=220)
        if has_table("gene_coordinates"):
            loc = q("SELECT Chr, Start, End, Strand, Gene_order FROM gene_coordinates WHERE Gene=?", params=[g])
            if len(loc):
                lo = loc.iloc[0]
                st.markdown(f"**Genomic neighbourhood (operon context)** — {lo.Chr}:{int(lo.Start):,}–{int(lo.End):,} ({lo.Strand})")
                if has_table("genomic_islands"):
                    gi = q("SELECT GC, GC3, Island_ID FROM genes WHERE Gene=?", params=[g])
                    if len(gi) and pd.notna(gi.iloc[0].GC):
                        gg = gi.iloc[0]; isl = ""
                        if pd.notna(gg.Island_ID):
                            iv = q("SELECT pathogenicity_island, n_genes FROM genomic_islands WHERE Island_ID=?", params=[gg.Island_ID])
                            if len(iv):
                                isl = (f" · on **genomic island {gg.Island_ID}** ({int(iv.iloc[0].n_genes)} genes"
                                       + (", 🧬 **pathogenicity island**" if iv.iloc[0].pathogenicity_island else "") + ")")
                        st.caption(f"GC {gg.GC}% (genome ≈68%) · GC3 {gg.GC3}%{isl}")
                nb = q("""SELECT c.Gene_order AS Pos, c.Gene, g.Gene_Name_Final AS Symbol,
                          g.Product_Final AS Product, c.Strand FROM gene_coordinates c JOIN genes g ON c.Gene=g.Gene
                          WHERE c.Chr=? AND c.Gene_order BETWEEN ? AND ? ORDER BY c.Gene_order""",
                       params=[lo.Chr, int(lo.Gene_order)-4, int(lo.Gene_order)+4])
                nb["here"] = nb.Gene.map(lambda x: "◀ this gene" if x == g else "")
                show(nb, width="stretch", height=220)

    # ---------- Targeting & drugs ----------
    with tab_drug:
        c = st.columns(3)
        c[0].metric("Target Priority (0–100)",
                    "—" if pd.isna(r.Target_Priority) else f"{r.Target_Priority:.1f} ({r.Target_Tier})")
        c[1].metric("Virulence factor", "Yes" if r.Is_Virulence else "no")
        c[2].metric("Resistance homolog", "Yes" if r.Is_AMR else "no")
        # --- resistance detail for this gene (curated mechanism + host dual-role + coding variants) ---
        if has_table("resistance_mutations"):
            rmg = q('SELECT drug AS Drug, "change" AS [Change / mechanism], mechanism_type AS Type, '
                    "effect AS Effect, reference AS Reference, pmid, doi FROM resistance_mutations WHERE locus_tag=?",
                    params=[g])
            if len(rmg):
                st.markdown("**⚠️ Known resistance mechanism for this gene** (curated, PubMed-verified)")
                show(rmg.drop(columns=["pmid", "doi"]), width="stretch")
                for _, x in rmg[["Reference", "pmid", "doi"]].drop_duplicates().iterrows():
                    st.caption(f"{x['Reference']} — [PubMed](https://pubmed.ncbi.nlm.nih.gov/{x['pmid']}/) · "
                               f"[DOI](https://doi.org/{x['doi']})")
        if has_table("amr_host_profile"):
            ahg = q("SELECT host_lfc, dual_role FROM amr_host_profile WHERE Gene=?", params=[g])
            if len(ahg) and int(ahg.iloc[0].dual_role or 0) == 1:
                st.info(f"🔁 **Dual role:** this resistance-associated gene is also **induced in the host** "
                        f"(host log₂FC {ahg.iloc[0].host_lfc:+.2f}) — a candidate resistance + in-host-survival factor.")
        if has_table("variant_annotations"):
            vag = q("SELECT aa_change AS [AA change], effect AS Effect, AC AS [alt samples], "
                    "matched_drug AS [Known-mutation drug] FROM variant_annotations "
                    "WHERE Gene=? AND effect IN ('missense','nonsense') ORDER BY effect LIMIT 25", params=[g])
            if len(vag):
                st.markdown("**Coding variants in this gene (amino-acid level)**")
                show(vag.drop(columns=["Known-mutation drug"]) if (vag["Known-mutation drug"] == "").all() else vag,
                     width="stretch", height=200)
        if r.Druggable_Family:
            st.success(f"🎯 Belongs to a **validated drug-target family**: {r.Druggable_Family} → {r.Known_Drug_Class}")
        if has_table("chembl_bioactivities"):
            cba = q("""SELECT molecule_chembl_id AS [ChEMBL ID], compound_name AS [Compound],
                       standard_type AS [Assay], standard_relation AS [Rel], standard_value AS [Value],
                       standard_units AS [Units], ROUND(pchembl_value,2) AS [pChEMBL], pubmed_id AS [PMID]
                       FROM chembl_bioactivities WHERE Gene=? ORDER BY (pchembl_value IS NULL), pchembl_value DESC LIMIT 20""",
                    params=[g])
            if len(cba):
                st.markdown("**🧪 Experimental ChEMBL enzyme bioactivities (`IC50` / `Ki` / `Kd`)**")
                show(cba, width="stretch", height=220)
        if has_table("gene_drugs"):
            dr = q("SELECT drug AS Drug, drug_class AS Class, clinical_status AS [Clinical status] "
                   "FROM gene_drugs WHERE Gene=?", params=[g])
            if len(dr):
                st.markdown("**Drugs that target this protein's family**")
                show(dr, width="stretch")
                if has_table("drug_molecules"):
                    imgs = q(f"""SELECT drug, formula, mol_weight, image_url FROM drug_molecules
                                 WHERE drug IN ({",".join("?"*len(dr))}) AND image_url IS NOT NULL""",
                             params=dr.Drug.tolist())
                    if len(imgs):
                        ic = st.columns(min(4, len(imgs)))
                        for i, (_, d) in enumerate(imgs.iterrows()):
                            with ic[i % len(ic)]:
                                st.image(d.image_url, caption=d.drug, width="stretch")
            else:
                st.caption("No drug mapped to this gene's target family (most BPS genes are not established drug targets).")
        st.caption("Drug links are by validated target family (e.g. DNA gyrase → fluoroquinolones), grounded in "
                   "melioidosis therapy. Predicted associations — not treatment guidance.")

    # ---------- Function & pathways ----------
    with tab_fn:
        a, b = st.columns(2)
        with a:
            st.markdown("**Gene Ontology terms**")
            show(q("SELECT aspect AS Aspect, term AS Term FROM gene_go_terms WHERE Gene=?", params=[g]),
                 width="stretch", height=260)
        with b:
            st.markdown("**KEGG pathways**")
            show(q("SELECT pathway_id AS ID, pathway_name AS Pathway FROM gene_kegg_pathways WHERE Gene=?", params=[g]),
                 width="stretch", height=260)

# ================================================================ COMPARE GENES
elif PAGE == "Compare Genes":
    header("Compare Genes",
           "Pick several genes and compare their expression across conditions side by side "
           "(mean TPM per condition). Useful for operons, pathways or candidate target sets.")
    opts = q("SELECT Gene, Gene_Name_Final AS Symbol, Product_Final AS Product FROM genes")
    opts["label"] = opts.apply(lambda r: (f"{r.Symbol} · {r.Product}" if pd.notna(r.Symbol)
                                          else f"{r.Gene} · {r.Product}"), axis=1)
    preset = opts[opts.Gene.isin(["BPS_RS26365", "BPS_RS19195", "BPS_RS27110", "BPS_RS27075"])].label.tolist()
    picks = st.multiselect("Genes to compare (2–20)", opts.label, default=preset, max_selections=20)
    genes = opts[opts.label.isin(picks)].Gene.tolist()
    if len(genes) < 2:
        st.info("Select at least two genes."); st.stop()
    ph = ",".join("?" * len(genes))
    mat = label_class(q(f"""SELECT e.Gene, s.Study_Class, AVG(e.tpm) tpm FROM expression e
            JOIN samples s ON e.Sample_ID=s.Sample_ID WHERE e.Gene IN ({ph})
            GROUP BY e.Gene, s.Study_Class""", params=genes))
    name = dict(zip(opts.Gene, opts.Symbol.fillna(opts.Gene)))
    mat["label"] = mat.Gene.map(lambda x: f"{name.get(x)} ({x})" if pd.notna(name.get(x)) else x)
    piv = mat.pivot(index="label", columns="Condition", values="tpm").fillna(0)
    scale = st.radio("Scale", ["log(TPM+1)", "z-score per gene", "raw TPM"], horizontal=True)
    disp = (np.log1p(piv) if scale == "log(TPM+1)"
            else piv.sub(piv.mean(1), 0).div(piv.std(1).replace(0, 1), 0) if scale == "z-score per gene"
            else piv)
    st.plotly_chart(px.imshow(disp, aspect="auto", height=max(300, 60 + 32 * len(piv)),
                    color_continuous_scale="Tealrose" if scale == "z-score per gene" else "Tealgrn",
                    labels=dict(color=scale)), width="stretch")
    show(piv.round(1).reset_index(), width="stretch")

# ================================================================ BULK LOOKUP
elif PAGE == "Bulk Lookup":
    header("Bulk Lookup",
           "Paste a list of gene symbols or locus tags (any separator) and get a full annotation "
           "table back — function, UniProt, virulence/AMR flags, host induction and drug-target score.")
    txt = st.text_area("Genes", "sctN gyrA rpoB bsaZ tssH folA murA BPS_RS26365", height=100)
    toks = [t.strip() for t in re.split(r"[\s,;|]+", txt) if t.strip()]
    if toks:
        ph = ",".join("?" * len(toks))
        res = q(f"""SELECT Gene, Gene_Name_Final AS Symbol, Product_Final AS Product, UniProt,
                    EC_Number AS EC, KEGG, Pfam, Is_Virulence, Is_AMR, Broad_Spectrum FROM genes
                    WHERE Gene_Name_Final IN ({ph}) OR Gene IN ({ph})""", params=toks + toks)
        res = res.merge(q("SELECT Gene, host_log2FC, DE_Class, Target_Priority, Target_Tier, Druggable_Family "
                          "FROM v_gene_summary"), on="Gene", how="left")
        st.success(f"Matched {len(res)} of {len(toks)} queries")
        show(res, width="stretch", height=420)
        st.download_button("Download CSV", res.to_csv(index=False), "bulk_lookup.csv")
        matched = set(res.Symbol.dropna().str.lower()) | set(res.Gene.str.lower())
        missing = [t for t in toks if t.lower() not in matched]
        if missing:
            st.caption("No match for: " + ", ".join(missing))

# ================================================================ SAMPLE ATLAS
elif PAGE == "Sample Atlas":
    header("Sample Atlas — a map of 212 transcriptomes",
           "Each point is one RNA-seq sample. Samples with similar genome-wide expression sit close "
           "together. Built by PCA → UMAP (GPU) on the 2,000 most variable genes over limma batch-corrected VST.")
    sa = label_class(q("SELECT * FROM atlas_samples"))
    colmap = {"Condition": "Condition", "QC tier": "QC_Tier", "Atlas cluster": "Atlas_Cluster",
              "Study (BioProject)": "study_accession"}
    pick = st.selectbox("Colour the map by", list(colmap))
    fig = px.scatter(sa, x="UMAP1", y="UMAP2", color=colmap[pick],
                     hover_data=["Sample_ID", "Condition", "QC_Tier", "Assignment_Rate"], height=600)
    fig.update_traces(marker=dict(size=11, opacity=.85))
    st.plotly_chart(fig, width="stretch")
    st.caption("**QC tiers:** A = atlas-ready (clean culture) · B = usable · C = low-signal · "
               "D = host-associated (in-vivo; mostly host RNA, little bacterial signal — expected, not a failure).")
    with st.expander("Browse all samples"):
        show(label_class(q("SELECT * FROM samples")), width="stretch", height=320)

# ================================================================ GENE ATLAS
elif PAGE == "Gene Atlas":
    header("Gene Co-expression Atlas",
           "Each point is one of the 3,000 most variable genes, placed so that genes switching on/off "
           "together sit together (GPU gene–gene correlation → UMAP). Groups of co-regulated genes form "
           "clusters GC1–GC12, each labelled below by its dominant biological function.")
    ga = q("SELECT * FROM atlas_genes"); clusters = q("SELECT * FROM atlas_gene_clusters")
    lab = dict(zip(clusters.Gene_Cluster, clusters.label))
    st.markdown("**What each gene cluster does** — its enriched pathway/function and most common products:")
    show(clusters[["Gene_Cluster", "n_genes", "label", "top_kegg", "top_products"]].rename(
         columns={"Gene_Cluster": "Cluster", "n_genes": "# genes", "label": "Functional identity",
                  "top_kegg": "Enriched KEGG pathways", "top_products": "Common products"}),
         width="stretch", height=300)
    sel = st.selectbox("Highlight a cluster on the map", ["(show all clusters)"] +
                       [f"{c} — {lab.get(c,'')}" for c in clusters.Gene_Cluster])
    if sel != "(show all clusters)":
        target = sel.split(" — ")[0]
        ga["_hi"] = (ga.Gene_Cluster == target).map({True: target, False: "other genes"})
        fig = px.scatter(ga, x="UMAP1", y="UMAP2", color="_hi",
                         color_discrete_map={target: "#0e7490", "other genes": "#dcdcdc"},
                         hover_data=["Gene", "Gene_Name", "Product"], height=560,
                         title=f"{target}: {lab.get(target,'')}")
        info = clusters[clusters.Gene_Cluster == target].iloc[0]
        st.info(f"**{target} — {info.label}** · {int(info.n_genes)} genes\n\n"
                f"**Enriched KEGG:** {info.top_kegg}\n\n**Enriched GO:** {info.top_go}\n\n"
                f"**Top products:** {info.top_products}")
    else:
        ga["legend"] = ga.Gene_Cluster.map(lambda c: f"{c}: {lab.get(c,'')}")
        fig = px.scatter(ga, x="UMAP1", y="UMAP2", color="legend",
                         hover_data=["Gene", "Gene_Name", "Product"], height=560)
    fig.update_traces(marker=dict(size=5, opacity=.7))
    st.plotly_chart(fig, width="stretch")

# ================================================================ DIFFERENTIAL EXPRESSION
elif PAGE == "Differential Expression":
    header("Differential Expression",
           "Which genes are turned up or down between two conditions (DESeq2). Pick a comparison; "
           "each point in the volcano is a gene.")
    CONTRAST_DESC = {
        "host_vs_nonhost": "Inside the host vs outside — genes the pathogen switches on during infection.",
        "mouse_vs_pure": "In-vivo mouse infection vs pure culture — direct tissue-infection signature.",
        "host_vs_pure": "Ex-vivo human serum vs pure culture.",
        "stress_vs_pure": "Stress conditions vs pure culture.",
        "biofilm_vs_pure": "Biofilm vs pure culture.",
        "mouse_vs_human": "In-vivo mouse infection vs ex-vivo human serum."}
    contrast = st.selectbox("Comparison", q("SELECT DISTINCT contrast FROM differential_expression").contrast.tolist())
    st.caption(CONTRAST_DESC.get(contrast, "") +
               "  **log₂FC** = log2 fold-change (positive = higher in the first group); "
               "**padj** = BH-adjusted p-value. Significant = padj < 0.05 and |log₂FC| > 1.")
    de = q("SELECT * FROM differential_expression WHERE contrast=? AND padj IS NOT NULL", params=[contrast])
    de = de.merge(q("SELECT Gene, Product_Final AS Product FROM genes"), on="Gene", how="left")
    de["neglog10padj"] = -np.log10(de.padj.clip(lower=1e-300))
    de["Significant"] = (de.padj < 0.05) & (de.log2FoldChange.abs() > 1)
    c1, c2 = st.columns([3, 1])
    with c2:
        st.metric("Genes tested", len(de)); st.metric("Significant", int(de.Significant.sum()))
        lfc = st.slider("min |log₂FC|", 0.0, 6.0, 1.0, 0.5)
        fdr = st.select_slider("max padj", [0.001, 0.01, 0.05, 0.1], value=0.05)
    with c1:
        st.plotly_chart(px.scatter(de, x="log2FoldChange", y="neglog10padj", color="Significant",
                        color_discrete_map={True: "#0e7490", False: "#cbd5e1"},
                        hover_data=["Gene", "Product"], height=520,
                        labels={"log2FoldChange": "log₂ fold-change", "neglog10padj": "−log₁₀ padj"},
                        title=f"Volcano — {contrast.replace('_',' ')}"), width="stretch")
    sig = de[(de.padj <= fdr) & (de.log2FoldChange.abs() >= lfc)].sort_values("log2FoldChange", ascending=False)
    show(sig[["Gene", "Product", "log2FoldChange", "baseMean", "padj"]].rename(
         columns={"log2FoldChange": "log₂FC", "baseMean": "mean expr."}), width="stretch", height=320)

# ================================================================ HOST & INFECTION
elif PAGE == "Host & Infection":
    header("Host & Infection",
           "Where the samples come from (host / specimen / context), which studies include controls, "
           "and the set of genes the pathogen switches on inside the host.")
    samples = q("SELECT * FROM samples")
    c1, c2 = st.columns(2)
    with c1:
        st.plotly_chart(px.bar(samples.Specimen_Context.value_counts().reset_index(),
                        x="count", y="Specimen_Context", orientation="h",
                        labels={"count": "samples", "Specimen_Context": ""},
                        title="Specimen / experimental context"), width="stretch")
    with c2:
        st.plotly_chart(px.pie(samples, names="Host_Organism", title="Host organism", hole=.45),
                        width="stretch")
    st.caption("Fine body-site detail (blood / tissue / pus) is rarely recorded in the source archives; "
               "where present, the raw `Isolation_Source` is shown in the per-sample table.")
    header("Study design — does a study have controls to compare?",
           "`comparable` = the study contains both control/reference and perturbed/case samples.")
    show(q("""SELECT study_accession AS Study, context AS Context, host AS Host, n_samples AS [# samples],
           n_control AS [# control], n_case AS [# case], perturbations AS Perturbations,
           antibiotics AS Antibiotics, comparable AS Comparable FROM study_design ORDER BY n_samples DESC"""),
         width="stretch", height=280)
    st.caption("Ready-made cross-condition comparisons (host vs non-host, stress/biofilm vs pure, "
               "mouse vs human) are on the **Differential Expression** page.")

    # --- per-study methodology map (treatment / exposure / sequencing) ---
    if has_table("study_methodology"):
        header("Study methodology — how each study was done",
               "Per BioProject: what was done (treatment / condition), exposure & timing where the public metadata "
               "states it, the strain, and the full sequencing approach — platform, instrument, library selection, "
               "single/paired-end, strandedness, read length and depth.")
        sm = q("""SELECT study_accession AS Study, study_class AS Context, n_samples AS [# samples],
                  strain AS Strain, treatment_condition AS [Treatment / condition],
                  exposure_timing AS [Exposure / timing], instrument_model AS Instrument, layout AS Layout,
                  strandedness AS Strandedness, library_selection AS [Library selection],
                  read_length_bp AS [Read len (bp)], mean_reads_M AS [Mean reads (M)],
                  total_bases_Gbp AS [Total bases (Gbp)], median_assignment_pct AS [Median assigned %],
                  qc_tiers AS [QC tiers], paper_reference AS Reference
                  FROM study_methodology ORDER BY n_samples DESC""")
        show(sm, width="stretch", height=430)
        st.caption("Sequencing fields (read length / depth) are read from the ENA run records; treatment and exposure "
                   "timing are taken from each study's PubMed-verified publication where one was found, otherwise from "
                   "the ENA sample metadata. Open a BioProject on ENA for full run-level metadata.")
        refs = q("SELECT study_accession, paper_reference, paper_pmid, paper_doi FROM study_methodology "
                 "WHERE paper_pmid IS NOT NULL AND paper_pmid<>'' ORDER BY study_accession")
        if len(refs):
            with st.expander(f"📚 Study publications ({len(refs)} of 18 studies, PubMed-verified) — with exposure times"):
                for _, x in refs.iterrows():
                    st.markdown(f"- **{x.study_accession}** — {x.paper_reference} · "
                                f"[PubMed](https://pubmed.ncbi.nlm.nih.gov/{x.paper_pmid}/) · "
                                f"[DOI](https://doi.org/{x.paper_doi})")
    with st.expander("Per-sample host / specimen / role"):
        show(label_class(q("""SELECT Sample_ID, study_accession, Study_Class, Host_Organism,
             Specimen_Context, Isolation_Source, Sample_Role, Perturbation, Antibiotic, QC_Tier FROM samples""")),
             width="stretch", height=320)
    header("🦠 Pathogen-in-host programme",
           "Genes significantly up-regulated inside the host (host vs non-host, log₂FC > 1 & padj < 0.05). Bubble size = Target Priority.")
    ih = q("SELECT * FROM v_in_host_program")
    m = st.columns(3)
    m[0].metric("Host-induced genes", len(ih)); m[1].metric("…virulence-associated", int(ih.Is_Virulence.fillna(0).sum()))
    m[2].metric("…broad-spectrum conserved", int(ih.Broad_Spectrum.fillna(0).sum()))
    only_vir = st.checkbox("Show virulence-associated genes only")
    view = ih[ih.Is_Virulence == 1] if only_vir else ih
    st.plotly_chart(px.scatter(view.head(300), x="log2FoldChange", y="Centrality",
                    size=view.head(300).Target_Priority.fillna(0).clip(lower=0) + 1,
                    color="Is_Virulence", hover_data=["Gene", "Gene_Name", "Product", "Target_Priority"], height=420,
                    labels={"log2FoldChange": "host induction (log₂FC)", "Centrality": "network centrality"},
                    title="In-host induction vs network centrality"), width="stretch")
    show(view[["Gene", "Gene_Name", "Product", "log2FoldChange", "Centrality",
               "Target_Priority", "Target_Tier", "Is_Virulence", "Broad_Spectrum"]].head(300).rename(
         columns={"Gene_Name": "Symbol", "log2FoldChange": "host log₂FC"}),
         width="stretch", height=300)
    st.markdown("**Pathways enriched in the in-host programme** (hypergeometric test, BH-FDR):")
    show(q("SELECT pathway_name AS Pathway, k_overlap AS [genes in set], n_term AS [pathway size], "
           "ROUND(FDR,4) AS FDR FROM kegg_enrichment WHERE gene_set='in_host_upregulated' ORDER BY FDR LIMIT 12"),
         width="stretch")

# ================================================================ HOST RESPONSE
elif PAGE == "Host Response":
    header("Host Response (dual RNA-seq)",
           "The MOUSE side of infection: reads from infected mouse tissue that did not map to the bacterium "
           "were quantified against the mouse genome (salmon / GRCm39) — the host transcriptome during "
           "B. pseudomallei infection.")
    if not has_table("host_mouse_expression"):
        st.info("Host expression not yet available (mouse quantification still running)."); st.stop()
    he = q("SELECT * FROM host_mouse_expression")
    samp = [c for c in he.columns if c.startswith("ERR")]
    he["mean_TPM"] = he[samp].mean(axis=1)
    st.warning("⚠️ This study (PRJEB49023) has **no uninfected-mouse control**, so this is a *descriptive* "
               "infected-tissue host profile (which mouse genes/immune pathways are active) — not a "
               "differential infected-vs-control analysis. 4 mouse-tissue samples.")
    c1, c2, c3 = st.columns(3)
    c1.metric("Mouse genes detected", f"{(he.mean_TPM>1).sum():,}")
    # immune / inflammation gene flag (symbol-based)
    IMM = r"^(Il\d|Ccl|Cxcl|Tnf|Ifn|Nos2|S100a|Nlrp|Tlr|Casp|Stat|Irf|Cd\d|Ly6|Lcn2|Saa|Ngp|Camp|Mpo|Elane|Defa)"
    he["Immune"] = he.Symbol.fillna("").str.contains(IMM, regex=True)
    c2.metric("Immune/inflammation genes", int((he.Immune & (he.mean_TPM > 1)).sum()))
    c3.metric("Samples", len(samp))

    st.subheader("Top-expressed host genes in infected tissue")
    top = he.sort_values("mean_TPM", ascending=False).head(25)[["Symbol", "Gene_ENS", "mean_TPM", "Immune"]]
    st.plotly_chart(px.bar(top.head(20), x="mean_TPM", y="Symbol", orientation="h", color="Immune",
                    color_discrete_map={True: "#b42318", False: "#0e7490"}, height=560,
                    labels={"mean_TPM": "mean TPM", "Symbol": ""}, title="Host genes (red = immune/inflammation)"),
                    width="stretch")
    show(top.round(1), width="stretch")

    st.subheader("🛡️ Host immune / inflammation response")
    st.caption("Genes matching immune/inflammation families (interleukins, chemokines, S100, interferon, "
               "neutrophil markers…), ranked by expression — the host's reaction to infection.")
    imm = he[he.Immune & (he.mean_TPM > 1)].sort_values("mean_TPM", ascending=False)
    show(imm[["Symbol", "Gene_ENS", "mean_TPM"]].head(40).round(1), width="stretch", height=320)
    if has_table("host_reactome_pathways"):
        header("🧬 Enriched human Reactome immune & defense pathways",
               "Top 200 expressed mouse host genes projected onto curated Human Reactome pathways (FDR ≤ 0.05) — "
               "revealing neutrophil degranulation, innate immunity, cytokine/interferon signaling, and metal sequestration.")
        show(q("SELECT stId AS [Reactome ID], pathway_name AS [Pathway], entities_found AS [Found], "
               "entities_total AS [Pathway size], p_value AS [p-value], fdr AS [FDR], reactome_url AS [Link] "
               "FROM host_reactome_pathways ORDER BY fdr ASC, entities_found DESC LIMIT 30"),
             width="stretch", height=300,
             column_config={"Link": st.column_config.LinkColumn("Reactome")})
    if has_table("host_directed_targets"):
        header("💊 Host-Directed Therapy (HDT) & Nutritional-Immunity Scorecard",
               "Open Targets Platform + Human Protein Atlas mapping of top infected-host effectors — connecting "
               "pathogen siderophores/toxins to host nutritional immunity (S100A8/A9, LCN2) and clinically actionable "
               "host immunomodulators (IL-1β, COX-2/PTGS2, MMP8/Doxycycline, NLRP3/Glyburide, TLR2/4).")
        show(q("SELECT mouse_symbol AS [Mouse], ROUND(mouse_mean_tpm,1) AS [Mean TPM], human_symbol AS [Human], "
               "functional_role AS [Role in infection], max_clinical_phase AS [Max clinical stage], "
               "known_hdt_drugs AS [Known HDT drugs / probes], hpa_subcellular_location AS [HPA location], "
               "safety_notes AS [Clinical / safety notes], opentargets_url AS [Open Targets] "
               "FROM host_directed_targets ORDER BY mouse_mean_tpm DESC"),
             width="stretch", height=380,
             column_config={"Open Targets": st.column_config.LinkColumn("Open Targets")})
    st.download_button("Download full host expression (CSV)", he[["Gene_ENS", "Symbol"] + samp].to_csv(index=False),
                       "mouse_host_expression.csv")

# ================================================================ TARGET SCORECARD
elif PAGE == "Target Scorecard":
    header("Integrated Target Scorecard",
           "One rankable view that combines every line of evidence into a single Target_Priority (0–100): "
           "host induction + network centrality + virulence + broad-spectrum conservation + druggable family "
           "+ 3D structure + surface accessibility (− AMR/resistance penalty).")
    if not has_table("target_scorecard"):
        st.info("Scorecard not yet built."); st.stop()
    sc = q("SELECT * FROM target_scorecard")
    c = st.columns(4)
    c[0].metric("Top-tier targets", int((sc.Tier == "Top").sum()))
    c[1].metric("Strong", int((sc.Tier == "Strong").sum()))
    f_vir = c[2].checkbox("Virulence only", value=True)
    f_drug = c[3].checkbox("Druggable family only")
    view = sc.copy()
    if f_vir: view = view[view.Is_Virulence == 1]
    if f_drug: view = view[view.Druggable_Family.notna()]
    st.plotly_chart(px.bar(view.head(20), x="Target_Priority", y="Symbol", orientation="h", color="Tier",
                    hover_data=["Product", "host_log2FC", "Druggable_Family"], height=560,
                    category_orders={"Tier": ["Top", "Strong", "Moderate", "Low"]},
                    labels={"Symbol": "", "Target_Priority": "Target priority (0–100)"},
                    title="Top integrated drug targets"), width="stretch")
    show(view[["Gene", "Symbol", "Product", "Target_Priority", "Tier", "host_log2FC", "Druggable_Family",
               "Known_Drug_Class", "Conservation_breadth", "Accessibility", "Is_Virulence", "Is_AMR",
               "UniProt", "PDB"]].head(200), width="stretch", height=420)
    st.download_button("Download full scorecard (CSV)", sc.to_csv(index=False), "target_scorecard.csv")
    st.caption("Open any gene in **Gene Explorer** for its full report (structure, sites, drugs, regulators).")

# ================================================================ DRUG TARGETS
elif PAGE == "Drug Targets":
    header("Drug Targets",
           "Genes prioritised as antibacterial targets: induced inside the host, central in the network, "
           "virulence-associated, and cross-referenced to validated drug-target families.")
    with st.expander("ℹ️  How targets are scored (formula)"):
        st.markdown("""
**Priority_Index** (0–100) — a composite of:
`2·|log₂FC| (host induction)` + `network degree ÷ 10` + `+15 if virulence-associated`
+ `functional-category bonus (secretion, regulation, transport…)` − `10 if down-regulated`,
then scaled to the maximum.
**Final_Target_Score** (structure branch) = `Priority_Index + 0.8·Priority (conservation proxy)`,
minus 20 if the protein risks host homology.
**Druggable family / known drug class** is assigned by matching the gene to validated antibacterial /
anti-virulence target families (DNA gyrase → fluoroquinolones, T3SS/T6SS → anti-virulence, etc.).
        """)
    tiers = q("SELECT Target_Tier, COUNT(*) n FROM drug_target_prioritization GROUP BY Target_Tier ORDER BY n DESC")
    c1, c2 = st.columns([2, 3])
    with c1:
        st.plotly_chart(px.bar(tiers, x="Target_Tier", y="n", color="Target_Tier",
                        labels={"n": "genes", "Target_Tier": "tier"}), width="stretch")
    with c2:
        st.caption("Known antibacterial / anti-virulence target families found among prioritised targets:")
        show(q("SELECT Druggable_Family AS Family, Known_Drug_Class AS [Drug class], COUNT(*) n "
               "FROM drug_target_crossref WHERE Druggable_Family IS NOT NULL GROUP BY Druggable_Family ORDER BY n DESC"),
             width="stretch", height=240)
    header("⭐ Elite docking candidates (structure-ready)",
           "Top virulence-ATPase targets with a 3-D structure available (AlphaFold).")
    elite = q("""SELECT e.Gene, g.UniProt, e.Protein_ID, e.Product, ROUND(e.Final_Target_Score,1) Score
                 FROM elite_docking_targets e LEFT JOIN genes g ON e.Gene=g.Gene
                 ORDER BY e.Final_Target_Score DESC""")
    elite["AlphaFold"] = elite.UniProt.map(
        lambda u: f"https://alphafold.ebi.ac.uk/entry/{u}" if pd.notna(u) and str(u).strip() else None)
    show(elite, width="stretch", column_config={"AlphaFold": st.column_config.LinkColumn("AlphaFold")})
    if has_table("schrodinger_sitemap"):
        header("🔬 Schrödinger SiteMap druggability & Glide SP docking",
               "Physics-based binding-pocket evaluation (PrepWizard + SiteMap: Dscore ≥ 0.98 = druggable small-molecule pocket) "
               "and Glide SP molecular docking across top virulence ATPases (sctN, bsaS, tssH), membrane/gate subunits (tssL, sctV), and PenA (3W4P).")
        show(q("SELECT Symbol, Gene, Structure_Source AS [Structure], Mean_pLDDT AS [pLDDT], SiteScore, Dscore, "
               "Druggability_Class AS [Druggability], Volume_A3 AS [Volume (Å³)], Balance "
               "FROM schrodinger_sitemap WHERE Site_Rank=1 ORDER BY Dscore DESC"), width="stretch")
    if has_table("schrodinger_docking"):
        tsel = st.selectbox("Inspect Glide SP docking poses for target",
                            q("SELECT DISTINCT Target_Symbol FROM schrodinger_docking ORDER BY Target_Symbol").Target_Symbol.tolist())
        show(q("SELECT Compound, Docking_Score_kcal_mol AS [Docking score (kcal/mol)], Glide_GScore AS [GScore], "
               "Glide_Emodel AS [Emodel], Glide_Energy AS [Energy], Glide_HBond AS [H-bond] "
               "FROM schrodinger_docking WHERE Target_Symbol=? ORDER BY Docking_Score_kcal_mol ASC LIMIT 15",
               params=[tsel]), width="stretch", height=280)
    if has_table("schrodinger_mmgbsa_selectivity"):
        with st.expander("⚖️ Prime MM-GBSA ΔG_bind & Human Mitochondrial ATP5F1B Selectivity"):
            st.caption("Bacterial vs. human mitochondrial F1-ATPase (ATP5F1B, P06576) counter-screen; positive ΔΔG indicates bacterial selectivity.")
            sel_t = st.selectbox("Select target for MM-GBSA selectivity",
                                 q("SELECT DISTINCT Target_Symbol FROM schrodinger_mmgbsa_selectivity WHERE Target_Symbol<>'ATP5F1B_human' ORDER BY Target_Symbol").Target_Symbol.tolist(),
                                 key="mmgbsa_sel_t")
            show(q("""SELECT Compound, Scoring_Method AS [Method], Docking_Score_kcal_mol AS [Docking],
                             MMGBSA_dG_Bind_kcal_mol AS [MM-GBSA ΔG_bind],
                             Human_ATP5F1B_dG_Bind_kcal_mol AS [Human ATP5F1B ΔG_bind],
                             ddG_Selectivity_vs_ATP5F1B AS [ΔΔG Selectivity],
                             Selectivity_Window AS [Window]
                      FROM schrodinger_mmgbsa_selectivity
                      WHERE Target_Symbol=?
                      ORDER BY (ddG_Selectivity_vs_ATP5F1B IS NULL), ddG_Selectivity_vs_ATP5F1B DESC LIMIT 25""",
                   params=[sel_t]), width="stretch", height=280)
    if has_table("experimental_pdb_structures"):
        header("🏛️ Experimental RCSB PDB structures (333 structures · 122 K96243 genes)",
               "Experimentally determined X-ray, cryo-EM and NMR structures of B. pseudomallei proteins, including "
               "ligand-bound beta-lactamases (PenA–taniborbactam 9JSE, OXA-57–meropenem/avibactam 9HPW/9HPY), Omp38–ceftazidime (8JTO), FabI, and GmhA.")
        lig_only = st.checkbox("Show ligand-bound structures only", value=True, key="pdb_lig_only")
        pdb_q = ("SELECT pdb_id AS [PDB], Symbol, Gene, ROUND(Target_Priority,1) AS [Priority], Target_Tier AS [Tier], "
                 "resolution_A AS [Res (Å)], method AS [Method], bound_ligands AS [Bound ligands], title AS [Title], rcsb_url AS [RCSB] "
                 "FROM experimental_pdb_structures"
                 + (" WHERE bound_ligands IS NOT NULL AND bound_ligands<>''" if lig_only else "")
                 + " ORDER BY (Target_Priority IS NULL), Target_Priority DESC, resolution_A ASC LIMIT 200")
        show(q(pdb_q), width="stretch", height=300,
             column_config={"RCSB": st.column_config.LinkColumn("RCSB")})
    if has_table("chembl_bioactivities"):
        header("🧪 ChEMBL single-protein enzyme bioactivities (IC50 / Ki / Kd)",
               "Quantitative biochemical potency records against purified B. pseudomallei protein targets in ChEMBL (e.g. GmhA, Mip, MetAP1, IspF, carbonic anhydrases).")
        show(q("SELECT Gene, uniprot_acc AS [UniProt], target_name AS [Target], compound_name AS [Compound], "
               "molecule_chembl_id AS [ChEMBL ID], standard_type AS [Type], standard_relation AS [Rel], "
               "standard_value AS [Value], standard_units AS [Units], ROUND(pchembl_value,2) AS [pChEMBL], pubmed_id AS [PMID] "
               "FROM chembl_bioactivities WHERE target_type='SINGLE PROTEIN' "
               "ORDER BY (pchembl_value IS NULL), pchembl_value DESC LIMIT 120"),
             width="stretch", height=280)
    if has_table("qsar_model_benchmarks") and has_table("sali_activity_cliffs"):
        with st.expander("📈 Scaffold-Split QSAR Benchmarks & SALI Activity Cliffs"):
            st.caption("Regularized & ensemble QSAR models evaluated across all 183 curated ChEMBL B. pseudomallei compounds (4 endpoints), plus top SALI cliffs.")
            show(q("""SELECT Target, Feature_Set, Model, ROUND(Train_CV_R2, 3) AS [CV R²],
                             ROUND(Test_R2, 3) AS [Scaffold Test R²], ROUND(Test_RMSE, 3) AS [Test RMSE]
                      FROM qsar_model_benchmarks
                      ORDER BY Target, Train_CV_R2 DESC"""), width="stretch", height=240)
            show(q("""SELECT Endpoint, Compound_1, Compound_2, ROUND(Activity_1, 2) AS [Act 1],
                             ROUND(Activity_2, 2) AS [Act 2], ROUND(Delta_Activity, 2) AS [ΔAct],
                             ROUND(Similarity, 3) AS [Tanimoto], ROUND(SALI, 1) AS [SALI]
                      FROM sali_activity_cliffs
                      ORDER BY SALI DESC LIMIT 40"""), width="stretch", height=240)
    known_only = st.checkbox("Show only targets with known-drug-family / ChEMBL / DrugBank evidence")
    sql = ("SELECT Gene, Gene_Name_Final AS Symbol, Product_Final AS Product, ROUND(Priority_Index,1) Priority, "
           "Target_Tier AS Tier, Druggable_Family AS Family, Known_Drug_Class AS [Drug class], Example_Drugs AS [Example drugs], "
           "Broad_Spectrum, Conservation_breadth AS [conserved in N spp.], Is_Virulence "
           "FROM drug_target_crossref" + (" WHERE Known_Target_Evidence=1" if known_only else "") +
           " ORDER BY Priority_Index DESC LIMIT 300")
    show(q(sql), width="stretch", height=360)

# ================================================================ DRUGS
elif PAGE == "Drugs":
    header("Drugs",
           "Antibacterial & anti-virulence drugs relevant to B. pseudomallei — chemical structure, the "
           "molecular target family each hits, melioidosis clinical status, and how many atlas genes fall in that family.")
    drugs = q("SELECT drug, drug_class, target_family, clinical_status FROM drugs")
    mol = q("SELECT * FROM drug_molecules") if has_table("drug_molecules") \
        else pd.DataFrame(columns=["drug", "image_url", "smiles"])
    cnt = q("SELECT Druggable_Family AS target_family, COUNT(*) n FROM drug_target_crossref "
            "WHERE Druggable_Family IS NOT NULL GROUP BY Druggable_Family")
    tab = drugs.merge(cnt, on="target_family", how="left").merge(
        mol[["drug", "formula", "mol_weight", "pubchem_cid"]], on="drug", how="left")
    tab["n"] = tab["n"].fillna(0).astype(int)
    tab = tab.rename(columns={"drug": "Drug", "drug_class": "Class", "target_family": "Target family",
                              "clinical_status": "Clinical status / use", "n": "# atlas genes",
                              "formula": "Formula", "mol_weight": "MW", "pubchem_cid": "PubChem CID"})
    show(tab, width="stretch", height=460)
    st.caption("⚠️ For research / translational use — not clinical treatment guidance. "
               "Melioidosis therapy must follow current clinical guidelines.")

    st.markdown("<div class='section-title'>Chemical structures</div>", unsafe_allow_html=True)
    gal = mol[mol.image_url.notna()] if len(mol) else mol
    cols = st.columns(4)
    for i, (_, d) in enumerate(gal.iterrows()):
        with cols[i % 4]:
            st.image(d.image_url, caption=f"{d.drug}", width="stretch")
            st.caption(f"{d.formula or ''} · MW {d.mol_weight or '—'}")

    st.markdown("<div class='section-title'>Drug detail</div>", unsafe_allow_html=True)
    sel = st.selectbox("Drug", sorted(q("SELECT DISTINCT drug FROM gene_drugs").drug))
    md = mol[mol.drug == sel]
    a, b = st.columns([1, 2])
    if len(md) and pd.notna(md.iloc[0].get("image_url")):
        m0 = md.iloc[0]
        with a:
            st.image(m0.image_url, width="stretch")
        with b:
            st.write(f"**{sel}**")
            st.write(f"Formula **{m0.formula}** · MW **{m0.mol_weight}** · PubChem [{int(m0.pubchem_cid)}]"
                     f"(https://pubchem.ncbi.nlm.nih.gov/compound/{int(m0.pubchem_cid)})")
            if "XLogP" in m0 and pd.notna(m0.get("XLogP")):
                dl = "✅ drug-like" if m0.get("Drug_like") else "⚠️ fails Lipinski"
                st.write(f"LogP **{m0.XLogP}** · H-bond donors **{m0.HBD:.0f}** · acceptors **{m0.HBA:.0f}** · "
                         f"Lipinski violations **{m0.Lipinski_violations:.0f}** — {dl}")
            if pd.notna(m0.get("smiles")):
                st.code(m0.smiles, language=None)
    st.markdown("**Atlas genes in this drug's target family**")
    show(q("SELECT Gene, Symbol, Druggable_Family AS [Target family], clinical_status AS [Clinical status] "
           "FROM gene_drugs WHERE drug=?", params=[sel]), width="stretch", height=260)
    if has_table("drug_fda_pharmacology"):
        fph = q("SELECT * FROM drug_fda_pharmacology WHERE atlas_drug=? OR compound=?", params=[sel, sel])
        if len(fph):
            p0 = fph.iloc[0]
            with st.expander(f"📋 FDA / PubChem Clinical Pharmacology & Safety Monograph — {sel}", expanded=True):
                if pd.notna(p0.get("trade_names")) and str(p0.trade_names).strip():
                    st.caption(f"**Brand / trade names:** {p0.trade_names}")
                if pd.notna(p0.get("fda_indications")) and str(p0.fda_indications).strip():
                    st.markdown(f"**FDA indications:** {str(p0.fda_indications)[:600]}")
                if pd.notna(p0.get("mechanism_of_action")) and str(p0.mechanism_of_action).strip():
                    st.markdown(f"**Mechanism of action:** {str(p0.mechanism_of_action)[:600]}")
                if pd.notna(p0.get("ghs_safety_summary")) and str(p0.ghs_safety_summary).strip():
                    st.caption(f"**GHS / Safety summary:** {str(p0.ghs_safety_summary)[:400]}")
    if has_table("chembl_drugs_and_warnings"):
        header("🏛️ ChEMBL clinical drug approvals, routes & regulatory warnings",
               "Approved clinical phases, oral vs parenteral dosing routes, WHO ATC codes, and US Black Box / regulatory safety warnings across standard regimens and modern Gram-negative comparators.")
        show(q("SELECT compound AS [Compound], chembl_id AS [ChEMBL ID], max_phase AS [Max phase], "
               "first_approval AS [Approved], oral AS [Oral], parenteral AS [Parenteral], "
               "black_box_warning AS [Black Box], atc_codes AS [ATC], mechanism_of_action AS [Mechanism], "
               "regulatory_warnings AS [Safety warnings], chembl_url AS [ChEMBL] "
               "FROM chembl_drugs_and_warnings ORDER BY max_phase DESC, compound"),
             width="stretch", height=320,
             column_config={"ChEMBL": st.column_config.LinkColumn("ChEMBL")})
    if has_table("medchem_descriptors"):
        header("⚗️ RDKit medicinal chemistry, CNS MPO (neuro-melioidosis) & Gram-negative porin permeation",
               "Pfizer CNS MPO (≥ 4.0 = high BBB desirability for CNS melioidosis, e.g. Sulfamethoxazole 5.23 + Trimethoprim 4.98), "
               "synthetic accessibility (SA_Score), PAINS/Brenk alerts, and Gram-negative eNTRY outer-membrane permeation.")
        show(q("SELECT compound AS [Compound], category AS [Category], ROUND(MW,1) AS [MW], ROUND(cLogP,2) AS [cLogP], "
               "ROUND(TPSA,1) AS [TPSA], RotB, ROUND(QED,2) AS [QED], ROUND(SA_Score,2) AS [SA Score], "
               "ROUND(CNS_MPO,2) AS [CNS MPO], pH74_formal_charge AS [Charge pH 7.4], "
               "CASE WHEN gram_neg_entry_favorable=1 THEN '✅ Favorable' ELSE '—' END AS [Gram-neg eNTRY], "
               "PAINS_alerts AS [PAINS] FROM medchem_descriptors ORDER BY CNS_MPO DESC"),
             width="stretch", height=340)
    if has_table("chembl_bioactivities"):
        header("🧫 ChEMBL whole-cell B. pseudomallei susceptibility (MIC / MIC90)",
               "578 experimental whole-cell antibacterial MIC / MIC50 / MIC90 records from ChEMBL across K96243, 1026b, clinical isolates, and efflux mutants.")
        show(q("SELECT compound_name AS [Compound], molecule_chembl_id AS [ChEMBL ID], standard_type AS [Endpoint], "
               "standard_relation AS [Rel], standard_value AS [Value], standard_units AS [Units], "
               "assay_description AS [Assay], document_year AS [Year], pubmed_id AS [PMID] "
               "FROM chembl_bioactivities WHERE target_type='ORGANISM' ORDER BY document_year DESC LIMIT 150"),
             width="stretch", height=300)
    if has_table("schrodinger_admet"):
        header("🧪 Schrödinger LigPrep + QikProp 3D ADMET profile",
               "3D OPLS4-minimised conformers (Epik pH 7.0) evaluated by QikProp: #stars (0–5 = drug-like), "
               "QPlogPo/w, aqueous solubility (QPlogS), blood-brain barrier (QPlogBB — relevant to CNS melioidosis), "
               "hERG cardiotoxicity (QPlogHERG), and predicted % human oral absorption.")
        show(q("SELECT compound AS Compound, category AS Category, mol_MW AS MW, qikprop_stars AS [#stars], "
               "QPlogPo_w AS [QPlogPo/w], QPlogS, QPlogBB_CNS AS [QPlogBB (CNS)], QPlogHERG, "
               "Pct_Human_Oral_Absorption AS [% Oral Absorption] FROM schrodinger_admet"),
             width="stretch", height=340)

# ================================================================ CLINICAL TRIALS & LITERATURE
elif PAGE == "Clinical Trials & Literature":
    header("Clinical Trials & Translational Literature",
           "Live-curated ClinicalTrials.gov melioidosis trial registry linked to Atlas drugs, alongside 90 open-access "
           "translational melioidosis & B. pseudomallei studies from Europe PMC / PubMed.")
    if has_table("clinical_trials"):
        ct = q("SELECT * FROM clinical_trials ORDER BY start_date DESC")
        k1, k2, k3, k4 = st.columns(4)
        k1.metric("Registered trials", len(ct))
        k2.metric("Interventional RCTs", int((ct.study_type == "INTERVENTIONAL").sum()))
        k3.metric("Actively recruiting", int((ct.overall_status == "RECRUITING").sum()))
        k4.metric("Total participants", f"{int(ct.enrollment.fillna(0).sum()):,}")
        st_filt = st.selectbox("Filter by trial status", ["All"] + sorted(ct.overall_status.dropna().unique().tolist()))
        ct_view = ct if st_filt == "All" else ct[ct.overall_status == st_filt]
        show(ct_view[["nct_id", "brief_title", "overall_status", "phase", "study_type", "enrollment",
                      "start_date", "countries", "matched_atlas_drugs", "lead_sponsor", "trial_url"]].rename(
             columns={"nct_id": "NCT ID", "brief_title": "Title", "overall_status": "Status", "phase": "Phase",
                      "study_type": "Type", "enrollment": "N", "start_date": "Start", "countries": "Countries",
                      "matched_atlas_drugs": "Matched Atlas drugs", "lead_sponsor": "Lead sponsor", "trial_url": "Link"}),
             width="stretch", height=360,
             column_config={"Link": st.column_config.LinkColumn("ClinicalTrials.gov")})
    if has_table("curated_literature"):
        header("📚 Curated open-access translational literature (Europe PMC)",
               "90 deduplicated open-access papers across clinical trials & treatment guidelines, transcriptomics, "
               "drug discovery & resistance, and host immunity & diagnostics.")
        lit = q("SELECT * FROM curated_literature ORDER BY cited_by_count DESC")
        c1, c2 = st.columns([2, 3])
        cat_sel = c1.selectbox("Topic category", ["All"] + sorted(lit.topic_category.dropna().unique().tolist()))
        kw = c2.text_input("Filter title / author / matched gene or drug", "")
        lv = lit if cat_sel == "All" else lit[lit.topic_category == cat_sel]
        if kw.strip():
            m = (lv.title.fillna("").str.contains(kw, case=False) |
                 lv.first_author.fillna("").str.contains(kw, case=False) |
                 lv.matched_entities.fillna("").str.contains(kw, case=False))
            lv = lv[m]
        show(lv[["pmid", "pub_year", "first_author", "title", "journal", "cited_by_count",
                 "topic_category", "matched_entities", "europepmc_url"]].rename(
             columns={"pmid": "PMID", "pub_year": "Year", "first_author": "First author", "title": "Title",
                      "journal": "Journal", "cited_by_count": "Citations", "topic_category": "Category",
                      "matched_entities": "Matched drugs / genes", "europepmc_url": "Europe PMC"}),
             width="stretch", height=420,
             column_config={"Europe PMC": st.column_config.LinkColumn("Article")})

# ================================================================ RESISTANCE (AMR)
elif PAGE == "Resistance (AMR)":
    header("Antimicrobial Resistance (AMR)",
           "Genes whose protein sequence is homologous to a known resistance determinant in the CARD "
           "database (blastp ≥ 40% identity). These are predicted from sequence, not measured phenotypes.")
    amr = q("""SELECT g.Gene, g.Gene_Name_Final AS Symbol, g.Product_Final AS Product, g.AMR_hit AS [CARD determinant],
               d.log2FoldChange AS [host log2FC], d.DE_Class AS [host response] FROM genes g
               LEFT JOIN deg_annotated d ON g.Gene=d.Gene WHERE g.Is_AMR=1
               ORDER BY (d.log2FoldChange IS NULL), d.log2FoldChange DESC""")
    abx = q("SELECT Sample_ID, study_accession, Antibiotic FROM samples WHERE Antibiotic IS NOT NULL")
    c = st.columns(3)
    c[0].metric("AMR-homolog genes", len(amr))
    c[1].metric("…induced in host (log₂FC > 1)", int((amr["host log2FC"] > 1).sum()))
    c[2].metric("Antibiotic-exposure samples", len(abx))
    show(amr, width="stretch", height=330)
    header("Mean expression (TPM) of the top AMR genes by condition",
           "Darker = more highly expressed. Shows whether resistance genes are switched on in particular conditions.")
    top = amr.head(20).Gene.tolist()
    if top:
        ph = ",".join("?" * len(top))
        mat = label_class(q(f"SELECT e.Gene, s.Study_Class, AVG(e.tpm) tpm FROM expression e JOIN samples s "
                f"ON e.Sample_ID=s.Sample_ID WHERE e.Gene IN ({ph}) GROUP BY e.Gene, s.Study_Class", params=top))
        piv = mat.pivot(index="Gene", columns="Condition", values="tpm").fillna(0)
        lab = amr.set_index("Gene").Symbol
        piv.index = [f"{i} ({lab.get(i)})" if pd.notna(lab.get(i)) else i for i in piv.index]
        st.plotly_chart(px.imshow(np.log1p(piv), aspect="auto", color_continuous_scale="Tealgrn",
                        labels=dict(color="log(TPM+1)"), height=540), width="stretch")
    if len(abx):
        header("Antibiotic-exposure samples"); show(abx, width="stretch")
    if has_table("variant_genes"):
        header("Strain variation in resistance genes",
               "Expressed variants (RNA-seq, 171 high-coverage samples) in AMR-homolog genes — candidate "
               "resistance-associated polymorphisms. Predicted from transcribed regions; needs validation.")
        show(q("SELECT Symbol, Product, n_variants AS [# variants], max_alt_samples AS [max samples] "
               "FROM variant_genes WHERE Is_AMR=1 AND n_variants>0 ORDER BY n_variants DESC LIMIT 30"),
             width="stretch", height=320)

    # --- resistance genes that are also switched on in the host (dual role) ---
    if has_table("amr_host_profile"):
        header("Resistance genes active in the host  (resistance + survival)",
               "AMR / resistance genes that are ALSO induced inside the host (host_vs_nonhost log₂FC > 1). "
               "Efflux pumps and determinants that may aid both antibiotic resistance and in-host persistence — "
               "a dual role. This links the resistance layer to survival during infection.")
        ah = q("""SELECT COALESCE(NULLIF(NULLIF(Symbol,''),'nan'),Gene) AS Gene, Product,
                  host_lfc AS [host log2FC], in_host_class AS [in-host response],
                  CASE WHEN Is_Virulence=1 THEN 'yes' ELSE '' END AS Virulence,
                  CASE WHEN has_curated_mechanism=1 THEN 'yes' ELSE '' END AS [Known mechanism],
                  n_variants AS [# variants] FROM amr_host_profile WHERE dual_role=1 ORDER BY host_lfc DESC""")
        c = st.columns(3)
        c[0].metric("Resistance genes host-induced", len(ah))
        c[1].metric("…also virulence factors", int((ah.Virulence == 'yes').sum()))
        c[2].metric("…with a known mechanism", int((ah['Known mechanism'] == 'yes').sum()))
        show(ah, width="stretch", height=330)

    # --- curated known resistance mutations (PubMed-verified) ---
    if has_table("resistance_mutations"):
        header("Known resistance mutations (curated, PubMed-verified)",
               "Specific mutations / mechanisms reported to confer resistance in B. pseudomallei, each verified "
               "against a primary study on PubMed. This is published knowledge — a reference catalogue, not "
               "necessarily observed in our (lab-strain) samples.")
        rm = q('SELECT drug AS Drug, gene AS Gene, "change" AS [Change / mechanism], mechanism_type AS Type, '
               "effect AS Effect, evidence AS Evidence, reference AS Reference, pmid, doi "
               "FROM resistance_mutations ORDER BY drug, gene")
        show(rm.drop(columns=["pmid", "doi"]), width="stretch", height=340)
        with st.expander("📚 References (retrieved & verified via PubMed)"):
            for _, x in rm[["Reference", "pmid", "doi"]].drop_duplicates().sort_values("Reference").iterrows():
                st.markdown(f"- {x['Reference']} — [PubMed](https://pubmed.ncbi.nlm.nih.gov/{x['pmid']}/) · "
                            f"[DOI](https://doi.org/{x['doi']})")

    # --- amino-acid-level coding variants in resistance genes ---
    if has_table("variant_annotations"):
        header("Coding variants in resistance genes (amino-acid level)",
               "Expressed RNA-seq variants in AMR/resistance genes translated to protein changes (missense = "
               "amino-acid change). Any that exactly match a curated known resistance mutation are flagged.")
        va = q("""SELECT COALESCE(NULLIF(NULLIF(Symbol,''),'nan'),Gene) AS Gene, aa_change AS [AA change],
                  effect AS Effect, AC AS [alt samples], matched_drug AS [Known-mutation drug]
                  FROM variant_annotations WHERE is_amr_gene=1 AND effect IN ('missense','nonsense')
                  ORDER BY (matches_known_mutation<>'') DESC, effect, Gene LIMIT 60""")
        nmis = int((va.Effect == 'missense').sum())
        nknown = int((va["Known-mutation drug"].fillna("") != "").sum())
        st.caption(f"{len(va)} coding variants shown ({nmis} missense; "
                   + (f"**{nknown} matches a curated clinical resistance mutation**" if nknown
                      else "none match a curated clinical resistance mutation")
                   + "). RNA-seq-derived variants require DNA/phenotypic confirmation.")
        show(va.drop(columns=["Known-mutation drug"]) if (va["Known-mutation drug"] == "").all() else va,
             width="stretch", height=320)

    # --- AMRFinderPlus determinants ---
    if has_table("amrfinder_hits"):
        header("AMRFinderPlus determinants (high-confidence)",
               "Resistance / stress determinants detected by NCBI AMRFinderPlus in the reference proteome, with "
               "curated nomenclature, class and % identity. Complements the CARD-homology set above.")
        show(q("SELECT symbol AS Element, name AS Name, subcls AS Subclass, method AS Method, "
               "ident AS [% identity], cov AS [% coverage], "
               "CASE WHEN already_in_card=1 THEN 'yes' ELSE '' END AS [In CARD set] "
               "FROM amrfinder_hits ORDER BY etype, symbol"), width="stretch")

# ================================================================ NETWORK EXPLORER
elif PAGE == "Network Explorer":
    import collections
    from pyvis.network import Network
    header("Network Explorer",
           "Interactive co-expression network — drag nodes, scroll to zoom, hover for details. "
           "Pick a gene to see its neighbourhood, or a module to see its internal wiring.")
    msum = q("SELECT Module, n_genes, label FROM module_summary") if has_table("module_summary") else pd.DataFrame(columns=["Module", "n_genes", "label"])
    mlabel = dict(zip(msum.Module, msum.label))
    with st.expander("ℹ️  What are 'modules'?  (read me)"):
        st.markdown("**Modules** are *co-expression communities* — groups of genes that switch on and off "
                    "**together** across the 212 samples (found by network community detection). Genes in a "
                    "module usually share a biological role, so the module is named by its dominant function:")
        if len(msum):
            show(msum.rename(columns={"label": "Dominant function", "n_genes": "# genes"}), width="stretch")

    mode = st.radio("View", ["Gene neighbourhood", "Module"], horizontal=True)
    mods = q("SELECT Gene, Module FROM modules"); g2mod = dict(zip(mods.Gene, mods.Module))
    name = q("SELECT Gene, Gene_Name_Final AS S, Product_Final AS P FROM genes")
    lab = {r.Gene: (r.S if pd.notna(r.S) else r.Gene) for r in name.itertuples()}
    prod = dict(zip(name.Gene, name.P))

    if mode == "Gene neighbourhood":
        # Only a subset of genes form the co-expression hub network; restrict the picker to
        # those (most-connected first) so every selection shows a populated graph.
        hub = q("""SELECT g AS Gene, COUNT(*) AS deg FROM
                   (SELECT source AS g FROM coexpression_edges UNION ALL SELECT target AS g FROM coexpression_edges)
                   GROUP BY g ORDER BY deg DESC""")
        gl = hub.merge(name, on="Gene", how="left")
        gl["disp"] = gl.apply(lambda r: (f"{r.S} · {r.P}" if pd.notna(r.S) else f"{r.Gene} · {r.P}")
                              + f"  ·  {int(r.deg)} links", axis=1)
        st.caption(f"{len(gl)} genes form the co-expression hub network — pick any to see its neighbourhood.")
        pick = st.selectbox("Gene (most-connected first)", gl.disp, index=0)
        center = gl.loc[gl.disp == pick, "Gene"].iloc[0]
        ne = q("""SELECT CASE WHEN source=? THEN target ELSE source END AS nb, weight FROM coexpression_edges
                  WHERE source=? OR target=? ORDER BY ABS(weight) DESC LIMIT 25""", params=[center, center, center])
        nodes = [center] + ne.nb.tolist()
        if len(nodes) < 2:
            st.info("This gene has no edges in the co-expression hub network."); st.stop()
    else:
        opts = [f"{r.Module} — {r.label}" for r in msum.itertuples()] or sorted(mods.Module.unique())
        sel = st.selectbox("Module", opts); msel = sel.split(" — ")[0]
        center = None; nodes = mods[mods.Module == msel].Gene.tolist()
        if len(msum):
            mr = msum[msum.Module == msel].iloc[0]
            st.info(f"**{msel} — {mr.label}** · {int(mr.n_genes)} genes (co-expressed together).")

    ph = ",".join("?" * len(nodes))
    ed = q(f"SELECT source, target, weight FROM coexpression_edges WHERE source IN ({ph}) AND target IN ({ph})",
           params=nodes + nodes)
    if not len(ed):
        st.info("No co-expression edges among these genes."); st.stop()
    deg = collections.Counter()
    for r in ed.itertuples():
        deg[r.source] += 1; deg[r.target] += 1
    keep = {n for n in nodes if deg.get(n, 0) > 0 or n == center}
    # keep the graph legible: in large modules show only the most-connected genes
    MAX_NODES = 60
    capped_from = 0
    if len(keep) > MAX_NODES:
        capped_from = len(keep)
        ranked = [n for n, _ in deg.most_common() if n in keep]
        sel_nodes = ranked[:MAX_NODES]
        if center and center not in sel_nodes:
            sel_nodes = [center] + ranked[:MAX_NODES - 1]
        keep = set(sel_nodes)
    # co-expression modules are near-complete graphs (every gene correlates with every other),
    # so show only the strongest edges — the backbone — instead of a hairball, then drop any
    # genes left without a connection.
    MAX_EDGES = 200
    ed = ed[ed.source.isin(keep) & ed.target.isin(keep)]
    if len(ed) > MAX_EDGES:
        ed = ed.assign(_w=ed.weight.abs()).nlargest(MAX_EDGES, "_w").drop(columns="_w")
    connected = set(ed.source) | set(ed.target)
    keep = {n for n in keep if n in connected or n == center}

    palette = ["#1f77b4", "#ff7f0e", "#2ca02c", "#9467bd", "#8c564b", "#e377c2", "#17becf", "#bcbd22", "#0e7490"]
    umods = sorted({g2mod.get(n) for n in keep if g2mod.get(n)})
    mcol = {m: palette[i % len(palette)] for i, m in enumerate(umods)}

    net = Network(height="600px", width="100%", bgcolor="#ffffff", font_color="#22333b", cdn_resources="remote")
    # Stabilise the layout, then STOP: run physics for a fixed number of iterations,
    # fit the result into view, and let it settle (high damping + minVelocity) instead of
    # jittering forever. centralGravity keeps nodes on-screen; avoidOverlap keeps labels legible.
    net.set_options('''{
      "physics": {
        "enabled": true,
        "solver": "barnesHut",
        "barnesHut": {"gravitationalConstant": -5000, "centralGravity": 0.45,
                      "springLength": 110, "springConstant": 0.05, "damping": 0.85, "avoidOverlap": 0.6},
        "stabilization": {"enabled": true, "iterations": 600, "updateInterval": 30, "fit": true},
        "minVelocity": 2.0, "maxVelocity": 20, "timestep": 0.35
      },
      "interaction": {"hover": true, "dragNodes": true, "dragView": true, "zoomView": true, "tooltipDelay": 120},
      "nodes": {"shape": "dot",
                "font": {"size": 18, "face": "Inter, Helvetica, Arial, sans-serif",
                         "strokeWidth": 5, "strokeColor": "#ffffff", "color": "#1a2733"}},
      "edges": {"smooth": false, "color": {"color": "#c4d0db", "opacity": 0.55}}
    }''')
    for n in keep:
        mod = g2mod.get(n)
        net.add_node(n, label=str(lab.get(n, n)),
                     title=f"{lab.get(n, n)} ({n}) — {str(prod.get(n, ''))[:60]} | Module {mod or '—'}"
                           + (f": {mlabel.get(mod, '')}" if mod else ""),
                     color=("#d62728" if n == center else mcol.get(mod, "#b8c6d4")),
                     size=(26 if n == center else 12 + 2 * min(deg.get(n, 0), 12)),
                     borderWidth=(3 if n == center else 1))
    for r in ed.itertuples():
        if r.source in keep and r.target in keep:
            net.add_edge(r.source, r.target, value=float(abs(r.weight)), color="#d3dde6")
    try:
        html = net.generate_html(notebook=False)
    except Exception:
        net.save_graph("/tmp/pvnet.html"); html = open("/tmp/pvnet.html").read()
    components.html(html, height=620)
    if mode == "Gene neighbourhood" and umods:
        st.markdown("**Module colours:** " + "  ·  ".join(
            f"<span style='color:{mcol[m]};font-weight:600'>●</span> {m} ({mlabel.get(m, '?')})" for m in umods),
            unsafe_allow_html=True)
    cap_note = (f" (showing the {len(keep)} most-connected of {capped_from} genes for readability)"
                if capped_from else "")
    st.caption(f"{len(keep)} genes · {len(ed)} edges{cap_note}. The layout settles after a moment, "
               "then stops. Red = focal gene; node size = connectivity. "
               "Drag to rearrange · scroll to zoom · hover for gene details.")

# ================================================================ PATHWAY ENRICHMENT
elif PAGE == "Pathway Enrichment":
    header("Functional Enrichment")
    methods = []
    if has_table("gsea_results"):
        methods.append("GSEA — condition-specific (rank-based)")
    if has_table("ssgsea_by_condition"):
        methods.append("ssGSEA — per-sample pathway activity")
    methods.append("Over-representation (a gene group)")
    method = st.radio("Method", methods, horizontal=True)

    if method.startswith("ssGSEA"):
        st.caption("**ssGSEA** scores *each sample individually* for pathway activity (no contrast needed), "
                   "then we average per condition — so you can see which pathways are active where.")
        coll = q("SELECT DISTINCT term FROM ssgsea_by_condition")
        cond = label_class(q("SELECT * FROM ssgsea_by_condition")).pivot_table(
            index="term", columns="Condition", values="nes")
        # show the most condition-variable pathways
        cond = cond.loc[cond.var(axis=1).sort_values(ascending=False).index]
        npw = st.slider("Pathways to show (most condition-variable)", 10, min(60, len(cond)), 30)
        st.plotly_chart(px.imshow(cond.head(npw), aspect="auto", color_continuous_scale="RdBu_r",
                        color_continuous_midpoint=cond.head(npw).values.mean(), height=max(400, 18*npw),
                        labels=dict(color="activity (NES)")), width="stretch")
        st.caption("Red = higher pathway activity in that condition. Full per-sample scores are in `ssgsea_scores`.")

    elif method.startswith("GSEA"):
        # permutation count (parsed from the table's registry description)
        desc = q("SELECT description FROM _tables WHERE table_name='gsea_results'")
        perms = re.search(r"([\d,]+)\s*permutation", desc.description[0]) if len(desc) else None
        st.caption("**GSEA** ranks *every* gene by its fold-change in a condition (no cutoff), then asks whether "
                   "a pathway's genes sit toward the top (induced) or bottom (repressed). **NES** = normalised "
                   "enrichment score (sign = direction); significance from gene-set permutations"
                   + (f" — **{perms.group(1)} permutations**." if perms else "."))
        c1, c2 = st.columns(2)
        ct = c1.selectbox("Condition (contrast)", q("SELECT DISTINCT contrast FROM gsea_results").contrast.tolist())
        coll = c2.radio("Gene sets", q("SELECT DISTINCT collection FROM gsea_results").collection.tolist(),
                        horizontal=True)
        g = q("SELECT term, ES, NES, pval, FDR, leading_edge FROM gsea_results WHERE contrast=? AND collection=? "
              "ORDER BY NES DESC", params=[ct, coll])
        st.caption(f"Positive NES = enriched in **{ct.split('_vs_')[0]}**; negative = enriched in "
                   f"**{ct.split('_vs_')[-1]}**.")
        topn = g.dropna(subset=["NES"]).sort_values("NES")
        plotdf = pd.concat([topn.head(12), topn.tail(12)]).drop_duplicates("term")
        plotdf["sig"] = plotdf.FDR < 0.25
        st.plotly_chart(px.bar(plotdf, x="NES", y="term", orientation="h", color="sig",
                        color_discrete_map={True: "#0e7490", False: "#cbd5e1"}, height=560,
                        labels={"term": "", "sig": "FDR<0.25"},
                        title=f"GSEA — {ct.replace('_',' ')} ({coll})"), width="stretch")
        TBL = ["term", "NES", "pval", "FDR"]
        st.markdown("**Enriched (induced) — top NES**")
        show(g[g.NES > 0][TBL].head(20).rename(columns={"term": "Term"}).round(3), width="stretch", height=280)
        st.markdown("**Depleted / enriched in comparator — most negative NES**")
        show(g[g.NES < 0].sort_values("NES")[TBL].head(20).rename(columns={"term": "Term"}).round(3),
             width="stretch", height=240)

        # ---- leading-edge gene viewer ----
        st.markdown("<div class='section-title'>🔬 Leading-edge genes</div>", unsafe_allow_html=True)
        st.caption("The **leading edge** is the core subset of a pathway's genes that drives its enrichment "
                   "(those at the top of the ranking up to the peak score). These are the genes actually "
                   "responsible for the signal.")
        opts = g.dropna(subset=["NES"]).reindex(g.NES.abs().sort_values(ascending=False).index)
        pick = st.selectbox("Inspect a pathway", opts.term.tolist())
        row = g[g.term == pick].iloc[0]
        edge = [x for x in str(row.leading_edge or "").replace(",", ";").split(";") if x.strip()]
        st.markdown(f"**{pick}** — NES {row.NES:.2f}, FDR {row.FDR:.3g} · **{len(edge)} leading-edge genes**")
        if edge:
            ph = ",".join("?" * len(edge))
            ann = q(f"SELECT Gene, Gene_Name_Final AS Symbol, Product_Final AS Product, "
                    f"Is_Virulence, Is_AMR FROM genes WHERE Gene IN ({ph})", params=edge)
            lfc = q(f"SELECT Gene, ROUND(log2FoldChange,2) AS log2FC, ROUND(padj,4) AS padj "
                    f"FROM differential_expression WHERE contrast=? AND Gene IN ({ph})", params=[ct] + edge)
            tab = ann.merge(lfc, on="Gene", how="left").sort_values("log2FC", ascending=(row.NES < 0))
            show(tab, width="stretch", height=340)
            st.download_button("Download leading-edge genes (CSV)", tab.to_csv(index=False),
                               f"leading_edge_{ct}_{pick[:20]}.csv")
    else:
        st.caption("**Over-representation (ORA):** hypergeometric P(X≥k) for a fixed gene group "
                   "(a module / the in-host set) vs background. FDR = Benjamini–Hochberg.")
        sets = q("SELECT DISTINCT gene_set FROM kegg_enrichment UNION SELECT DISTINCT gene_set FROM go_enrichment")
        gs = st.selectbox("Gene group", sorted(sets.gene_set))
        a, b = st.columns(2)
        with a:
            st.markdown("**KEGG pathways**")
            show(q("SELECT pathway_name AS Pathway, k_overlap AS k, n_term AS [pathway size], ROUND(FDR,4) AS FDR "
                   "FROM kegg_enrichment WHERE gene_set=? ORDER BY FDR LIMIT 25", params=[gs]),
                 width="stretch", height=420)
        with b:
            st.markdown("**GO terms**")
            show(q("SELECT aspect AS Aspect, GO_term AS Term, k_overlap AS k, n_term AS [term size], ROUND(FDR,4) AS FDR "
                   "FROM go_enrichment WHERE gene_set=? ORDER BY FDR LIMIT 25", params=[gs]),
                 width="stretch", height=420)

# ================================================================ DOWNLOADS
elif PAGE == "Downloads":
    header("Downloads", "Everything is open. The whole atlas is one SQLite file; tables are also flat CSV/Parquet.")
    st.markdown("""
| Asset | Path | Notes |
|---|---|---|
| **SQLite database** | `database/bps_transcriptome.db` | the entire atlas — 81 tables + full-text search + 3 views |
| **Expression matrices** | `data/expression/*.csv, *.parquet` | raw counts, CPM, TPM, DESeq2-normalised, VST, batch-corrected VST |
| **Sample metadata** | `data/samples/sample_metadata.csv` | QC, host, specimen, study design |
| **Gene annotation** | `data/genes/gene_annotation_enriched.csv` | UniProt, EC, GO, KEGG, Pfam |
| **Differential expression** | `data/differential_expression/` | 6 DESeq2 contrasts (incl. `mouse_vs_pure`) |
| **Networks / modules / atlas** | `data/networks · modules · atlas/` | GPU Spearman VST edges, STRING PPIs (2,052), modules, UMAP coordinates |
| **Drug targets / structures** | `data/drug_targets · structures/` | scorecard, 333 RCSB PDBs, InterPro/InterPro-N, AlphaFold PAE, Foldseek, ChEMBL (847), RDKit CNS MPO & Schrödinger |
| **Clinical / HDT / Literature** | `data/clinical · host_response · literature/` | 13 ClinicalTrials.gov studies, FDA pharmacology, Reactome & OpenTargets/HPA HDT, 90 Europe PMC papers |
| **Guided notebook** | `notebooks/BPS_Transcriptome_Atlas.ipynb` | runnable end-to-end tour |
""")
    st.markdown("**Programmatic access (Python):**")
    st.code("import sqlite3, pandas as pd\n"
            "con = sqlite3.connect('database/bps_transcriptome.db')\n"
            "pd.read_sql(\"SELECT * FROM v_gene_summary WHERE Gene='BPS_RS26365'\", con)", language="python")
    st.markdown("**REST API:** `uvicorn webapp.api:app` → interactive docs at `/docs` "
                "(`/genes/{id}`, `/genes/search`, `/drug-targets`, `/resistance`, `/in-host`, `/clusters`).")
    try:
        with open(DB, "rb") as f:
            st.download_button(f"⬇  Download SQLite database ({os.path.getsize(DB)/1e6:.0f} MB)",
                               f, file_name="bps_transcriptome.db")
    except Exception:
        pass

# ================================================================ ABOUT
elif PAGE == "About":
    header("About the BPS Transcriptome Atlas")
    st.markdown(f"""
The **BPS Transcriptome Atlas** harmonises **{int(STATS.s)} public RNA-seq runs** from
**{int(STATS.st)} BioProjects** into one analysis-ready resource for *Burkholderia pseudomallei*,
the bacterium that causes **melioidosis**.

#### Pipeline
featureCounts → DESeq2 (5 contrasts) → co-expression / regulatory networks → functional modules →
adaptive-state scoring → drug-target prioritisation → structure branch. A GPU (NVIDIA A4000) computes
the sample and gene UMAP atlases.

#### Key formulas
- **CPM** = countᵍ ÷ library size × 10⁶
- **TPM** = (countᵍ ÷ gene lengthᵍ) ÷ Σ(count ÷ length) × 10⁶
- **log₂FC / padj** — DESeq2 negative-binomial model; p-values BH-adjusted
- **Enrichment** — hypergeometric P(X ≥ k), BH-FDR
- **Priority_Index** — 2·|log₂FC| + degree⁄10 + virulence/category bonuses, scaled 0–100
- **Adaptive-axis score** — mean VST expression of a curated gene set per sample

#### Annotation
UniProt (names, function, EC), GO, KEGG, Pfam/InterPro; **AMR** flagged vs CARD, **virulence** vs VFDB;
**cross-species conservation** from orthologs in *P. aeruginosa, E. coli, M. tuberculosis, B. mallei*.

#### Quality tiers
**A** atlas-ready (clean culture) · **B** usable · **C** low-signal · **D** host-associated
(in-vivo; mostly host RNA — meaningful for host biology, sparse for expression). Filter by tier for
expression analyses.

#### Reproducibility & citation
`pipeline/run_pipeline.sh` regenerates all outputs from counts; `build/build_all.sh` (`01–39`) rebuilds this package.
Full methods in `docs/METHODS.md`, QC in `docs/QC_REPORT.md`. This atlas re-analyses public data —
please cite **both** this resource **and the original BioProjects** below.
""")
    show(q("SELECT study_accession AS Study, study_title AS Title, n_samples AS [# samples], "
           "study_classes AS Conditions FROM studies ORDER BY n_samples DESC"),
         width="stretch", height=300)

# ================================================================ SQL CONSOLE
elif PAGE == "SQL Console":
    header("SQL Console", "Run read-only SELECT queries directly against the atlas database.")
    ex = st.selectbox("Example query", [
        "SELECT * FROM v_gene_summary WHERE host_log2FC > 3 ORDER BY host_log2FC DESC LIMIT 20",
        "SELECT Gene_Cluster, label, n_genes FROM atlas_gene_clusters",
        "SELECT * FROM drug_target_crossref WHERE Druggable_Family IS NOT NULL",
        "SELECT * FROM study_design",
        "SELECT table_name, n_rows, description FROM _tables ORDER BY n_rows DESC"])
    sql = st.text_area("SQL", ex, height=120)
    if st.button("Run query", type="primary"):
        low = sql.strip().lower()
        if not (low.startswith("select") or low.startswith("with")):
            st.error("Only SELECT / WITH queries are allowed.")
        else:
            try:
                out = q(sql); st.success(f"{len(out)} rows")
                show(out, width="stretch", height=420)
                st.download_button("Download CSV", out.to_csv(index=False), "query_result.csv")
            except Exception as e:
                st.error(str(e))
