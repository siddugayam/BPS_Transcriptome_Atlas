---
title: "BPS Transcriptome Atlas — User Manual"
subtitle: "A practical guide for clinical collaborators"
---

This manual shows you how to use the BPS Transcriptome Atlas web application. It assumes **no bioinformatics background**. If you meet an unfamiliar term, see the accompanying *Plain-English Glossary*. "BPS" means *Burkholderia pseudomallei* (the cause of melioidosis).

> **In one line:** search a gene, drug, or pathway and the Atlas tells you — in plain language — what it does, when the bacterium switches it on, whether it is a drug target, and whether it is linked to resistance.

---

## 1. Getting started

**Opening the Atlas.** The Atlas runs in a normal web browser (Chrome, Edge, Firefox, Safari).

- If your team has deployed it, simply open the web address they give you: `__________________________`
- To run it on your own computer, your bioinformatics colleague can start it with one command:
  `streamlit run webapp/app.py` — then open `http://localhost:8501` in the browser.

**What you see.** A landing page with a large **gene search box**, some headline numbers, and a **navigation menu** (a list of pages, usually on the left). You move around by clicking page names in that menu, or by clicking the tiles on the landing page.

**Tip:** nothing you click can harm the data — explore freely. Every page has a short plain-language description at the top explaining what it shows.

---

## 2. The most common task — look up a gene

This is what you will do 90% of the time.

1. Go to **Gene Explorer** (or type in the search box on the Home page).
2. Start typing a **gene name/symbol** (e.g. `sctN`) or a **keyword** (e.g. `gyrase`, `efflux`). Matching genes appear; pick one. Genes without a common name are found by their **locus tag** (e.g. `BPS_RS26365`).
3. You now see that gene's **target report**, organised into tabs:

| Tab | What it tells you |
|---|---|
| **Summary** | An at-a-glance verdict: what the gene is, its **Target Priority (0–100)** & tier, flags (virulence / resistance / induced-in-host), and an expandable **Recent literature (PubMed)** feed. Start here. |
| **Expression** | How active the gene is across conditions — box/strip charts by condition, and BPS vs. *B. mallei* where available. |
| **Structure & sites** | An interactive **3D protein model** (AlphaFold) you can rotate, plus predicted drug-binding sites, modifications, and where in the cell the protein sits. |
| **Regulation & network** | What switches this gene on/off, which genes it is co-active with, its operon neighbours, and any genomic-island membership. |
| **Targeting & drugs** | Target Priority score, curated resistance mechanisms, coding variants, and drugs relevant to this gene/target with 2D chemical structures. |
| **Function & pathways** | The gene's roles (GO) and pathways (KEGG). |

**How to read the Summary verdict:** a high **Target Priority** (closer to 100) with **virulence = yes** and a strong positive **host log2FC** means "active during infection and a promising target." A **resistance** flag means it is linked to antibiotic resistance.

---

## 3. Guide to every page

**Home** — Landing page. Fastest way to jump to a gene (search box) or browse via the tiles. Shows headline statistics.

**Gene Explorer** — Search and open the per-gene target report (section 2). Your main workspace.

**Bulk Lookup** — Paste a *list* of genes and get a table of key facts for all of them at once. Useful when you already have a candidate list.

**Compare Genes** — Put several genes side by side as a heatmap of activity across conditions. Good for "are these three genes co-regulated?"

**Sample Atlas** — An overview of all 212 samples and the conditions they represent (culture, stress, biofilm, mutant, mouse, human). Use it to understand what data underlies a result.

**Gene Atlas** — Groups genes into clusters/modules of shared behaviour, each with a plain label (e.g. flagellar, quorum-sensing, ribosome). Use the dropdown to see what a cluster does.

**Differential Expression** — The genes that change most between two conditions (a "contrast"). Pick a contrast to see the up- and down-regulated genes, with fold-change and significance. Answers "what does the bug change inside the host?"

**Pathway Enrichment** — The same story at the *pathway* level (whole biological programmes up or down), with three methods available (GSEA, ssGSEA, ORA) and a leading-edge view of the driving genes. Answers "which systems switch on together?"

**Target Scorecard** — The ranked shortlist of candidate drug targets (0–100), filterable and sortable. Start here if your question is "what should we target?"

**Drug Targets** — Genes viewed through a treatment lens, cross-referenced to drug families.

**Drugs** — The melioidosis-aware drug catalogue (ceftazidime, meropenem, co-trimoxazole, doxycycline, and investigational anti-virulence agents), each linked to its target genes, with 2D structures.

**Resistance (AMR)** — The 104 known resistance genes: their mechanism, how strongly they are expressed across conditions, and RNA-based variants. Answers "which genes could drive resistance, and are they active?"

**Host & Infection** — How samples break down by host and specimen type, plus the study design and the pathogen's in-host programme.

**Host Response** — What the *host* (mouse) does during infection — top host/immune genes (e.g. calprotectin). A descriptive companion to the pathogen view.

**Network Explorer** — An interactive graph of genes that act together (co-expression). Pick a hub gene or a module to see its wiring.

**Downloads** — Download the whole database or individual spreadsheets for offline use.

**About** — Methods in brief, quality summary, the list of studies, limitations, and how to cite.

**SQL Console** *(optional, for advanced users)* — Run custom database queries. Not needed for everyday use.

---

## 4. Reading the key numbers

| You see… | It means… | Rule of thumb |
|---|---|---|
| **TPM / CPM** | How active a gene is | Higher = more active. Useful for ranking within a condition. |
| **log2 fold-change** | Size of change between conditions | +1 = 2×, +3 ≈ 8×, +5 ≈ 32×. Positive = up in that condition. |
| **padj / FDR** | Statistical confidence | Below 0.05 = significant. Lower = stronger. |
| **Target Priority (0–100)** | Overall target attractiveness | Top / Strong tiers are the shortlist. |
| **NES** (pathway) | Pathway shifted up/down | Positive = programme turned on in that condition. |
| **QC tier A–D** | Sample quality | A/B are high-confidence; D = mostly host RNA (expected in-host). |

---

## 5. Common tasks ("I want to…")

- **…find candidate drug targets** → **Target Scorecard** (sort by priority; filter to virulence or druggable). Open promising genes in **Gene Explorer**.
- **…see what the bug does inside the host** → **Differential Expression** (host contrast) or **Pathway Enrichment** (host).
- **…check a resistance gene** → **Resistance (AMR)**, or search the gene in **Gene Explorer** and read the Summary flag.
- **…understand a treatment's target** → **Drugs** → pick the drug → see its target genes.
- **…look at a protein's structure / binding site** → **Gene Explorer** → the gene → **Structure & sites** tab.
- **…screen a list of genes I already have** → **Bulk Lookup**.
- **…compare a few genes** → **Compare Genes**.
- **…get the data for my own analysis** → **Downloads**.

---

## 6. Tips and troubleshooting

- **Can't find a gene by name?** Many genes have no common symbol — search by keyword (its product, e.g. "ATPase") or by locus tag (`BPS_RS…`).
- **A page looks empty or odd after an update?** Refresh the browser (Ctrl+Shift+R / Cmd+Shift+R) to clear the cached view.
- **The 3D structure doesn't load?** It is fetched live; wait a moment or try another gene — not every protein has a model.
- **A result seems surprising?** Check the underlying samples in **Sample Atlas** and the significance (padj) — some studies cover only one condition, which the About page explains.
- **Numbers look "predicted"?** Some layers (essentiality, function prediction, RNA variants) are computational predictions and are labelled as such — treat them as leads to validate, not proof.

---

## 7. Important caveats

- The Atlas is a **hypothesis-generation and prioritisation** tool, not a replacement for laboratory or clinical validation.
- **Essentiality** and some **function** calls are **predicted**, not experimentally measured.
- **Variants** come from RNA data and need DNA confirmation.
- Some studies cover a single condition, so a few comparisons are partly confounded (documented in About / QC report).

---

## 8. How to cite

Please cite the Atlas as described on the **About** page (a formal data descriptor and citation file ship with the package). A citable DOI will be added on public release.

---

## Appendix — for your bioinformatics team

- **Run locally:** `streamlit run webapp/app.py` (web app, port 8501); `uvicorn webapp.api:app` (REST API).
- **Self-host:** a Docker image (`bps-atlas`) is provided — `docker compose up` starts the app and API.
- **Data:** the SQLite database (`database/bps_transcriptome.db`, 65 tables + views) and flat CSV/Parquet files under `data/`.
- **Docs:** full methods, schema, data dictionary and QC report are in `docs/`. The build pipeline (`build/…`) regenerates the whole package from cached inputs.

*This manual accompanies the clinician slide deck and the Plain-English Glossary.*
