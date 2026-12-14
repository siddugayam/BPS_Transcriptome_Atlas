#!/usr/bin/env python3
"""39_study_methodology.py — map the methodology of each study -> table `study_methodology`.

One row per BioProject: what was done (treatment/condition), exposure/timing where the public metadata
states it, the strain, and the sequencing approach (platform, instrument, library strategy/selection,
single/paired-end, strandedness, read length, depth) plus QC. Sequencing fields aggregate from the
`samples` table; read length / total bases are fetched from the ENA filereport API (cached). Treatment
summaries are curated from the studies' own ENA sample_titles (grounded, not invented).

Run:  /home/beerus/anaconda3/envs/pubtools/bin/python build/39_study_methodology.py
"""
import os, urllib.request, sqlite3
import pandas as pd

BASE = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DB = os.path.join(BASE, "database", "bps_transcriptome.db")
CACHE = os.path.join(BASE, "data", "cache"); os.makedirs(CACHE, exist_ok=True)
ENA = os.path.join(CACHE, "ena_readstats.tsv")

# per BioProject: (treatment/condition, exposure/timing, PMID, DOI, reference).
# Exposure times and references are taken from each study's PubMed-verified publication where one was found;
# where no publication was located (bare ENA/SRA deposits) exposure stays as stated in the sample metadata.
COND = {
 "PRJEB38907":  ("Nitrate / nitrite exposure under biofilm growth (+ macrophage infection model)", "duration not stated in the paper's abstract", "34997073", "10.1038/s41598-021-04053-6", "Mangalea & Borlee 2022, Sci Rep 12:203"),
 "PRJNA638918": ("Eleven host-mimicking stresses (acidic, oxidative/nitrosative, low-iron, nutritional...) - PATHOgenex atlas", "acute stress exposure (PATHOgenex protocol)", "34078900", "10.1038/s41467-021-23588-w", "Avican et al. 2021, Nat Commun 12:3282"),
 "PRJNA413621": ("TctR (Type VI secretion regulator) deletion mutant vs wild-type", "genetic mutant (no exposure)", "", "", ""),
 "PRJNA1313809":("BpsR4 quorum-sensing regulator knockout vs K96243 WT (stress, antibiotic susceptibility, biofilm)", "genetic mutant (meropenem susceptibility phenotyped)", "41313359", "10.1177/00368504251394544", "Rungruengkitkun et al. 2025, Sci Prog 108:368504251394544"),
 "PRJNA312225": ("bprR, bprS and bprRS deletion mutants vs K96243 wild-type", "genetic mutant (no exposure)", "", "", ""),
 "PRJEB47008":  ("Wild-type vs deletion mutant, pellicle biofilm at 28/37 degrees C", "temperature contrast", "", "", ""),
 "PRJNA398168": ("Clinical / host-associated isolates", "not stated", "", "", ""),
 "PRJNA1113347":("Wild-type and gene-knockouts grown in presence of levofloxacin or meropenem", "growth with antibiotic present", "", "", ""),
 "PRJNA706721": ("Biofilm vs planktonic (shedding); transient ceftazidime tolerance", "biofilm grown 72-96 h; ceftazidime challenge on mature biofilm", "34138549", "10.1021/acsinfecdis.1c00003", "Chattagul et al. 2021, ACS Infect Dis 7:2324"),
 "PRJEB49023":  ("Growth in soil medium vs in-host (dual RNA-seq of infected mouse spleen)", "mouse spleen harvested 5 days post-infection", "36856434", "10.1128/spectrum.03835-22", "Ghazali et al. 2023, Microbiol Spectr 11:e0383522"),
 "PRJEB53338":  ("Human plasma (37C) vs soil extract medium (30C) - niche adaptation (strain UKMH10)", "sub-cultured 1:50, harvested at mid-log OD600 0.5", "37018040", "10.1099/mgen.0.000982", "Kong et al. 2023, Microb Genom 9:e000982"),
 "PRJNA1141966":("TetR-like BP1026B_II1561 over-expression / mutant; intracellular pathogenesis", "not applicable (regulator study; late-infection stage)", "39211319", "10.3389/fmicb.2024.1441330", "McMillan et al. 2024, Front Microbiol 15:1441330"),
 "PRJNA1290286":("UKMD286_5293 deletion mutant vs wild-type", "genetic mutant (no exposure)", "", "", ""),
 "PRJNA910203": ("SapR regulator (insertion mutant) vs wild-type strain 1026b", "genetic mutant (no exposure)", "", "", ""),
 "PRJEB49969":  ("B. pseudomallei incubated in healthy human serum (HHS)", "prolonged serum incubation (no linked publication found - deposit only)", "", "", ""),
 "PRJEB6085":   ("High vs low biofilm producers", "biofilm; duration not stated in the paper's abstract", "26092034", "10.1186/s12864-015-1692-0", "Chin et al. 2015, BMC Genomics 16:471"),
 "PRJNA291046": ("Isolated in vitro vs in a mouse infection model, with ceftazidime", "in-vivo infection", "", "", ""),
 "PRJNA416244": ("Growth-media comparison: M9 minimal vs BHI rich (strain D286)", "media contrast", "", "", ""),
}
STRAND = {"0": "unstranded", "1": "stranded (forward)", "2": "stranded (reverse)"}


def ena_readstats(studies):
    if os.path.exists(ENA) and os.path.getsize(ENA) > 200:
        return pd.read_csv(ENA, sep="\t")
    rows = []
    for st in studies:
        if not st or st == "None":
            continue
        url = (f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={st}&result=read_run"
               f"&fields=run_accession,read_count,base_count&format=tsv")
        try:
            with urllib.request.urlopen(url, timeout=45) as r:
                lines = r.read().decode().splitlines()
            for ln in lines[1:]:
                p = ln.split("\t")
                if len(p) >= 3 and p[1] and p[2]:
                    rows.append({"study": st, "run": p[0], "read_count": float(p[1]), "base_count": float(p[2])})
        except Exception as e:
            print(f"  ENA fetch failed for {st}: {e}")
    df = pd.DataFrame(rows)
    if len(df):
        df.to_csv(ENA, sep="\t", index=False)
    return df


con = sqlite3.connect(DB)
s = pd.read_sql("SELECT * FROM samples WHERE study_accession IS NOT NULL", con)
studies = sorted(s.study_accession.dropna().unique())
rs = ena_readstats(studies)

def strains(titles, names):
    import re
    txt = " ".join(str(x) for x in list(titles) + list(names))
    found = set(re.findall(r"\b(K96243|1026b|Bp82|UKMH10|UKMD286|D286|MSHR\d+|Bp1651)\b", txt))
    return ", ".join(sorted(found)) or (str(names.iloc[0]).replace("Burkholderia pseudomallei", "").strip() or "unspecified")

def joinu(series):
    vals = sorted({str(x) for x in series.dropna() if str(x) not in ("", "None", "nan")})
    return ", ".join(vals)

rows = []
for st, g in s.groupby("study_accession"):
    treat, expo, pmid, doi, ref = COND.get(st, ("(condition from sample metadata)", "not stated", "", "", ""))
    rr = rs[rs.study == st] if len(rs) else pd.DataFrame()
    read_len = round((rr.base_count / rr.read_count).mean()) if len(rr) else None
    mean_reads = round(rr.read_count.mean() / 1e6, 1) if len(rr) else round(g.Total_Reads.dropna().mean() / 1e6, 1) if g.Total_Reads.notna().any() else None
    total_bases = round(rr.base_count.sum() / 1e9, 1) if len(rr) else None
    strand = joinu(g.Strand_setting.map(lambda x: STRAND.get(str(x).split(".")[0], str(x))))
    tiers = g.QC_Tier.value_counts().to_dict()
    rows.append(dict(
        study_accession=st, study_title=str(g.study_title.iloc[0])[:180], study_class=joinu(g.Study_Class),
        n_samples=len(g), strain=strains(g.sample_title, g.scientific_name),
        treatment_condition=treat, exposure_timing=expo,
        perturbation=joinu(g.Perturbation), antibiotic=joinu(g.Antibiotic),
        platform=joinu(g.instrument_platform), instrument_model=joinu(g.instrument_model),
        library_strategy=joinu(g.library_strategy), library_selection=joinu(g.library_selection),
        layout=joinu(g.Layout), strandedness=strand,
        read_length_bp=read_len, mean_reads_M=mean_reads, total_bases_Gbp=total_bases,
        median_assignment_pct=round(g.Assignment_Rate.dropna().median(), 1) if g.Assignment_Rate.notna().any() else None,
        qc_tiers="; ".join(f"{k}:{v}" for k, v in sorted(tiers.items())),
        paper_reference=ref, paper_pmid=pmid, paper_doi=doi,
        ena_url=f"https://www.ebi.ac.uk/ena/browser/view/{st}"))

meth = pd.DataFrame(rows).sort_values("n_samples", ascending=False)
meth.to_sql("study_methodology", con, if_exists="replace", index=False)
con.execute("CREATE INDEX IF NOT EXISTS ix_studymeth ON study_methodology(study_accession)")
try:
    reg = pd.read_sql("SELECT * FROM _tables", con); reg = reg[reg.table_name != "study_methodology"]
    ncol = pd.read_sql("PRAGMA table_info(study_methodology)", con).shape[0]
    reg = pd.concat([reg, pd.DataFrame([{"table_name": "study_methodology", "n_rows": len(meth), "n_cols": ncol,
        "description": "Per-study (BioProject) methodology: treatment/condition, exposure/timing, strain, and full "
                       "sequencing approach (platform, instrument, library strategy/selection, SE/PE, strandedness, "
                       "read length, depth/bases from ENA), n_samples and QC."}])], ignore_index=True)
    reg.to_sql("_tables", con, if_exists="replace", index=False)
except Exception as e:
    print("  (_tables update skipped:", e, ")")
con.commit()
print(f"study_methodology: {len(meth)} studies")
print(meth[["study_accession", "study_class", "n_samples", "instrument_model", "layout",
            "read_length_bp", "mean_reads_M", "treatment_condition"]].to_string(index=False, max_colwidth=34))
con.close()
