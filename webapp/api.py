#!/usr/bin/env python3
"""
BPS Transcriptome Atlas — read-only REST API (FastAPI) over the SQLite database.

    pip install fastapi "uvicorn[standard]"
    uvicorn webapp.api:app --reload          # http://localhost:8000/docs

All endpoints return JSON. Interactive docs at /docs (OpenAPI).
"""
import os, re, sqlite3
from typing import Optional
from fastapi import FastAPI, HTTPException, Query

def find_db():
    here = os.path.dirname(os.path.abspath(__file__))
    for p in [os.path.join(here, "..", "database", "bps_transcriptome.db"),
              "database/bps_transcriptome.db"]:
        if os.path.exists(p):
            return os.path.abspath(p)
    raise RuntimeError("database not found")

DB = find_db()
app = FastAPI(title="BPS Transcriptome Atlas API",
              description="Read-only API over the Burkholderia pseudomallei transcriptome & translational atlas (v1.5.0).",
              version="1.5.0")

def con():
    c = sqlite3.connect(DB)
    c.row_factory = sqlite3.Row
    return c

def rows(sql, params=()):
    with con() as c:
        return [dict(r) for r in c.execute(sql, params).fetchall()]

@app.get("/")
def root():
    t = rows("SELECT table_name, n_rows, description FROM _tables ORDER BY table_name")
    meta = rows("SELECT (SELECT COUNT(*) FROM samples) samples, (SELECT COUNT(*) FROM genes) genes, "
                "(SELECT COUNT(DISTINCT study_accession) FROM samples) studies")[0]
    return {"resource": "BPS Transcriptome Atlas", "version": "1.5.0", "stats": meta, "tables": t,
            "endpoints": ["/genes/{gene}", "/genes/{gene}/biochemistry", "/genes/search?q=", "/expression/{gene}",
                          "/de/{contrast}", "/scorecard", "/drug-targets", "/drugs",
                          "/drugs/pharmacology", "/drugs/openfda-labels", "/clinical-trials", "/chembl/bioactivities",
                          "/chembl/qsar",
                          "/in-host", "/samples", "/study-design", "/atlas/samples", "/atlas/genes",
                          "/enrichment/{gene_set}", "/gsea/{contrast}", "/clusters",
                          "/resistance", "/resistance-mutations", "/species-comparison",
                          "/genomic-islands", "/host-mouse", "/host-response/hdt",
                          "/structures/pdb", "/structures/domains/{gene}", "/networks/string",
                          "/schrodinger/sitemap", "/schrodinger/docking", "/schrodinger/selectivity",
                          "/schrodinger/admet",
                          "/literature", "/tables", "/docs"]}

@app.get("/genes/search")
def search(q: str = Query(..., min_length=2), limit: int = 50):
    # Sanitize FTS5 input so hyphens/operators (e.g. 'beta-lactamase', 'BPS-1') never error
    tokens = re.findall(r"[A-Za-z0-9_]+", q)
    if not tokens:
        return {"query": q, "n": 0, "results": []}
    fts_query = " AND ".join(f'"{tok}"*' for tok in tokens)
    r = rows("""SELECT s.Gene, g.Gene_Name_Final AS Gene_Name, g.Product_Final AS Product,
                       ts.Target_Priority, ts.Tier AS Target_Tier
                FROM gene_search s JOIN genes g ON s.Gene=g.Gene
                LEFT JOIN target_scorecard ts ON s.Gene=ts.Gene
                WHERE gene_search MATCH ? LIMIT ?""", (fts_query, limit))
    return {"query": q, "n": len(r), "results": r}

@app.get("/genes/{gene}")
def gene(gene: str):
    r = rows("SELECT * FROM v_gene_summary WHERE Gene=?", (gene,))
    if not r:
        raise HTTPException(404, f"gene {gene} not found")
    go = rows("SELECT GO_ID, aspect, term FROM gene_go_terms WHERE Gene=?", (gene,))
    kegg = rows("SELECT pathway_id, pathway_name FROM gene_kegg_pathways WHERE Gene=?", (gene,))
    pdbs = rows("SELECT pdb_id, resolution_A, method, bound_ligands, title, rcsb_url FROM experimental_pdb_structures WHERE Gene=? ORDER BY resolution_A ASC", (gene,))
    ipr = rows("SELECT accession, source_db, entry_name, entry_type, start_pos, end_pos, is_interpro_n FROM interpro_target_domains WHERE Gene=? ORDER BY start_pos ASC", (gene,))
    chembl = rows("SELECT molecule_chembl_id, compound_name, standard_type, standard_relation, standard_value, standard_units, normalized_value_nM, pchembl_value, pubmed_id FROM chembl_bioactivities WHERE Gene=? ORDER BY normalized_value_nM ASC", (gene,))
    biochem = rows("SELECT * FROM gene_biochemistry_xrefs WHERE Gene=?", (gene,))
    return {**r[0], "biochemistry_xrefs": biochem[0] if biochem else {}, "go_terms": go, "kegg_pathways": kegg, "pdb_structures": pdbs, "interpro_domains": ipr, "chembl_bioactivities": chembl}

@app.get("/genes/{gene}/biochemistry")
def gene_biochemistry(gene: str):
    r = rows("SELECT * FROM gene_biochemistry_xrefs WHERE Gene=?", (gene,))
    if not r:
        raise HTTPException(404, f"gene {gene} not found")
    return r[0]

@app.get("/expression/{gene}")
def expression(gene: str):
    r = rows("""SELECT e.Sample_ID, s.Study_Class, s.QC_Tier, e.tpm, e.cpm, e.count_raw
                FROM expression e JOIN samples s ON e.Sample_ID=s.Sample_ID
                WHERE e.Gene=? ORDER BY e.tpm DESC""", (gene,))
    if not r:
        raise HTTPException(404, f"no expression for {gene}")
    return {"gene": gene, "n_samples": len(r), "expression": r}

@app.get("/de/{contrast}")
def de(contrast: str, max_padj: float = 0.05, min_lfc: float = 1.0, limit: int = 200):
    r = rows("""SELECT d.Gene, g.Product_Final AS Product, d.log2FoldChange, d.baseMean, d.padj
                FROM differential_expression d LEFT JOIN genes g ON d.Gene=g.Gene
                WHERE d.contrast=? AND d.padj<=? AND ABS(d.log2FoldChange)>=?
                ORDER BY ABS(d.log2FoldChange) DESC LIMIT ?""",
             (contrast, max_padj, min_lfc, limit))
    return {"contrast": contrast, "n": len(r), "results": r}

@app.get("/scorecard")
def scorecard(tier: Optional[str] = None, virulence_only: bool = False, limit: int = 200):
    where, params = [], []
    if tier:
        where.append("Tier=?"); params.append(tier)
    if virulence_only:
        where.append("Is_Virulence=1")
    w = ("WHERE " + " AND ".join(where)) if where else ""
    params.append(limit)
    r = rows(f"SELECT * FROM target_scorecard {w} ORDER BY Target_Priority DESC LIMIT ?", tuple(params))
    return {"n": len(r), "results": r}

@app.get("/drug-targets")
def drug_targets(known_only: bool = False, broad_spectrum: bool = False, limit: int = 200):
    where = []
    if known_only:
        where.append("Known_Target_Evidence=1")
    if broad_spectrum:
        where.append("Broad_Spectrum=1")
    w = ("WHERE " + " AND ".join(where)) if where else ""
    r = rows(f"""SELECT Gene, Gene_Name_Final AS Gene_Name, Product_Final AS Product, UniProt,
                 Priority_Index, Target_Tier, Druggable_Family, Known_Drug_Class, Example_Drugs,
                 Broad_Spectrum, Conservation_breadth, Is_Virulence
                 FROM drug_target_crossref {w} ORDER BY Priority_Index DESC LIMIT ?""", (limit,))
    return {"n": len(r), "results": r}

@app.get("/drugs")
def drugs():
    return {"drugs": rows("""SELECT d.drug, d.drug_class, d.target_family, d.clinical_status,
                             m.pubchem_cid, m.formula, m.mol_weight, m.smiles, m.Lipinski_violations, m.Drug_like
                             FROM drugs d LEFT JOIN drug_molecules m ON d.drug=m.drug""")}

@app.get("/in-host")
def in_host(limit: int = 200):
    return {"results": rows("SELECT * FROM v_in_host_program LIMIT ?", (limit,))}

@app.get("/samples")
def samples(study_class: Optional[str] = None, qc_tier: Optional[str] = None):
    q = "SELECT * FROM samples"; p = []; c = []
    if study_class:
        c.append("Study_Class=?"); p.append(study_class)
    if qc_tier:
        c.append("QC_Tier=?"); p.append(qc_tier)
    if c:
        q += " WHERE " + " AND ".join(c)
    return {"results": rows(q, tuple(p))}

@app.get("/atlas/samples")
def atlas_samples():
    return {"results": rows("SELECT * FROM atlas_samples")}

@app.get("/atlas/genes")
def atlas_genes():
    return {"results": rows("SELECT * FROM atlas_genes")}

@app.get("/enrichment/{gene_set}")
def enrichment(gene_set: str, max_fdr: float = 0.05):
    go = rows("SELECT GO_ID, aspect, GO_term, k_overlap, n_term, FDR FROM go_enrichment WHERE gene_set=? AND FDR<=? ORDER BY FDR",
              (gene_set, max_fdr))
    kegg = rows("SELECT pathway_id, pathway_name, k_overlap, n_term, FDR FROM kegg_enrichment WHERE gene_set=? AND FDR<=? ORDER BY FDR",
                (gene_set, max_fdr))
    return {"gene_set": gene_set, "go": go, "kegg": kegg}

@app.get("/gsea/{contrast}")
def gsea(contrast: str, collection: Optional[str] = None, max_fdr: float = 0.25):
    if collection:
        r = rows("SELECT * FROM gsea_results WHERE contrast=? AND collection=? AND FDR<=? ORDER BY ABS(NES) DESC",
                 (contrast, collection, max_fdr))
    else:
        r = rows("SELECT * FROM gsea_results WHERE contrast=? AND FDR<=? ORDER BY ABS(NES) DESC",
                 (contrast, max_fdr))
    return {"contrast": contrast, "n": len(r), "results": r}

@app.get("/clusters")
def clusters():
    return {"gene_clusters": rows("SELECT * FROM atlas_gene_clusters"),
            "modules": rows("SELECT * FROM module_summary")}

@app.get("/resistance")
def resistance():
    amr = rows("SELECT * FROM amr_host_profile ORDER BY dual_role DESC, host_lfc DESC")
    abx = rows("SELECT Sample_ID, study_accession, Antibiotic FROM samples WHERE Antibiotic IS NOT NULL")
    return {"n_amr_genes": len(amr), "amr_genes": amr, "antibiotic_samples": abx}

@app.get("/resistance-mutations")
def resistance_mutations():
    muts = rows("SELECT * FROM resistance_mutations ORDER BY drug, gene")
    matches = rows("SELECT * FROM variant_annotations WHERE matches_known_mutation<>''")
    return {"n_curated": len(muts), "curated_mutations": muts, "observed_matches": matches}

@app.get("/species-comparison")
def species_comparison(candidates_only: bool = True, limit: int = 200):
    w = "WHERE Pathogenicity_candidate=1" if candidates_only else ""
    return {"results": rows(f"SELECT * FROM species_comparison {w} LIMIT ?", (limit,))}

@app.get("/genomic-islands")
def genomic_islands():
    return {"results": rows("SELECT * FROM genomic_islands ORDER BY n_virulence DESC, n_genes DESC")}

@app.get("/host-mouse")
def host_mouse(limit: int = 100):
    return {"results": rows("""SELECT Gene_ENS, Symbol, ERR7428441, ERR7428442, ERR7428443, ERR7428444,
                               ROUND((ERR7428441+ERR7428442+ERR7428443+ERR7428444)/4.0, 2) AS mean_TPM
                               FROM host_mouse_expression ORDER BY mean_TPM DESC LIMIT ?""", (limit,))}

@app.get("/study-design")
def study_design():
    return {"studies": rows("SELECT * FROM study_design ORDER BY n_samples DESC"),
            "methodology": rows("SELECT * FROM study_methodology ORDER BY n_samples DESC")}

@app.get("/schrodinger/sitemap")
def schrodinger_sitemap(gene: Optional[str] = None):
    if gene:
        return {"results": rows("SELECT * FROM schrodinger_sitemap WHERE Gene=? ORDER BY Site_Rank", (gene,))}
    return {"results": rows("SELECT * FROM schrodinger_sitemap ORDER BY Dscore DESC")}

@app.get("/schrodinger/docking")
def schrodinger_docking(target: Optional[str] = None, limit: int = 100):
    if target:
        return {"results": rows("SELECT * FROM schrodinger_docking WHERE Target_Symbol=? OR Gene=? ORDER BY Docking_Score_kcal_mol ASC LIMIT ?",
                                (target, target, limit))}
    return {"results": rows("SELECT * FROM schrodinger_docking ORDER BY Docking_Score_kcal_mol ASC LIMIT ?", (limit,))}

@app.get("/schrodinger/admet")
def schrodinger_admet():
    return {"results": rows("SELECT * FROM schrodinger_admet")}

@app.get("/clinical-trials")
def clinical_trials(status: Optional[str] = None):
    if status:
        r = rows("SELECT * FROM clinical_trials WHERE overall_status=? ORDER BY start_date DESC", (status,))
    else:
        r = rows("SELECT * FROM clinical_trials ORDER BY start_date DESC")
    return {"n": len(r), "results": r}

@app.get("/drugs/pharmacology")
def drugs_pharmacology(compound: Optional[str] = None):
    if compound:
        fda = rows("SELECT * FROM drug_fda_pharmacology WHERE compound=? OR atlas_drug=?", (compound, compound))
        ch = rows("SELECT * FROM chembl_drugs_and_warnings WHERE compound=?", (compound,))
        mc = rows("SELECT * FROM medchem_descriptors WHERE compound=?", (compound,))
    else:
        fda = rows("SELECT * FROM drug_fda_pharmacology")
        ch = rows("SELECT * FROM chembl_drugs_and_warnings")
        mc = rows("SELECT * FROM medchem_descriptors")
    return {"fda_pharmacology": fda, "chembl_warnings": ch, "medchem_descriptors": mc}

@app.get("/drugs/openfda-labels")
def drugs_openfda_labels(compound: Optional[str] = None, boxed_only: bool = False):
    where, params = [], []
    if compound:
        where.append("(compound LIKE ? OR generic_name LIKE ? OR brand_names LIKE ?)")
        like = f"%{compound}%"
        params.extend([like, like, like])
    if boxed_only:
        where.append("has_boxed_warning=1")
    w = ("WHERE " + " AND ".join(where)) if where else ""
    r = rows(f"SELECT * FROM openfda_drug_labels {w} ORDER BY compound ASC", tuple(params))
    return {"n": len(r), "results": r}

@app.get("/chembl/bioactivities")
def chembl_bioactivities(gene: Optional[str] = None, target_type: Optional[str] = None, limit: int = 200):
    where, params = [], []
    if gene:
        where.append("Gene=?"); params.append(gene)
    if target_type:
        where.append("target_type=?"); params.append(target_type)
    w = ("WHERE " + " AND ".join(where)) if where else ""
    params.append(limit)
    r = rows(f"SELECT * FROM chembl_bioactivities {w} ORDER BY (pchembl_value IS NULL), pchembl_value DESC LIMIT ?", tuple(params))
    return {"n": len(r), "results": r}

@app.get("/structures/pdb")
def structures_pdb(gene: Optional[str] = None, ligand_only: bool = False, limit: int = 350):
    where, params = [], []
    if gene:
        where.append("Gene=?"); params.append(gene)
    if ligand_only:
        where.append("bound_ligands IS NOT NULL AND bound_ligands<>''")
    w = ("WHERE " + " AND ".join(where)) if where else ""
    params.append(limit)
    r = rows(f"SELECT * FROM experimental_pdb_structures {w} ORDER BY (Target_Priority IS NULL), Target_Priority DESC, resolution_A ASC LIMIT ?", tuple(params))
    return {"n": len(r), "results": r}

@app.get("/structures/domains/{gene}")
def structures_domains(gene: str):
    ipr = rows("SELECT * FROM interpro_target_domains WHERE Gene=? ORDER BY start_pos ASC", (gene,))
    pae = rows("SELECT * FROM alphafold_pae_domains WHERE Gene=?", (gene,))
    fs = rows("SELECT * FROM foldseek_structural_homologs WHERE Gene=? ORDER BY prob DESC, rank ASC LIMIT 30", (gene,))
    return {"gene": gene, "interpro_domains": ipr, "alphafold_pae": pae, "foldseek_homologs": fs}

@app.get("/networks/string")
def networks_string(gene: Optional[str] = None, min_score: float = 0.7, limit: int = 200):
    if gene:
        r = rows("""SELECT * FROM string_ppi_edges
                    WHERE (Gene_A=? OR Gene_B=?) AND combined_score>=?
                    ORDER BY combined_score DESC LIMIT ?""", (gene, gene, min_score, limit))
    else:
        r = rows("SELECT * FROM string_ppi_edges WHERE combined_score>=? ORDER BY combined_score DESC LIMIT ?", (min_score, limit))
    return {"n": len(r), "results": r}

@app.get("/host-response/hdt")
def host_response_hdt(max_fdr: float = 0.01, limit_pathways: int = 50):
    hdt = rows("SELECT * FROM host_directed_targets ORDER BY mouse_mean_tpm DESC")
    pw = rows("SELECT * FROM host_reactome_pathways WHERE fdr<=? ORDER BY fdr ASC, entities_found DESC LIMIT ?", (max_fdr, limit_pathways))
    return {"n_hdt_targets": len(hdt), "host_directed_targets": hdt, "reactome_pathways": pw}

@app.get("/literature")
def literature(category: Optional[str] = None, q: Optional[str] = None, limit: int = 100):
    where, params = [], []
    if category:
        where.append("topic_category=?"); params.append(category)
    if q:
        like = f"%{q}%"
        where.append("(title LIKE ? OR matched_entities LIKE ? OR first_author LIKE ?)")
        params.extend([like, like, like])
    w = ("WHERE " + " AND ".join(where)) if where else ""
    params.append(limit)
    r = rows(f"SELECT * FROM curated_literature {w} ORDER BY cited_by_count DESC LIMIT ?", tuple(params))
    return {"n": len(r), "results": r}

@app.get("/schrodinger/selectivity")
def schrodinger_selectivity(target: Optional[str] = None, compound: Optional[str] = None):
    where, params = [], []
    if target:
        where.append("(Gene=? OR Target_Symbol=?)"); params.extend([target, target])
    if compound:
        where.append("Compound LIKE ?"); params.append(f"%{compound}%")
    w = ("WHERE " + " AND ".join(where)) if where else ""
    r = rows(f"SELECT * FROM schrodinger_mmgbsa_selectivity {w} ORDER BY (ddG_Selectivity_vs_ATP5F1B IS NULL), ddG_Selectivity_vs_ATP5F1B DESC", tuple(params))
    return {"n": len(r), "results": r}


@app.get("/chembl/qsar")
def chembl_qsar(target: Optional[str] = None, limit_cliffs: int = 50):
    if target:
        bench = rows("SELECT * FROM qsar_model_benchmarks WHERE Target=? ORDER BY Train_CV_R2 DESC", (target,))
        tiers = rows("SELECT * FROM qsar_tukey_tiers WHERE Target=?", (target,))
        cliffs = rows("SELECT * FROM sali_activity_cliffs WHERE Endpoint=? ORDER BY SALI DESC LIMIT ?", (target, limit_cliffs))
    else:
        bench = rows("SELECT * FROM qsar_model_benchmarks ORDER BY Target, Train_CV_R2 DESC")
        tiers = rows("SELECT * FROM qsar_tukey_tiers ORDER BY Target")
        cliffs = rows("SELECT * FROM sali_activity_cliffs ORDER BY SALI DESC LIMIT ?", (limit_cliffs,))
    return {"benchmarks": bench, "tukey_tiers": tiers, "sali_cliffs": cliffs}


@app.get("/tables")
def tables():
    return {"tables": rows("SELECT * FROM _tables ORDER BY table_name")}
