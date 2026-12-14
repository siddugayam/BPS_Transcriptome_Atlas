#!/usr/bin/env python3
"""
27_function_prediction.py — predict function for uncharacterised genes by
"guilt-by-association": each unknown gene inherits the most common KEGG pathway /
GO term / product theme of its strongest co-expression neighbours (correlation of
batch-corrected VST profiles). Local; GPU-accelerated correlation if available.

Output: predicted_function table + data/genes/predicted_function.csv
"""
import os, re, sqlite3
from collections import Counter
import numpy as np
import pandas as pd

PKG = os.path.join(os.getcwd(), "BPS_Transcriptome_Atlas")
DB = os.path.join(PKG, "database", "bps_transcriptome.db")
con = sqlite3.connect(DB)

vpath = next((p for p in [os.path.join(os.getcwd(), "counts", "vst_batch_corrected.csv"),
                          os.path.join(PKG, "data", "expression", "counts_vst_batch_corrected.csv"),
                          os.path.join(os.getcwd(), "counts", "deseq2_vst_counts.csv"),
                          os.path.join(PKG, "data", "expression", "counts_vst.csv")] if os.path.exists(p)), None)
vst = pd.read_csv(vpath).rename(columns={pd.read_csv(vpath, nrows=0).columns[0]: "Gene"}).set_index("Gene")
# Restrict to Tier A/B (>=20% assigned) samples to prevent zero-inflated Tier C/D sparsity bias
good_samps = pd.read_sql("SELECT Sample_ID FROM samples WHERE Assignment_Rate >= 20", con).Sample_ID.tolist()
keep_cols = [c for c in vst.columns if c in set(good_samps)]
if len(keep_cols) >= 50:
    vst = vst[keep_cols]
genes = pd.read_sql("SELECT Gene, Gene_Name_Final, Product_Final, KEGG FROM genes", con)
kegg = pd.read_sql("SELECT Gene, pathway_name FROM gene_kegg_pathways", con).groupby("Gene").pathway_name.agg(list).to_dict()
go = pd.read_sql("SELECT Gene, term FROM gene_go_terms WHERE aspect='BP'", con).groupby("Gene").term.agg(list).to_dict()

UNCHAR = genes.Product_Final.fillna("").str.contains(r"hypothetical|uncharacteriz|DUF\d|domain-containing protein$", case=False, regex=True)
unk = genes[UNCHAR].Gene.tolist()
ann = genes[~UNCHAR].Gene.tolist()
unk = [g for g in unk if g in vst.index]
ann = [g for g in ann if g in vst.index and (g in kegg or g in go)]
print(f"unknown genes: {len(unk)} | annotated neighbours available: {len(ann)}")

# correlation of each unknown vs all annotated (GPU if available)
def standardize(M):
    M = M - M.mean(axis=1, keepdims=True)
    n = np.linalg.norm(M, axis=1, keepdims=True); n[n == 0] = 1
    return M / n
try:
    import cupy as cp
    Xu = standardize(cp.asarray(vst.loc[unk].to_numpy(np.float32)))
    Xa = standardize(cp.asarray(vst.loc[ann].to_numpy(np.float32)))
    C = cp.asnumpy(Xu @ Xa.T)
    print("correlation on GPU")
except Exception:
    Xu = standardize(vst.loc[unk].to_numpy(np.float32))
    Xa = standardize(vst.loc[ann].to_numpy(np.float32))
    C = Xu @ Xa.T
    print("correlation on CPU")

STOP = set("protein family putative uncharacterized hypothetical domain domain-containing containing "
           "system the of and type related probable conserved subunit component protein.".split())
rows = []
ann_arr = np.array(ann)
for i, g in enumerate(unk):
    order = np.argsort(C[i])[::-1]
    top = [(ann_arr[j], float(C[i][j])) for j in order[:15] if C[i][j] >= 0.6]
    if len(top) < 3:
        continue
    kv, gv, pv = Counter(), Counter(), Counter()
    for nb, w in top:
        for p in kegg.get(nb, []): kv[p] += w
        for t in go.get(nb, []): gv[t] += w
        prod = str(genes.loc[genes.Gene == nb, "Product_Final"].iloc[0] or "")
        for word in re.findall(r"[A-Za-z][A-Za-z-]{3,}", prod.lower()):
            if word not in STOP: pv[word] += w
    pred_kegg = kv.most_common(1)[0][0] if kv else None
    pred_go = gv.most_common(1)[0][0] if gv else None
    pred_theme = "; ".join(w for w, _ in pv.most_common(4))
    conf = round(len(top) / 15, 2)
    rows.append({"Gene": g, "n_neighbours": len(top), "max_corr": round(top[0][1], 2),
                 "predicted_pathway": pred_kegg, "predicted_process": pred_go,
                 "predicted_theme": pred_theme,
                 "top_neighbours": ";".join(nb for nb, _ in top[:6]), "confidence": conf})
pred = pd.DataFrame(rows)
pred.to_csv(os.path.join(PKG, "data", "genes", "predicted_function.csv"), index=False)
pred.to_sql("predicted_function", con, if_exists="replace", index=False)
con.execute("CREATE INDEX IF NOT EXISTS ix_pred ON predicted_function(Gene)")
reg = pd.read_sql("SELECT * FROM _tables", con); reg = reg[reg.table_name != "predicted_function"]
reg = pd.concat([reg, pd.DataFrame([{"table_name": "predicted_function", "n_rows": len(pred), "n_cols": pred.shape[1],
    "description": "Guilt-by-association function prediction for uncharacterised genes: inferred KEGG pathway / "
    "GO process / product theme from co-expression neighbours (|r|>=0.6)."}])], ignore_index=True)
reg.to_sql("_tables", con, if_exists="replace", index=False)
con.commit(); con.close()
print(f"DONE. predicted_function: {len(pred)}/{len(unk)} unknown genes got a prediction.")
print(pred[pred.predicted_pathway.notna()].head(8)[["Gene", "predicted_pathway", "predicted_theme", "confidence"]].to_string(index=False))
