#!/usr/bin/env python3
"""
03_build_atlas.py — Build a sample-level and gene-level transcriptome ATLAS:
PCA + UMAP embeddings and clustering, GPU-accelerated (cupy / A4000) where it
helps, with automatic CPU fallback. Writes coordinates into data/atlas/ and
into the SQLite database (atlas_samples, atlas_genes).

Run after 02_build_database.py:
    python3 BPS_Transcriptome_Atlas/build/03_build_atlas.py
"""
import os, sqlite3, time
import numpy as np
import pandas as pd

PKG = os.path.join(os.getcwd(), "BPS_Transcriptome_Atlas")
DATA = os.path.join(PKG, "data")
DB = os.path.join(PKG, "database", "bps_transcriptome.db")
ATLAS = os.path.join(DATA, "atlas")

# ---- GPU detection -----------------------------------------------------
USE_GPU = False
try:
    import cupy as cp
    cp.cuda.runtime.getDeviceCount()
    USE_GPU = True
    print(f"GPU: {cp.cuda.runtime.getDeviceProperties(0)['name'].decode()}")
except Exception as e:
    print("GPU not available, using CPU:", e)

def standardize_pca(X, n_comp):
    """Z-score columns then PCA via SVD. GPU (cupy) if available, else numpy."""
    n_comp = int(min(n_comp, X.shape[0] - 1, X.shape[1]))
    if USE_GPU:
        xp = cp
        Xg = cp.asarray(X, dtype=cp.float32)
    else:
        xp = np
        Xg = X.astype(np.float32)
    mu = Xg.mean(axis=0, keepdims=True)
    sd = Xg.std(axis=0, keepdims=True); sd = xp.where(sd == 0, 1, sd)
    Xs = (Xg - mu) / sd
    # PCA via SVD on centered matrix
    U, S, Vt = xp.linalg.svd(Xs, full_matrices=False)
    pcs = (U[:, :n_comp] * S[:n_comp])
    var = (S ** 2); var = var / var.sum()
    pcs = cp.asnumpy(pcs) if USE_GPU else pcs
    var = cp.asnumpy(var) if USE_GPU else var
    return np.asarray(pcs), np.asarray(var[:n_comp])

def gpu_corr(M):
    """Row-row Pearson correlation matrix (genes x genes) on GPU if available."""
    xp = cp if USE_GPU else np
    A = (cp.asarray(M, dtype=cp.float32) if USE_GPU else M.astype(np.float32))
    A = A - A.mean(axis=1, keepdims=True)
    A = A / (xp.linalg.norm(A, axis=1, keepdims=True) + 1e-9)
    C = A @ A.T
    return cp.asnumpy(C) if USE_GPU else C

def hvg(mat, n):
    """Indices of the n most variable rows (genes)."""
    v = mat.var(axis=1)
    return np.argsort(v)[::-1][:n]

import umap
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score

os.makedirs(ATLAS, exist_ok=True)
con = sqlite3.connect(DB)

# ====================================================================
# SAMPLE ATLAS  (all 173 samples, log2(TPM+1))
# ====================================================================
print("\n== Sample atlas ==")
# Prefer the batch-corrected VST (removes study-of-origin effects) so the sample
# atlas reflects biology, not which lab produced the data. Fall back to log2(TPM+1).
BC = next((p for p in [os.path.join(os.getcwd(), "counts", "vst_batch_corrected.csv"),
                       os.path.join(DATA, "expression", "counts_vst_batch_corrected.csv")]
           if os.path.exists(p)), None)
used_bc = bool(BC)
if BC:
    print(f"  using batch-corrected VST for the sample atlas ({BC})")
    logt = pd.read_csv(BC)
    logt = logt.rename(columns={logt.columns[0]: "Gene"}).set_index("Gene")
else:
    tpm = pd.read_csv(os.path.join(DATA, "expression", "tpm.csv"))
    tpm = tpm.rename(columns={tpm.columns[0]: "Gene"}).set_index("Gene")
    logt = np.log2(tpm + 1.0)                      # genes x samples
sel = hvg(logt.values, 2000)
Xs = logt.values[sel].T                            # samples x HVGs
t0 = time.time()
pcs, var = standardize_pca(Xs, 50)
print(f"  PCA {pcs.shape} ({'GPU' if USE_GPU else 'CPU'}) in {time.time()-t0:.2f}s; PC1-3 var={var[:3].round(3)}")

reducer = umap.UMAP(n_neighbors=15, min_dist=0.3, random_state=42)
emb = reducer.fit_transform(pcs[:, :30])
k = 8
km = KMeans(n_clusters=k, random_state=42, n_init=10).fit(pcs[:, :30])
sil = silhouette_score(pcs[:, :30], km.labels_)
print(f"  UMAP done; KMeans k={k} silhouette={sil:.3f}")

samp_meta = pd.read_csv(os.path.join(DATA, "samples", "sample_metadata.csv"))[
    ["Sample_ID", "study_accession", "Study_Class", "QC_Tier", "Assignment_Rate"]]
sa = pd.DataFrame({"Sample_ID": logt.columns,
                   "PC1": pcs[:, 0], "PC2": pcs[:, 1], "PC3": pcs[:, 2],
                   "UMAP1": emb[:, 0], "UMAP2": emb[:, 1],
                   "Atlas_Cluster": [f"SC{c+1}" for c in km.labels_]})
sa = sa.merge(samp_meta, on="Sample_ID", how="left")
sa.to_csv(os.path.join(ATLAS, "sample_embedding.csv"), index=False)
sa.to_sql("atlas_samples", con, if_exists="replace", index=False)
print(f"  -> atlas_samples ({len(sa)} samples, {k} clusters)")
print(sa.groupby("Atlas_Cluster")["Study_Class"].agg(lambda s: s.value_counts().index[0]).to_string())

# ====================================================================
# GENE ATLAS  (top 3000 variable genes; GPU correlation -> UMAP)
# ====================================================================
print("\n== Gene atlas ==")
gsel = hvg(logt.values, 3000)
G = logt.values[gsel]                              # genes x samples
gene_ids = logt.index[gsel]
t0 = time.time()
C = gpu_corr(G)                                    # genes x genes corr (GPU)
print(f"  gene-gene corr {C.shape} ({'GPU' if USE_GPU else 'CPU'}) in {time.time()-t0:.2f}s")
dist = (1.0 - C).astype(np.float32)
np.fill_diagonal(dist, 0.0)
greducer = umap.UMAP(n_neighbors=15, min_dist=0.3, metric="precomputed", random_state=42)
gemb = greducer.fit_transform(dist)
gk = 12
gkm = KMeans(n_clusters=gk, random_state=42, n_init=10).fit(gemb)
print(f"  gene UMAP + KMeans k={gk} done")

modules = pd.read_csv(os.path.join(DATA, "modules", "network_modules.csv"))[["Gene", "Module"]]
annot = pd.read_csv(os.path.join(DATA, "genes", "gene_annotation.csv"))[["Gene", "Gene_Name", "Product"]]
ga = pd.DataFrame({"Gene": gene_ids, "UMAP1": gemb[:, 0], "UMAP2": gemb[:, 1],
                   "Gene_Cluster": [f"GC{c+1}" for c in gkm.labels_]})
ga = ga.merge(annot, on="Gene", how="left").merge(modules, on="Gene", how="left")
ga.to_csv(os.path.join(ATLAS, "gene_embedding.csv"), index=False)
ga.to_sql("atlas_genes", con, if_exists="replace", index=False)
print(f"  -> atlas_genes ({len(ga)} genes, {gk} clusters)")

# register atlas tables
mat_label = "limma batch-corrected VST" if used_bc else "log2(TPM+1)"
reg = pd.read_sql("SELECT * FROM _tables", con)
new = pd.DataFrame([
    {"table_name": "atlas_samples", "n_rows": len(sa), "n_cols": sa.shape[1],
     "description": f"Sample atlas: PCA/UMAP coords + KMeans cluster (k={k}, silhouette {sil:.2f}) over {mat_label}."},
    {"table_name": "atlas_genes", "n_rows": len(ga), "n_cols": ga.shape[1],
     "description": f"Gene atlas: UMAP coords (GPU corr distance) + KMeans cluster (k={gk}) for top-3000 variable genes."},
])
reg = pd.concat([reg[~reg.table_name.isin(["atlas_samples", "atlas_genes"])], new], ignore_index=True)
reg.to_sql("_tables", con, if_exists="replace", index=False)
con.execute("CREATE INDEX IF NOT EXISTS idx_atlas_samples_sid ON atlas_samples(Sample_ID)")
con.execute("CREATE INDEX IF NOT EXISTS idx_atlas_genes_gene ON atlas_genes(Gene)")
con.commit()
con.close()

with open(os.path.join(ATLAS, "ATLAS_INFO.txt"), "w") as f:
    f.write(f"Compute backend: {'GPU (cupy/A4000)' if USE_GPU else 'CPU'}\n")
    f.write(f"Sample atlas: {len(sa)} samples, top-2000 HVG ({mat_label}), PCA(50)->UMAP, KMeans k={k}, silhouette={sil:.3f}\n")
    f.write(f"Gene atlas: 3000 HVG, GPU gene-gene corr -> UMAP(precomputed), KMeans k={gk}\n")
print("\nDONE. Atlas written to data/atlas/ and DB (atlas_samples, atlas_genes).")
