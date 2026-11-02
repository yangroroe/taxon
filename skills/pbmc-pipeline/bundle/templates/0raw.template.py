"""
<ds>.0raw.py — collation of one dataset -> 0raw/<ds>.0raw.h5ad

Raw counts + sample/cell metadata + batch, drop DROP_SAMPLES and incomplete samples, save h5ad + CSVs.
No QC here: gene QC and cell QC are in <ds>.annot.py.
Log: 0raw/<ds>.0raw.pipeline_log.txt (appended each run)

Template: sections 1-3 are the only dataset-specific code (marked TODO); everything else stays as is.
Placeholders <ds>, <dataset_dir>, <pipeline_dir>, <processed_dir> are filled in when the script is generated (setup.md).
"""

# ╔════════════════════════════════════════════════════════════════════╗
# ║                  ★★★  USER INPUT — EDIT HERE  ★★★                  ║
# ╚════════════════════════════════════════════════════════════════════╝

DROP_SAMPLES = []       # sample ids to drop, [] = keep all
RAW_FILE = ""           # TODO: main input file in rawData/ (add more inputs here if the dataset has them)


# ══════════════════════ END OF USER INPUT ═══════════════════════════


# ── Setup ───────────────────────────────────────────────────────────────
import os, sys
import pandas as pd
import scanpy as sc
datasetName = "<ds>"
dataset_dir = "<dataset_dir>"
sys.path.insert(0, "<pipeline_dir>")
import cellPipe as cp

RAW_DIR, OUT_DIR = dataset_dir + "rawData/", dataset_dir + "0raw/"
os.makedirs(OUT_DIR, exist_ok=True)

cp.setup_logger(OUT_DIR + datasetName + ".0raw.pipeline_log.txt", datasetName + ".0raw", mode="a")
cp.log.info(f"DROP_SAMPLES = {DROP_SAMPLES}")


# ── 1) Load ─────────────────────────────────────────────────────────────
# TODO: load the raw counts (adata, X = counts, or counts in .layers / .raw.X for ensure_raw_counts) and the metadata tables.
# Gene handling if needed (e.g. CELLxGENE files: keep feature_is_filtered == False, var_names = gene symbols).
# Author embeddings: keep the author PCA / UMAP as obsm['X_pca'] / obsm['X_umap'] when the raw file has them (none present = add nothing):
#   author_emb = {k: read_elem(f["obsm"][k]) for k in (cp.PCA, cp.UMAP) if k in f.get("obsm", {})}   # h5py + anndata.io.read_elem
#   adata = ad.AnnData(X=X, obs=obs, var=var, obsm=author_emb)      (with sc.read_h5ad: delete every obsm key except cp.PCA / cp.UMAP)
# umapHarmony renames them to X_pca_author / X_umap_author; figure0 (author annotation) is drawn on X_umap_author, else on the Harmony UMAP.
raise NotImplementedError("0raw template: write sections 1-3 for this dataset")


# ── 2) Sample metadata ──────────────────────────────────────────────────
# TODO: sampleMeta, one row per sample (index = sample) with the standard columns
#   patient, disease, subtype, timepoint, age, sex, tissue, ethnicity   (batch is added in 3)
# Placeholders: "NIL" (not applicable), "na" (unknown age), "U" (unknown sex). Never leave NaN / empty.
# sampleMeta = pd.DataFrame({...}).set_index("sample")


# ── 3) Cell metadata + batch ────────────────────────────────────────────
# TODO: map every barcode to its sample and set batch (sequencing batch / chip / lane / run).
# batch: read it from the metadata CSV / h5ad obs in rawData/ (or the old dataset folder) first; parse the barcode only if it is a good assumption (plausible
# number of batches, matches the paper); tell the user which batch you chose; no batch information = "NIL". Same for timepoint / subtype: file or "NIL".
# sample_ids = ...                                   # one sample id per cell, same order as adata.obs_names
# missing = sorted(set(sample_ids) - set(sampleMeta.index))
# if missing: raise ValueError(f"{len(missing)} barcode samples not in the metadata: {missing[:10]}")
# obs = sampleMeta.loc[sample_ids].reset_index(); obs.index = adata.obs_names
# obs["batch"] = ...
# obs[cp.AUTHOR] = ...                               # author cell types if the dataset has them (else leave out: set to NIL later)
# adata.obs = obs[cp.META_STD_EXT]                   # or cp.META_STD without author labels
# cp.log_summary(adata, "Loaded")


# ── 4) Drop samples + save ──────────────────────────────────────────────
adata = adata[~adata.obs["sample"].isin(DROP_SAMPLES).values].copy()
cp.log_summary(adata, f"Dropped samples {DROP_SAMPLES}")
adata = cp.drop_incomplete_samples(adata)
adata = cp.ensure_raw_counts(adata)
adata.raw = None                                  # raw counts live in .X only, no second copy in .raw
cp.check_raw_output(adata)

cp.write_meta_csvs(adata, OUT_DIR + datasetName + ".0raw")
adata.write_h5ad(OUT_DIR + datasetName + ".0raw.h5ad")
cp.log.info(f"Saved {datasetName}.0raw.h5ad")
