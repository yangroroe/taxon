# Adding a new PBMC dataset

Template: `bundle/templates/0raw.template.py` and `annot.template.py` (setup.md, step 7). The generated scripts have the dataset
name and absolute paths written in (Claude fills the `<ds>`, `<dataset_dir>`, `<pipeline_dir>`, `<processed_dir>` placeholders from
what the user says); no leftover placeholder or another person's path. A new machine or teammate: setup.md first.

1. Make `<collection>/<ds>/rawData/` (inputs), `0raw/`, `annot/`, `annot/figures/`. Never modify, move or overwrite existing files in the
   dataset folder (old `<ds>.raw.*` runs are the validation reference).
2. Copy both template scripts to `0raw/<ds>.0raw.py` and `annot/<ds>.annot.py` and replace the four placeholders everywhere with this
   dataset's values (setup.md, "How generated scripts are written"); check none is left and the scripts compile.
3. **0raw.py**: rewrite only the dataset-specific steps:
   - 1) Load: the raw count file(s) and metadata tables.
   - 2) Sample metadata: one row per sample with the 10 standard columns
     `sample, patient, disease, subtype, timepoint, age, sex, tissue, batch, ethnicity`.
     Placeholders: `NIL` (not applicable), `na` (unknown age), `U` (unknown sex). Never leave NaN / empty.
     `timepoint`, `subtype` and the like: only what the files give, else `NIL`; never assumed.
   - 3) Cell metadata + batch: map each barcode to its sample; `batch` = sequencing batch / pool / chip, read from the metadata files in `rawData/` (CSV,
     h5ad `obs`, then the old dataset folder) before any barcode parsing (CLAUDE.md, "Metadata sources"). Say which batch you chose and where it comes
     from; no batch found = tell the user to check; no information at all = `NIL`.
   - Gene handling if needed (e.g. CELLxGENE files: keep `feature_is_filtered == False`, var_names = `feature_name`).
   - Author cell types go in `celltype.author` if the dataset provides them.
   - Author embeddings: if the raw file has an author PCA / UMAP (`obsm['X_pca']`, `obsm['X_umap']`), keep them in `0raw.h5ad` under the same keys;
     only those present, none = add nothing. `umapHarmony` renames them to `X_pca_author` / `X_umap_author`, and figure0 uses `X_umap_author`.
     Without them figure0 silently falls back to the Harmony UMAP.
   - `DROP_SAMPLES` in USER INPUT.
4. **annot.py**: set `MARKERS` (`pbmcMarkers.csv` for PBMC; another tissue needs its own file in
   `pipeline/markers/` with the same columns, incl. `Dir = neg` rows, and `DOTPLOT_ORDER` set to its L1 groups),
   `SUBCLUSTER = False`, `SUBCLUSTER_RES = {}`,
   `UMAP_COLORS = [annotL2, clustR3, patient, batch, sex, ethnicity]`, `UMAP_EXTRA_ROW = []`, `FIG3_COLORS = [annotL1, annotL2]` (figure 3 is 2x2; titles name the integration only on integrated panels; batch / sex / ethnicity legends show `nPatient`) (figures are 2 rows x 3; `plot_umaps` shuffles points, colours sex pink / navy, fits legends into columns and draws none for > 60 categories),
   and the QC cutoffs (choose them from this dataset's QC histograms, first run with `QC_ONLY = True`; never reuse another dataset's cutoffs). Keep the RUN 2 copy to
   `datasets_processed/pbmc_<ds>.annot.h5ad` (`PROCESSED_H5AD` + `shutil.copy2` after the final save) — required for every dataset.
5. The user runs 0raw (give them the command); then read its log (cells, samples, patients, `Output contract: OK`) against the paper, then follow the
   normal RUN 1 / annotate / RUN 2 steps in SKILL.md.

`0raw.h5ad` contract (checked by `check_raw_output`): X = raw integer counts, unique gene symbols and barcodes,
the 10 standard columns with no missing values.

Figures 0-3 and how the UMAPs are drawn: [figures.md](figures.md).
