# Adding a new PBMC dataset

Template: the most up-to-date dataset scripts (currently `pbmc/Su20/0raw/Su20.0raw.py` and
`pbmc/Su20/annot/Su20.annot.py`); copy their structure, never their dataset-specific choices.

1. Make `pbmc/<ds>/rawData/` (inputs), `0raw/`, `annot/`. Never modify, move or overwrite existing files in the
   dataset folder (old `<ds>.raw.*` runs are the validation reference).
2. Copy both template scripts, renaming the template name -> `<ds>` in file names, `datasetName`, `dataset_dir` and the docstrings.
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
   - `DROP_SAMPLES` in USER INPUT.
4. **annot.py**: set `MARKERS` (`pbmcMarkers.csv` for PBMC; another tissue needs its own file in
   `pipeline/markers/` with the same columns, incl. `Dir = neg` rows, and `DOTPLOT_ORDER` set to its L1 groups),
   `GROUP_ORDER` to the dataset's subtype values, `SUBCLUSTER = False`, `SUBCLUSTER_RES = {}`,
   and the QC cutoffs (choose them from this dataset's QC histograms; never reuse another dataset's cutoffs). Keep the RUN 2 copy to
   `datasets_processed/pbmc_<ds>.annot.h5ad` (`PROCESSED_H5AD` + `shutil.copy2` after the final save) — required for every dataset.
5. Run 0raw, check its log (cells, samples, patients, `Output contract: OK`) against the paper, then follow the
   normal RUN 1 / annotate / RUN 2 steps in SKILL.md.

`0raw.h5ad` contract (checked by `check_raw_output`): X = raw integer counts, unique gene symbols and barcodes,
the 10 standard columns with no missing values.
