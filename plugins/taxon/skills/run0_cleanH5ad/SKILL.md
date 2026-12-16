---
name: run0_cleanH5ad
description: Write and settle a dataset's 0raw.py so it collates raw counts, sample and cell metadata and batch into one 0raw.h5ad. Use when a dataset's raw h5ad is ready and needs collating, when samples must be dropped, when batch or sample metadata needs sorting out, or when checking a 0raw run's output.
---

# run0_cleanH5ad: collate the dataset into `0raw.h5ad`

Pipeline code: `${user_config.pipeline_dir}/cellPipe.py`
Datasets: `${user_config.datasets_root}/<collection>/<ds>/`
Python: `${user_config.python}`

The shared pages write these as `<pipeline_dir>`, `<datasets_root>` and `<PY>`. Those brackets mean
the three values above. **Never echo a bracket back to the user inside a command.**

Read [server-rules.md](../../shared/server-rules.md) before starting, watching or stopping any job,
and [pipeline-basics.md](../../shared/pipeline-basics.md) for the two scripts and the standing rules.

## The user runs the pipeline, never Claude

Claude does not run `<ds>.0raw.py`, or any other part of the pipeline, on real data. Write the
script, say what it does, give the command. Offer to run it; run it only if the user then says yes.
Reading files read-only and `py_compile` are always allowed.

## Precondition

`${user_config.datasets_root}/<collection>/<ds>/rawData/` exists and holds the input.

If the dataset folder **does not exist**, say so and stop. Do not create it and do not write a
script into a path the user may have mistyped — a typo here produces a second, empty dataset that
looks real. Point at `run0_setup`, which makes the layout.

If `rawData/` is there but holds no h5ad, point at `run0_setup` step 2, which writes
`<ds>.rawData.py`.

## 1. Inspect the raw file, read-only

Before writing anything, report:

- cells and genes
- how many samples, and the column they come from
- **where the counts are**: `.X`, a layer, or `.raw`. `cp.ensure_raw_counts` moves them to `.X` and
  logs where it found them. `.X` must end up as raw counts — see
  [pipeline-basics.md](../../shared/pipeline-basics.md).
- **where `batch` comes from**, and say it plainly. Read it from the metadata CSV or the h5ad `obs`
  in `rawData/` first. Parse a barcode only when that is a good assumption — a plausible number of
  batches, matching the paper — and say that is what you did. No batch information anywhere is
  `NIL`, never a guess: a wrong batch silently changes the integration.

## 2. Write `0raw/<ds>.0raw.py`

Copy `${user_config.pipeline_dir}/templates/0raw.template.py` and replace `<ds>`, `<dataset_dir>`
and `<pipeline_dir>` with this dataset's values. Leave no placeholder behind and no other person's
path. Then write the three dataset-specific sections:

1. **Load** the raw counts and the metadata tables. Keep an author PCA or UMAP if present
   (`obsm['X_pca']`, `obsm['X_umap']`). CELLxGENE files: keep `feature_is_filtered == False` and use
   gene symbols for `var_names`.
2. **Sample metadata**, one row per sample, with the ten standard columns
   `sample, patient, disease, subtype, timepoint, age, sex, tissue, batch, ethnicity`.
   Placeholders `NIL`, `na`, `U`. Never `NaN`, never empty, never assumed.
3. **Cell metadata and batch**: map every barcode to its sample, and set `batch`.

Settings this skill owns, in the USER INPUT block:

- `RAW_FILE` — the main input in `rawData/`
- `DROP_SAMPLES` — sample ids to drop, `[]` keeps all. Only on the user's instruction, and record
  their reason.

Check it compiles (`py_compile`) before handing it over.

## 3. After the run

Read `0raw/<ds>.0raw.pipeline_log.txt`:

- `Saved <ds>.0raw.h5ad`
- `Output contract: OK` — the contract is raw counts in `.X`, unique gene symbols and barcodes, and
  the ten columns with no missing values
- cells, genes, samples and patients, checked against the paper

Then **ask the user to check `0raw/<ds>.0raw.sample.csv` and `0raw/<ds>.0raw.patient.csv`**: one row
per sample and per patient, with the metadata as it will be used from here on. Offer to read them
and summarise. An error here propagates into every later figure and every integration.

Next skill: `run1_QC`.

## Reporting

Say what changed, each as `name: old -> new`, and what you wrote:

```
0raw/<ds>.0raw.py: written from templates/0raw.template.py
RAW_FILE: "" -> "GSE123456_counts.h5ad"
DROP_SAMPLES: [] -> ['S14'] (user: failed library prep)
batch: read from rawData/metadata.csv column 'pool' (6 batches)
```

Then the command, from [pipeline-basics.md](../../shared/pipeline-basics.md).

## Logging

Append one line per action to the decisions log, per [logging.md](../../shared/logging.md):
`<datasets_root>/<collection>/<ds>/<ds>.claude.decisions.log`. Record `DROP_SAMPLES` with the user's
reason — `summary` reports it later.

If the log cannot be written, do the work anyway and tell the user plainly that the line was not
written, naming the path that failed.

## Seeds

This stage has no random step. Never change a seed anywhere in the pipeline unless the user asks.
