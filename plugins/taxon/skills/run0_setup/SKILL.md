---
name: run0_setup
description: Set up the folder structure for a PBMC dataset and get its raw files into one h5ad. Use when adding a new dataset, when raw files are 10x folders, several h5 files, csv/tsv matrices, loom or Seurat and need combining, when checking whether a dataset folder has the right layout, or when asked what metadata a dataset still needs.
---

# run0_setup: dataset folders and raw-to-h5ad

Pipeline code: `${user_config.pipeline_dir}/cellPipe.py`
Datasets: `${user_config.datasets_root}/<collection>/<ds>/`
Python: `${user_config.python}`

Collections: `Autoimmune`, `Healthy-core`, `Healthy-supp`, `Infect`, `scPert`, `tumorImmune`.

The shared pages below write these as `<pipeline_dir>`, `<datasets_root>` and `<PY>`. Those brackets
mean the three values above. **Never echo a bracket back to the user inside a command.**

Read [server-rules.md](../../shared/server-rules.md) before starting, watching or stopping any job,
and [pipeline-basics.md](../../shared/pipeline-basics.md) for the two scripts and the standing rules.

## The user runs the pipeline, never Claude

Claude does not run any part of the pipeline: not `<ds>.rawData.py`, not `<ds>.0raw.py`, not
`<ds>.annot.py`, not a `cellPipe` function on real data. Write the file, say what it does, give the
command. Offer to run it; run it only if the user then says yes, and that yes covers that one run.
Reading files read-only and `py_compile` are always allowed.

## Precondition

None. This is where a dataset starts. What this skill needs from the user is the dataset name, its
collection, and where the raw files are now.

If the collection does not exist under `${user_config.datasets_root}`, say so and list the ones that
do. Never create a folder under a path the user has not confirmed, and never invent a collection.

## 1. Look before touching anything

Check whether `${user_config.datasets_root}/<collection>/<ds>/` already has `rawData/`, `0raw/`,
`annot/` and `annot/figures/`.

**Never delete, move or overwrite an existing file or folder.** Report what is already there and keep
it. Old `<ds>.raw.*` runs are the validation reference.

Missing folders are created with `mkdir -p`, nothing else:

```
mkdir -p ${user_config.datasets_root}/<collection>/<ds>/{rawData,0raw,annot/figures}
```

If the user's raw data sits somewhere else, recommend this layout and give the commands, but **ask
before moving their files** — do not move them yourself. Say why the layout matters: every script
finds its inputs and writes its outputs by this shape.

## 2. Raw files that are not one h5ad

If `rawData/` already holds one h5ad with the counts, skip to step 3.

Otherwise write `rawData/<ds>.rawData.py`. It combines whatever the dataset gives — 10x matrix
folders, several `.h5` files, csv/tsv matrices, loom, a Seurat export — into one
`rawData/<ds>.h5ad`, with the cell metadata joined on. Rules:

- **The original files are never modified**, renamed or deleted. The script reads them and writes one
  new file.
- `.X` must end up holding **raw counts**, not normalised values. If the source has counts in a layer
  or in `.raw`, take them from there. `cp.ensure_raw_counts` does this and says where it found them.
- Keep an author PCA or UMAP if the source has one (`obsm['X_pca']`, `obsm['X_umap']`); the pipeline
  renames them later and figure0 uses them.
- Keep author cell types as `celltype.author` if the dataset provides them.

Report what you found before writing: how many files, how many cells and genes, whether counts are in
`.X`, a layer or `.raw`. Then give the command and let the user run it.

## 3. Metadata the user must supply

Last step, and do not skip it. The pipeline needs one row per sample with these ten columns:

```
sample, patient, disease, subtype, timepoint, age, sex, tissue, batch, ethnicity
```

Check what the raw files and any accompanying CSV actually provide. Then **name the columns that are
missing and ask the user to supply them** — a table, a CSV, or the values in chat.

Placeholders are allowed where a column does not apply: `NIL` (not applicable), `na` (unknown age),
`U` (unknown sex). Never leave a value empty or `NaN`, and never guess one: `timepoint`, `subtype`
and `batch` come from the files or they are `NIL`. A guessed batch silently changes the integration.

## Reporting

Say what changed, each as `name: old -> new` or as the file written:

```
folders: created 0raw/, annot/, annot/figures/ (rawData/ already existed, untouched)
rawData/<ds>.rawData.py: written, combines 8 h5 files -> rawData/<ds>.h5ad
metadata: missing ethnicity, timepoint - please supply or confirm NIL
```

Then the command to run, and what the next skill is: `run0_cleanH5ad`.

## Logging

Append one line per action to the decisions log, per
[logging.md](../../shared/logging.md):

```
${user_config.datasets_root}/<collection>/<ds>/<ds>.claude.decisions.log
```

If the log cannot be written — the folder is read-only, or the path does not exist — do the work
anyway and tell the user plainly that the line was not written, naming the path that failed.

## Seeds

This stage has no random step. Do not add one, and never change a seed anywhere in the pipeline
unless the user asks: see [pipeline-basics.md](../../shared/pipeline-basics.md).
