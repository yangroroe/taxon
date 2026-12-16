---
name: run1_QC
description: Produce a dataset's QC histograms and choose its cell QC cutoffs, stopping before cell QC, Harmony and UMAP. Use when starting annot for a dataset, when asked to suggest or change QC cutoffs, when the QC histograms need checking, or when a run should stop before the long integration step.
---

# run1_QC: QC histograms and cutoffs

Pipeline code: `${user_config.pipeline_dir}/cellPipe.py`
Datasets: `${user_config.datasets_root}/<collection>/<ds>/`
Python: `${user_config.python}`

The shared pages write these as `<pipeline_dir>`, `<datasets_root>` and `<PY>`. Those brackets mean
the three values above. **Never echo a bracket back to the user inside a command.**

Read [server-rules.md](../../shared/server-rules.md) before starting, watching or stopping any job,
and [pipeline-basics.md](../../shared/pipeline-basics.md) for the two scripts and the standing rules.

## The user runs the pipeline, never Claude

Claude does not run `<ds>.annot.py` at any setting on real data. Edit the settings, say what changed,
give the command. Offer to run it; run it only if the user then says yes.

Reading files read-only and `py_compile` are always allowed; they run nothing and change nothing.

## Precondition

`0raw/<ds>.0raw.h5ad` exists and its log says `Output contract: OK`.

If it is missing, say which stage the user is actually in and point at `run0_cleanH5ad`. If the 0raw
log shows a failure, read it and say what failed rather than proceeding.

## What this stage does

`QC_ONLY = True` runs load, gene QC and the QC metrics, writes
`annot/figures/<ds>.annot.qc_histograms.pdf`, and **stops before cell QC, Harmony and UMAP**. It is
minutes, not hours, and it saves no h5ad. That is the point: choose the cutoffs cheaply before
paying for integration.

## 1. Create `annot/<ds>.annot.py` if it does not exist

Copy `${user_config.pipeline_dir}/templates/annot.template.py` and replace `<ds>`, `<dataset_dir>`
and `<pipeline_dir>`. Leave no placeholder behind. Then set the creation-time settings this skill
owns:

- `MARKERS` — `pbmcMarkers.csv` for PBMC. Another tissue needs its own file in
  `<pipeline_dir>/markers/` with the same columns, including the `Dir = neg` rows.
- `DOTPLOT_ORDER` — the L1 groups of `MARKERS` in dotplot order; `None` keeps the marker file's own
  order.
- `N_THREADS` — moderate on this shared machine. Runs are reproducible at a fixed value; see
  [pipeline-basics.md](../../shared/pipeline-basics.md). `run1_annot_harmony` may raise it on the
  user's request for the long run, and says so when it does.
- `L2_COL`, `L1_COL`, `CONF_COL`, `FLAG_COL` — the label column names. The defaults `annotL2` and
  `annotL1` suit every PBMC dataset. Change them only for an atlas whose input already carries those
  names, which would otherwise be overwritten.

## 2. First pass: histograms only

Set `RUN = 1`, `QC_ONLY = True`, `SUBCLUSTER = False`. **Leave all six cutoffs at `None`** on the
first pass — `None` means not applied, and the histograms must show the dataset's real
distributions before anything is cut.

## 3. Propose the cutoffs

After the run, read the histograms and propose all six:

```
minCount  maxCount  minGene  maxGene  minPctMT  maxPctMT
```

All are inclusive: a cell is kept when the value is `>=` the min and `<=` the max. `None` leaves one
unused.

Take them **from this dataset's own distributions**. Never reuse another dataset's cutoffs: tissue,
chemistry and depth differ, and a borrowed `maxPctMT` silently deletes a real population. Say what
each cutoff removes, as a count and a percentage, before the user accepts it.

## 4. Changing a cutoff means this skill again

If the user changes a cutoff, set it and run **this skill again**, not the next one. The histograms
are redrawn with the new thresholds so the effect is visible before the long run.

**If the dataset has already been clustered and labelled, a changed cutoff invalidates the labels.**
A second RUN 1 keeps cells differently, so Leiden gives different clusters under the same ids, while
`<ds>.claude.output.csv` survives untouched. Delete `<ds>.claude.output.csv` before the rerun, and
say plainly that the labelling will have to be done again — otherwise RUN 2 writes a final object
labelled from the previous clustering without raising anything.

When the cutoffs are settled, the next skill is `run1_annot_harmony`, which sets
`QC_ONLY = False` and does the real work.

## Reporting

Every setting you touch, as `name: old -> new`:

```
RUN: 1 -> 1
QC_ONLY: False -> True
SUBCLUSTER: False -> False
minGene: None -> 500      (removes 12,418 cells, 2.3%)
maxPctMT: None -> 15      (removes 31,002 cells, 5.8%)
```

Then the command, and where the PDF is written.

## Logging

Append one line per action to the decisions log, per [logging.md](../../shared/logging.md):
`<datasets_root>/<collection>/<ds>/<ds>.claude.decisions.log`. The cutoffs and the reason for each
belong there — `summary` reports them.

If the log cannot be written, do the work anyway and tell the user plainly that the line was not
written, naming the path that failed.

## Raw counts and seeds

`.X` holds raw counts and keeps holding them: gene QC and the QC metrics do not normalise. Never
write, suggest or accept normalised values in `.X`.

Never change a seed unless the user asks. This stage draws no random sample.
