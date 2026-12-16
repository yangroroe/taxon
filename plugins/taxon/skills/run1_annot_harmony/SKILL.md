---
name: run1_annot_harmony
description: Run cell QC, Harmony integration and Leiden clustering for a dataset once its QC cutoffs are set. Use when the cutoffs are chosen and the dataset is ready to cluster, when changing the integration key or the clustering resolution, or when asked to start the long RUN 1.
---

# run1_annot_harmony: cell QC, Harmony, clustering

Pipeline code: `${user_config.pipeline_dir}/cellPipe.py`
Datasets: `${user_config.datasets_root}/<collection>/<ds>/`
Python: `${user_config.python}`

The shared pages write these as `<pipeline_dir>`, `<datasets_root>` and `<PY>`. Those brackets mean
the three values above. **Never echo a bracket back to the user inside a command.**

Read [server-rules.md](../../shared/server-rules.md) before starting, watching or stopping any job,
and [pipeline-basics.md](../../shared/pipeline-basics.md) for the two scripts and the standing rules.

## The user runs the pipeline, never Claude

Claude does not run `<ds>.annot.py` on real data. This is the longest run in the pipeline; starting
it is the user's decision. Edit the settings, say what changed, give the command. Offer to run it;
run it only if the user then says yes, and that yes covers that one run.

## Precondition

`annot/figures/<ds>.annot.qc_histograms.pdf` exists, and the six cutoffs are **not all `None`**.

All six still `None` means the histograms have not been acted on. Say so and point at `run1_QC`
rather than starting an hours-long run that keeps every bad cell.

## Settings

```
RUN = 1
QC_ONLY = False      # the cutoffs now apply
SUBCLUSTER = False   # clustering from 0raw.h5ad, not subclustering
```

### `INTEGRATE_BY`: patient by default

**`INTEGRATE_BY = "patient"` is the default. Use it. Do not ask.**

Name the alternative in one line so the user knows it exists, then move on:

> Integrating on `patient` (the default). `"batch"` is the alternative where donor and disease
> severity are confounded — say the word and I will switch it.

`"patient"` removes donor effects. `"batch"` — the sequencing chip, pool or lane — keeps biology
that is confounded with the donor, which matters in a disease cohort where sicker donors were run
together. Switch only when the user asks, and record their reason in the decisions log.

### `RES` and `N_THREADS`

The template's values unless the user says otherwise. `RES` is the Leiden resolution and names the
cluster column, `clustR3` at the default. `N_THREADS` stays moderate on this shared machine, and
runs are reproducible at a fixed value — see
[pipeline-basics.md](../../shared/pipeline-basics.md).

## Starting the run

This is the long one: **hours** for ~1M cells, most of it in Harmony and the two UMAPs. Check free
memory first and start it in the background with the PID recorded. The command is in
[pipeline-basics.md](../../shared/pipeline-basics.md):

```
free -g
cd <datasets_root>/<collection>/<ds>/annot && nohup <PY> <ds>.annot.py > <ds>.annot.nohup.out 2>&1 &
echo $!          # record this PID
```

## What it produces

- `annot/<ds>.annot.h5ad`, clustered
- `<ds>.claude.geneexp.csv` and `<ds>.claude.markers.csv`, one entry per cluster
- `figures/<ds>.annot.dotplot_clustR3.png`
- an empty `<ds>.claude.output.csv`

Next: `run1_annot_subcluster` to judge whether any cluster needs splitting — **an optional stage** —
or straight to `run1_annot_claudeLabel` if you would rather label what is there.

## Reporting

Every setting you touch, as `name: old -> new`:

```
RUN: 1 -> 1
QC_ONLY: True -> False
SUBCLUSTER: False -> False
INTEGRATE_BY: patient (default, unchanged)
RES: 3 (unchanged)
```

Then `free -g`, the command, and that the PID should be recorded.

## Logging

Append one line per action to the decisions log, per [logging.md](../../shared/logging.md):
`<datasets_root>/<collection>/<ds>/<ds>.claude.decisions.log`. A change of `INTEGRATE_BY` is
recorded with the user's reason.

If the log cannot be written, do the work anyway and tell the user plainly that the line was not
written, naming the path that failed.

## Raw counts and seeds

`.X` still holds raw counts after this stage: `cp.umapHarmony` builds a separate normalised object
for HVG selection, scaling and PCA rather than touching it. Never write, suggest or accept
normalised values in `.X`.

PCA and Harmony use seed 0, neighbours and UMAP and Leiden use 42. **Never change a seed unless the
user asks** — results that are otherwise reproducible would quietly stop matching.
