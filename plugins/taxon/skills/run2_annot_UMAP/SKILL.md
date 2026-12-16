---
name: run2_annot_UMAP
description: Produce a dataset's final annotated object and figures 1-3 by running RUN 2. Use when claude.output.csv is filled and the dataset is ready to finalise, when relabelling and redrawing the figures, or when checking the final UMAP against the reference map.
---

# run2_annot_UMAP: final object and figures

Pipeline code: `${user_config.pipeline_dir}/cellPipe.py`
Datasets: `${user_config.datasets_root}/<collection>/<ds>/`
Python: `${user_config.python}`

The shared pages write these as `<pipeline_dir>`, `<datasets_root>` and `<PY>`. Those brackets mean
the three values above. **Never echo a bracket back to the user inside a command.**

Read [server-rules.md](../../shared/server-rules.md) before starting, watching or stopping any job,
and [pipeline-basics.md](../../shared/pipeline-basics.md) for the two scripts and the standing rules.

## The user runs the pipeline, never Claude

Claude does not run `<ds>.annot.py` on real data. Set `RUN = 2`, say what changed, give the command.
Offer to run it; run it only if the user then says yes.

Reading files read-only and `py_compile` are always allowed; they run nothing and change nothing. That includes the read-only check below, which opens the saved object
without changing it.

## Precondition: every row filled

`annot/<ds>.claude.output.csv` exists and **every cluster has a `celltype`** (and its `L1`).

That is the condition, not "no cell is empty": `flag` is legitimately blank on a normal row, and
`evidence` may be short. Requiring every cell to be filled would send the user back to
`run1_annot_claudeLabel` for a template that is already correct.

`annotateClust` raises `ValueError` if a cluster is missing from the template or its `celltype` is
blank, so a half-filled template stops the run rather than silently producing empty labels. Catch it
here anyway: the error arrives after minutes of work, and the message names the clusters less
usefully than you can. Read the file first, **name which cluster ids have no `celltype`**, and stop.
Point at `run1_annot_claudeLabel`. Do not set `RUN = 2`.

Extra rows are only a warning, not an error — which is why a template left over from an earlier
clustering is dangerous rather than loud. See `run1_annot_harmony`.

## Settings

`RUN = 2`. That is the only pipeline setting this stage changes.

The figure settings belong to this skill and are changed only when the user wants a different panel
set:

- `UMAP_COLORS` — the two rows of panels in figures 1 and 2
- `UMAP_EXTRA_ROW` — an optional third row
- `FIG3_COLORS` — figure 3, which is 2x2

Single-valued or missing columns are skipped, and a legend with more than 60 entries is not drawn.

## What RUN 2 does

Annotates from the template, writes figure1 and figure2 over **all** cells, removes the lowQual and
doublet cells, overwrites `<ds>.annot.h5ad`, and writes `<ds>.annot.sample.csv`, `.patient.csv`,
figure3 and `dotplot_final`.

**Figures 1 and 2 always include the removed cells.** RUN 2 keeps their labels and UMAP positions in
`uns['removed_cells']` of the final object, and a later RUN 2 plots them again through
`cp.with_removed`. This is why **relabelling needs RUN 2 only, never RUN 1**.

## After the run: check the object, read-only

Two checks, both read-only, neither of them running the pipeline.

1. **`.X` still holds raw counts.** The template asserts this before the final write, but **a
   dataset script generated before that assertion was added does not carry it** — and those scripts
   are not rewritten. For an older script this read-only check is the only guard there is, so run it
   every time and report the result either way.

   The final object is 5-15 GB, and this machine is shared, so **never load it whole**. Open it
   backed and test a slice:

   ```bash
   ${user_config.python} - <<'PY'
   import sys, anndata as ad
   sys.path.insert(0, "${user_config.pipeline_dir}")
   import cellPipe as cp
   a = ad.read_h5ad("<path to annot.h5ad>", backed="r")
   X = a[:2000].to_memory().X          # a slice, never the whole matrix
   print("raw counts in .X:", cp._is_raw_counts(X))
   PY
   ```

   This reads; it runs no pipeline step and writes nothing.
2. **The final map.** Compare `figures/<ds>.annot.figure3_final.png` and the cluster neighbours
   against `<pipeline_dir>/markers/umap-reference/`. A mismatch lowers confidence in a label; it
   never overrides clear marker evidence.

Then read the log: it ends with `RUN 2 done`.

## Reporting

Every setting you touch, as `name: old -> new`, then what was produced:

```
RUN: 1 -> 2
raw counts in .X of the final object: confirmed
figures: figure1, figure2, figure3_final, dotplot_final
<ds>.annot.h5ad: rewritten, 487,221 cells after removing 42,110 lowQual/doublet
<ds>.annot.sample.csv, <ds>.annot.patient.csv: written
```

Next: `summary` for the whole account of the dataset.

## Logging

Append one line per action to the decisions log, per [logging.md](../../shared/logging.md):
`<datasets_root>/<collection>/<ds>/<ds>.claude.decisions.log`. Record the raw-count check's result
and the cell counts before and after removal.

If the log cannot be written, do the work anyway and tell the user plainly that the line was not
written, naming the path that failed.

## Raw counts and seeds

`.X` holds raw counts in the final object as it did in `0raw.h5ad`; that is what check 1 above
proves. Never write, suggest or accept normalised values in `.X`.

RUN 2 recomputes no embedding, so it adds no random step. Never change a seed unless the user asks.
