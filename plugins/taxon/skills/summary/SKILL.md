---
name: summary
description: Summarise everything done to a dataset: how long each stage took, the QC cutoffs, which samples were dropped and why, the integration and clustering choices, the annotation outcome and the final counts. Use when asked what was done to a dataset, for a methods-style account of a run, or to check what is still missing.
---

# summary: what was done to this dataset

Pipeline code: `${user_config.pipeline_dir}/cellPipe.py`
Datasets: `${user_config.datasets_root}/<collection>/<ds>/`
Python: `${user_config.python}`

The shared pages write these as `<pipeline_dir>`, `<datasets_root>` and `<PY>`. Those brackets mean
the three values above. **Never echo a bracket back to the user inside a command.**

Read [server-rules.md](../../shared/server-rules.md) before watching any job, and
[pipeline-basics.md](../../shared/pipeline-basics.md) for the two scripts and the standing rules.

## This skill changes no file

It reads and reports. Claude does not run any part of the pipeline here, and nothing is edited.
Reading files read-only and `py_compile` are always allowed; they run nothing and change nothing.

## Precondition

None beyond the logs that exist. A dataset halfway through gets a summary of what has happened so
far, with the rest marked as not reached.

## What it reads

| Source | What comes from it |
|---|---|
| `0raw/<ds>.0raw.pipeline_log.txt` | collation, dropped samples, the output contract, timings |
| `annot/<ds>.annot.pipeline_log.txt` | every RUN, cell QC counts, Harmony, clustering, timings, the `cellPipe` commit |
| `<ds>.claude.decisions.log` | what Claude changed and the user's reasons |
| `annot/<ds>.claude.output.csv` | the labels, confidence and evidence |
| `annot/<ds>.annot.sample.csv`, `.patient.csv` | the final sample and patient counts |

## Never guess

**Anything not in a log or a file is reported as `not recorded`.** Never infer a cutoff from the
data, a reason from a sample name, or a duration from a file timestamp when the log has none. A
summary that quietly fills gaps is worse than one with holes in it, because the holes are the
honest part.

Runs made before the decisions log existed will have gaps. Say so once, rather than on every line.

## What it reports

Short. One screen where possible.

1. **Dataset**: name, collection, and where it got to.
2. **How long each stage took**, from the log timestamps — `0raw`, each `RUN 1`, each subcluster
   pass, `RUN 2`. Say which were run in the background.
3. **Samples dropped, with the reason for each**: `DROP_SAMPLES` with the user's reason from the
   decisions log, and separately the samples the script dropped as **incomplete**, which is its own
   mechanism and is reported in the 0raw log.
4. **Cells before and after QC**, and what each of the six cutoffs removed. State the cutoffs as
   finally set: `minCount`, `maxCount`, `minGene`, `maxGene`, `minPctMT`, `maxPctMT`.
5. **Integration and clustering**: `INTEGRATE_BY` and why, if a reason was recorded, and `RES`.
6. **Subclustering**: whether it happened at all — `SUBCLUSTER` and `SUBCLUSTER_RES` — and which
   clusters were split at which resolution. A dataset that skipped this stage says so; it is a
   normal outcome, not a gap.
7. **Annotation**: how many clusters, the confidence spread (high / medium / low), and any cluster
   left flagged.
8. **Final counts**: cells, samples and patients in the final object, and how many cells the
   lowQual and doublet removal took out.
9. **Reproducibility**: the seeds in force, `N_THREADS`, and the cellPipe commit of each run.
   Two runs at different thread counts can differ in the last digits even with identical seeds.

## Example shape

```
Yazar22.OneK1K  (Healthy-core)  - finished RUN 2 on 2026-12-14

0raw          18 min    1,267,768 cells, 982 samples, 982 patients
RUN 1 (QC)     6 min    QC_ONLY, histograms only
RUN 1         4 h 12 m  background, PID 20481
subcluster     9 min    one pass, clusters 6 and 8
RUN 2         22 min

dropped       S14 (user: failed library prep); 3 samples incomplete (0raw log)
cell QC       1,267,768 -> 1,183,004   minGene 500, maxPctMT 15, others None
integration   patient (default), RES 3
subclusters   6 at 0.8, 8 at 0.5
annotation    27 clusters: 21 high, 5 medium, 1 low (cluster 19 flagged)
final         1,140,894 cells, 982 samples, 982 patients  (42,110 lowQual/doublet removed)
seeds         PCA/Harmony 0, neighbours/UMAP/Leiden 42, N_THREADS 32
cellPipe      a1b2c3d for every run
```

## Reporting

The account above. If the user asks for one line of it — "what were the cutoffs?" — give that and
stop. Where something changed between runs, say it as `name: old -> new` with the date.

## Logging

This skill changes nothing, so it adds no line of its own to the decisions log at
`<datasets_root>/<collection>/<ds>/<ds>.claude.decisions.log`; it reads it.

When the log cannot be written by the skills that act, those stages appear here as `not recorded`,
and this skill says which ones. A gap is reported, never filled in.

## Raw counts and seeds

Report whether the final object was confirmed to hold raw counts in `.X`, as `run2_annot_UMAP`
records. Never change a seed unless the user asks; this skill only reports them.
