# The decisions log

Every `taxon` skill appends what it did to one log per dataset. `summary` reads it. The pipeline
writes its own logs; this one records what Claude changed and why, so the two together say what
happened to a dataset.

## Where

```
<datasets_root>/<collection>/<ds>/<ds>.claude.decisions.log
```

One file per dataset, covering every stage. **Appended, never rewritten**, and never deleted.

It is kept apart from the pipeline's own logs — `0raw/<ds>.0raw.pipeline_log.txt` and
`annot/<ds>.annot.pipeline_log.txt`. Those record what the scripts did, each line tied to a
`cellPipe` commit. Writing Claude's edits into them would blur what actually ran.

## Format

The format `cp.setup_logger` produces, so both kinds of log read alike:

```
YYYY-MM-DD HH:MM:SS - message
```

Append with the shell, never by running pipeline code:

```
printf '%s - %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "<message>" >> <log>
```

## What a line says

One line per action, naming the skill, what changed, and the reason when the user gave one.

```
2026-12-16 09:14:02 - run1_QC | annot.py created from templates/annot.template.py
2026-12-16 09:14:02 - run1_QC | QC_ONLY: False -> True
2026-12-16 09:41:55 - run1_QC | minGene: None -> 500, maxPctMT: None -> 15 (from this dataset's histograms)
2026-12-16 10:02:11 - run0_cleanH5ad | DROP_SAMPLES: [] -> ['S14'] (user: failed library prep)
2026-12-16 11:20:08 - run1_annot_harmony | INTEGRATE_BY: patient -> batch (user: severity confounded with donor)
2026-12-16 13:55:40 - run1_annot_subcluster | no cluster recommended for splitting
2026-12-16 14:30:12 - run1_annot_claudeLabel | claude.output.csv: 24 of 24 rows filled
```

A setting change is written as `name: old -> new`, the same words the skill reports on screen. The
log is the record of that report, not a second account of it.

A decision the user made, including one that goes against the recommendation, is recorded with its
reason in the user's own words. A recommendation the user declined is worth a line: it explains a
later result.

## When it cannot be written

If the log cannot be written — the dataset folder is read-only, the path does not exist, or the
configured `datasets_root` is wrong — **do the work anyway and tell the user plainly that the line
was not written**, with the path that failed. Never fail a stage because of the log, and never let a
missing log pass in silence: `summary` would then report a gap it cannot explain.
