# Taxon skill split Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Replace the single `pbmc-pipeline` skill with nine stage skills, each invocable as
`/taxon:<name>`, sharing one copy of the rules.

**Architecture:** `plugins/taxon/shared/` holds the pages used by more than one stage;
`plugins/taxon/skills/<name>/SKILL.md` holds one stage each and links what it needs. A new
`scripts/check_skills.sh` is the test: it asserts, per skill, the cross-cutting rules and the
stage-specific content the design requires. Two logging-and-check lines go into
`templates/annot.template.py`.

**Tech Stack:** Markdown skills, POSIX shell guards, `claude plugin validate`, git.

**Spec:** `docs/superpowers/specs/2026-12-16-taxon-skill-split-design.md`

## Global Constraints

Every task's requirements implicitly include these. Values are copied from the spec.

- **Nine skills, exact names:** `run0_setup`, `run0_cleanH5ad`, `run1_QC`, `run1_annot_harmony`,
  `run1_annot_subcluster`, `run1_annot_claudeLabel`, `run2_annot_UMAP`, `query`, `summary`.
- **Folder name and the frontmatter `name:` are identical** in all nine.
- **`${user_config.*}` is substituted in `SKILL.md` only.** Shared pages use `<pipeline_dir>`,
  `<datasets_root>`, `<PY>` and each `SKILL.md` says what the brackets mean.
- **Six rules are written into every `SKILL.md`**, not linked: never run the pipeline; the three
  configured paths; the bracket convention; report every change as `name: old -> new`; check the
  precondition first; append to the decisions log. Plus two standing rules: `.X` is raw counts
  always, and never change a seed unless the user asks.
- **Every `SKILL.md` links** `../../shared/server-rules.md` and `../../shared/pipeline-basics.md`.
- **Decisions log:** `<datasets_root>/<collection>/<ds>/<ds>.claude.decisions.log`, appended,
  format `YYYY-MM-DD HH:MM:SS - message`, written with the shell's `date`. Never mixed into
  `0raw/<ds>.0raw.pipeline_log.txt` or `annot/<ds>.annot.pipeline_log.txt`.
- **`INTEGRATE_BY = "patient"` is the default** and is not re-asked per dataset.
- **No skill writes `claude.output.csv` except `run1_annot_claudeLabel`**, and that skill edits
  nothing else.
- **`plugin.json` `version` is bumped** in the final task, or no installed copy receives any of this.
- **The marketplace is renamed `yylim` -> `oylab`** in the final task; the plugin stays `taxon`, so
  skills stay `/taxon:<name>` and only `taxon@oylab` changes for install and update.
- **Commits** use the repository-local identity `yangroroe <yangroroe@users.noreply.github.com>`;
  `bash scripts/check_docs.sh` must print `CLEAN` before every commit.
- **Nothing in this plan runs any part of the pipeline on real data.**

## Review Focus

Failure modes the spec implies that no stage's own content exercises. Each has a test in the task
that owns it.

1. **A skill invoked for a dataset that does not exist.** It must say the dataset was not found and
   stop, never create folders under a mistyped path. (Task 2, `run0_cleanH5ad`.)
2. **`run2_annot_UMAP` invoked with a partly filled `claude.output.csv`.** It must refuse and name
   the blank rows, not run RUN 2 and silently label those clusters empty. (Task 7.)
3. **A dataset script generated before the template change.** It has no raw-count assertion, so
   `run2_annot_UMAP`'s read-only check is the only guard; it must run for those datasets too.
   (Task 7.)
4. **The decisions log cannot be written** (read-only folder, or the dataset root is wrong). The
   skill must still do its work and say plainly that the log line was not written. (Task 1.)
5. **A stage invoked out of order**, for example `run1_annot_subcluster` while RUN 1 is still
   running, so `annot.h5ad` is absent or half-written. The precondition must detect it from the log
   rather than read a partial object. (Task 5.)

---

## File Structure

| File | Responsibility |
|---|---|
| `plugins/taxon/shared/pipeline-basics.md` | the two scripts, the USER INPUT block, how to run and watch a job, `cellPipe.py` change rules, the `CHANGELOG.md` rule |
| `plugins/taxon/shared/logging.md` | decisions-log path, format, the line each skill writes |
| `plugins/taxon/shared/annotation.md` | moved unchanged from the old skill |
| `plugins/taxon/shared/figures.md` | moved unchanged |
| `plugins/taxon/shared/server-rules.md` | moved unchanged |
| `plugins/taxon/shared/install.md` | from the old `setup.md`; no skill owns install |
| `plugins/taxon/skills/<name>/SKILL.md` | one stage each, nine of them |
| `scripts/check_skills.sh` | the test for every task below |
| `scripts/check_install.sh` | moved out of the deleted skill folder |
| `templates/annot.template.py` | two added lines: seed logging, raw-count assertion |
| `README.md`, `CLAUDE.md` | skill paths, and the update story corrected |

---

### Task 1: Shared pages, the guard, and the first skill

**Files:**
- Create: `plugins/taxon/shared/pipeline-basics.md`, `plugins/taxon/shared/logging.md`,
  `plugins/taxon/shared/install.md`, `plugins/taxon/skills/run0_setup/SKILL.md`,
  `scripts/check_skills.sh`
- Move: `plugins/taxon/skills/pbmc-pipeline/{annotation.md,figures.md,server-rules.md}` ->
  `plugins/taxon/shared/`; `plugins/taxon/skills/pbmc-pipeline/check_install.sh` -> `scripts/`
- Delete: `plugins/taxon/skills/pbmc-pipeline/`

**Interfaces:**
- Produces: `scripts/check_skills.sh`, used by every later task. Three invocations:
  `check_skills.sh` (every skill present must comply; fails if none exist),
  `check_skills.sh --skill <name>` (that skill only), `check_skills.sh --complete` (all nine exist).
  Exit 0 and the word `CLEAN` on success; non-zero and one `FAIL:` line per problem.
- Produces: `plugins/taxon/shared/*.md`, linked by every skill as `../../shared/<page>.md`.

- [ ] **Step 1: Write the failing test — `scripts/check_skills.sh`**

The script must assert, for each skill directory under `plugins/taxon/skills/`:

- `SKILL.md` exists, has YAML frontmatter with a non-empty `name:` and `description:`
- `name:` equals the directory name exactly
- the six cross-cutting rules are present, each detected by its *condition* and not by one quoted
  sentence: a statement that Claude never runs the pipeline; `${user_config.pipeline_dir}`,
  `${user_config.datasets_root}` and `${user_config.python}` all present; the bracket convention;
  an `old -> new` reporting rule; a precondition section; an append-to-decisions-log rule
- the two standing rules: `.X` raw counts, and seeds unchanged unless asked
- links to `../../shared/server-rules.md` and `../../shared/pipeline-basics.md` both resolve to
  files that exist
- no `${user_config` appears in any file under `plugins/taxon/shared/`
- with `--complete`: exactly the nine names in Global Constraints exist, no more, no fewer
- with no skills present at all: `FAIL: no skills found` (never a vacuous pass)

Per-skill required content is added by the task that creates each skill; Task 1 adds only
`run0_setup`'s row.

- [ ] **Step 2: Run it against the current repository to verify it fails**

Run: `bash scripts/check_skills.sh`
Expected: non-zero exit, `FAIL:` lines for `pbmc-pipeline` naming at least the missing
decisions-log rule and the missing raw-counts rule. A pass here means the script tests nothing:
fix it before continuing.

- [ ] **Step 3: Create the shared pages**

`git mv` `annotation.md`, `figures.md` and `server-rules.md` into `plugins/taxon/shared/`
unchanged. `git mv` `check_install.sh` to `scripts/`.

Write `pipeline-basics.md` carrying, from the old `SKILL.md`: the two-script table, the USER INPUT
setting list, the run-as-a-file rule, the background `nohup` command with the PID, `tail -f` on the
pipeline log and `tail -50` on the `nohup.out`, `free -g` and `ps -u $(whoami)` before a big job,
the clone check with its mandatory `git fetch --quiet`, the `cellPipe.py` change rules, and the
`CHANGELOG.md` rule.

Write `logging.md` carrying the decisions-log path, the `date` command that produces the format, one
example line per kind of action (setting changed, file written, user decision recorded), and the
rule that a log that cannot be written is reported, never silently skipped.

Write `install.md` from the old `setup.md`, with the install path of `check_install.sh` updated and
the three update commands from the corrected `setup.md` section 2.

- [ ] **Step 4: Write `plugins/taxon/skills/run0_setup/SKILL.md`**

Scope from spec 7.3.1. It must: check for `rawData/ 0raw/ annot/ annot/figures/` without deleting,
moving or overwriting anything; recommend the structure and give the `mkdir` commands when the
user's raw data sits elsewhere, and ask rather than move their files; write
`rawData/<ds>.rawData.py` when the raw data is not already one h5ad, leaving the originals
untouched; and finish by checking the ten standard metadata columns
(`sample, patient, disease, subtype, timepoint, age, sex, tissue, batch, ethnicity`), naming any
that are missing and asking the user to supply them.

- [ ] **Step 5: Delete the old skill**

```bash
git rm -r -f plugins/taxon/skills/pbmc-pipeline
```

- [ ] **Step 6: Run the test to verify it passes**

Run: `bash scripts/check_skills.sh && bash scripts/check_docs.sh`
Expected: `CLEAN` from both.

- [ ] **Step 7: Test the decisions-log failure path (Review Focus 4)**

Add to `check_skills.sh` an assertion that `run0_setup`'s `SKILL.md` states what to do when the log
cannot be written. Run the guard before adding the sentence to confirm it fails, then add it.
Expected: FAIL, then `CLEAN`.

- [ ] **Step 8: Commit**

```bash
git add -A -- plugins/taxon scripts
git commit -m "taxon: shared pages, the skill guard, and run0_setup"
```

---

### Task 2: `run0_cleanH5ad`

**Files:**
- Create: `plugins/taxon/skills/run0_cleanH5ad/SKILL.md`
- Modify: `scripts/check_skills.sh`

**Interfaces:**
- Consumes: `check_skills.sh --skill <name>` from Task 1.
- Produces: nothing later tasks read.

- [ ] **Step 1: Add this skill's row to the guard**

Required content: it writes `0raw/<ds>.0raw.py` from `templates/0raw.template.py`; it owns
`RAW_FILE` and `DROP_SAMPLES`; it reports cells, genes, samples, where `batch` comes from, and
whether counts are in `.X` or `.raw`; it asks the user to check `0raw/<ds>.0raw.sample.csv` and
`.patient.csv`; it confirms `Output contract: OK` in the log.

Plus Review Focus 1: the skill states that a dataset folder which does not exist is reported and
nothing is created under a mistyped path.

- [ ] **Step 2: Run the guard to verify it fails**

Run: `bash scripts/check_skills.sh --skill run0_cleanH5ad`
Expected: non-zero, `FAIL: skill run0_cleanH5ad not found`.

- [ ] **Step 3: Write the skill**

Scope from spec 7.3.2, plus the four placeholders `<ds>`, `<dataset_dir>`, `<pipeline_dir>` filled
in when the script is generated, and a `py_compile` check of the generated script.

- [ ] **Step 4: Run the guard to verify it passes**

Run: `bash scripts/check_skills.sh && bash scripts/check_docs.sh`
Expected: `CLEAN` from both.

- [ ] **Step 5: Commit**

```bash
git add -A -- plugins/taxon scripts
git commit -m "taxon: run0_cleanH5ad skill"
```

---

### Task 3: `run1_QC`

**Files:**
- Create: `plugins/taxon/skills/run1_QC/SKILL.md`
- Modify: `scripts/check_skills.sh`

- [ ] **Step 1: Add this skill's row to the guard**

Required content: it writes `annot/<ds>.annot.py` from the template when absent; it owns `RUN`,
`QC_ONLY`, `SUBCLUSTER`, the six cutoffs **named individually** (`minCount`, `maxCount`, `minGene`,
`maxGene`, `minPctMT`, `maxPctMT`), and the creation-time settings `MARKERS`, `DOTPLOT_ORDER` and
`N_THREADS`; the first pass leaves the cutoffs `None`; it proposes cutoffs from this dataset's own
distributions and says it never reuses another dataset's; changing a cutoff means invoking this
skill again, not the next one.

- [ ] **Step 2: Run the guard to verify it fails**

Run: `bash scripts/check_skills.sh --skill run1_QC`
Expected: non-zero, `FAIL: skill run1_QC not found`.

- [ ] **Step 3: Write the skill**

Scope from spec 7.3.3 and 11.4. Precondition: `0raw/<ds>.0raw.h5ad` exists.

- [ ] **Step 4: Run the guard to verify it passes**

Run: `bash scripts/check_skills.sh && bash scripts/check_docs.sh`
Expected: `CLEAN` from both.

- [ ] **Step 5: Commit**

```bash
git add -A -- plugins/taxon scripts
git commit -m "taxon: run1_QC skill"
```

---

### Task 4: `run1_annot_harmony`

**Files:**
- Create: `plugins/taxon/skills/run1_annot_harmony/SKILL.md`
- Modify: `scripts/check_skills.sh`

- [ ] **Step 1: Add this skill's row to the guard**

Required content: it sets `QC_ONLY = False`, `SUBCLUSTER = False`, `RUN = 1`; `INTEGRATE_BY` is
`"patient"` by **default and not asked**; `"batch"` is named as the alternative in one line and set
on request; it owns `RES` and `N_THREADS`; it warns the run takes hours for ~1M cells, tells the
user to check `free -g`, gives the `nohup` command and says to record the PID.

The guard must assert both halves of the default rule: the string `"patient"` appears as the
default, and the skill does **not** instruct Claude to ask the user which key to use.

- [ ] **Step 2: Run the guard to verify it fails**

Run: `bash scripts/check_skills.sh --skill run1_annot_harmony`
Expected: non-zero, `FAIL: skill run1_annot_harmony not found`.

- [ ] **Step 3: Write the skill**

Scope from spec 7.3.4, 12.3 and 12.8. Precondition: the QC histograms exist and the cutoffs are not
all `None`.

- [ ] **Step 4: Run the guard to verify it passes**

Run: `bash scripts/check_skills.sh && bash scripts/check_docs.sh`
Expected: `CLEAN` from both.

- [ ] **Step 5: Commit**

```bash
git add -A -- plugins/taxon scripts
git commit -m "taxon: run1_annot_harmony skill"
```

---

### Task 5: `run1_annot_subcluster`

**Files:**
- Create: `plugins/taxon/skills/run1_annot_subcluster/SKILL.md`
- Modify: `scripts/check_skills.sh`

- [ ] **Step 1: Add this skill's row to the guard**

Required content: the stage is **optional** and the skill says so; the three verdicts from spec
7.3.5 are all present (recommend / not needed / no), with the "not needed" verdict also saying the
user may still split; two modes, before a pass and after a pass, and the skill says which it is in;
the after-pass mode reads `<ds>.claude.merge_candidates.csv` and `<ds>.claude.sibling_markers.csv`;
it owns `SUBCLUSTER` and `SUBCLUSTER_RES`, `RUN` stays 1; the resolutions 0.8 / 0.5 / 0.3 with the
reason for each; the deletion rule **with its cost** (labelling already done is thrown away).

Negative assertion: the file must not instruct any writing of `claude.output.csv`.

Plus Review Focus 5: the precondition detects a run still in progress from the pipeline log rather
than reading a half-written `annot.h5ad`.

- [ ] **Step 2: Run the guard to verify it fails**

Run: `bash scripts/check_skills.sh --skill run1_annot_subcluster`
Expected: non-zero, `FAIL: skill run1_annot_subcluster not found`.

- [ ] **Step 3: Write the skill**

Scope from spec 7.3.5 and 12.2.

- [ ] **Step 4: Run the guard to verify it passes**

Run: `bash scripts/check_skills.sh && bash scripts/check_docs.sh`
Expected: `CLEAN` from both.

- [ ] **Step 5: Commit**

```bash
git add -A -- plugins/taxon scripts
git commit -m "taxon: run1_annot_subcluster skill, optional stage with three verdicts"
```

---

### Task 6: `run1_annot_claudeLabel`

**Files:**
- Create: `plugins/taxon/skills/run1_annot_claudeLabel/SKILL.md`
- Modify: `scripts/check_skills.sh`

- [ ] **Step 1: Add this skill's row to the guard**

Required content: it fills `celltype`, `L1`, `confidence`, `flag` and `evidence` by the rules in
`../../shared/annotation.md`, which it links; it runs the position check against
`markers/umap-reference/`; after a subclustering pass it replaces the rows of the split clusters
with the new `clustR3sub` rows and keeps rows already annotated; it may be invoked twice in a
dataset; it shows a per-cluster summary with evidence and confidence before RUN 2; a cluster that
fits no type keeps the closest label at low confidence with the genes named; it never edits the
marker file.

Negative assertion: the file must not instruct any editing of `annot.py`.

- [ ] **Step 2: Run the guard to verify it fails**

Run: `bash scripts/check_skills.sh --skill run1_annot_claudeLabel`
Expected: non-zero, `FAIL: skill run1_annot_claudeLabel not found`.

- [ ] **Step 3: Write the skill**

Scope from spec 7.3.6 and 11.3. Its next command is RUN 2 when no row is blank, and
`run1_annot_subcluster` otherwise.

- [ ] **Step 4: Run the guard to verify it passes**

Run: `bash scripts/check_skills.sh && bash scripts/check_docs.sh`
Expected: `CLEAN` from both.

- [ ] **Step 5: Commit**

```bash
git add -A -- plugins/taxon scripts
git commit -m "taxon: run1_annot_claudeLabel skill"
```

---

### Task 7: `run2_annot_UMAP`

**Files:**
- Create: `plugins/taxon/skills/run2_annot_UMAP/SKILL.md`
- Modify: `scripts/check_skills.sh`

- [ ] **Step 1: Add this skill's row to the guard**

Required content: it owns `RUN` and the three figure settings `UMAP_COLORS`, `UMAP_EXTRA_ROW`,
`FIG3_COLORS`; it checks the saved object read-only after the run and reports whether `.X` still
holds raw counts; it states that figures 1 and 2 keep the removed cells through
`uns['removed_cells']`, so relabelling needs RUN 2 only, never RUN 1; it checks
`figure3_final.png` against the reference neighbours.

Plus Review Focus 2: the precondition refuses a partly filled `claude.output.csv` and names the
blank rows.
Plus Review Focus 3: the read-only raw-count check runs for every dataset, including scripts
generated before the template change of Task 10.

- [ ] **Step 2: Run the guard to verify it fails**

Run: `bash scripts/check_skills.sh --skill run2_annot_UMAP`
Expected: non-zero, `FAIL: skill run2_annot_UMAP not found`.

- [ ] **Step 3: Write the skill**

Scope from spec 7.3.7 and 12.6.

- [ ] **Step 4: Run the guard to verify it passes**

Run: `bash scripts/check_skills.sh && bash scripts/check_docs.sh`
Expected: `CLEAN` from both.

- [ ] **Step 5: Commit**

```bash
git add -A -- plugins/taxon scripts
git commit -m "taxon: run2_annot_UMAP skill with the raw-count check"
```

---

### Task 8: `query`

**Files:**
- Create: `plugins/taxon/skills/query/SKILL.md`
- Modify: `scripts/check_skills.sh`

- [ ] **Step 1: Add this skill's row to the guard**

Required content: it changes no file, ever, and says so; it carries the whole-run map and the
per-stage settings table from the old `workflow-prompts.md`; it names the skill that does each
stage; it answers job-status questions using `../../shared/pipeline-basics.md`; it reads the
dataset's state before answering a feasibility question.

The worked example must be present and must distinguish both cases: cells removed by RUN 2
annotation are recoverable through `uns['removed_cells']` so RUN 2 alone suffices, while cells
dropped at cell QC in RUN 1 are absent from the object and need looser cutoffs and a rerun from
`run1_QC`.

- [ ] **Step 2: Run the guard to verify it fails**

Run: `bash scripts/check_skills.sh --skill query`
Expected: non-zero, `FAIL: skill query not found`.

- [ ] **Step 3: Write the skill**

Scope from spec 7.3.8 and 11.5. Also answers "how do I install this?" by pointing at `README.md`.

- [ ] **Step 4: Run the guard to verify it passes**

Run: `bash scripts/check_skills.sh && bash scripts/check_docs.sh`
Expected: `CLEAN` from both.

- [ ] **Step 5: Commit**

```bash
git add -A -- plugins/taxon scripts
git commit -m "taxon: query skill"
```

---

### Task 9: `summary`

**Files:**
- Create: `plugins/taxon/skills/summary/SKILL.md`
- Modify: `scripts/check_skills.sh`

- [ ] **Step 1: Add this skill's row to the guard**

Required content: it changes no file; it reads the two pipeline logs, the decisions log,
`claude.output.csv` and the sample / patient CSVs; it reports time per stage from the log
timestamps, the six cutoffs as finally set, cells before and after QC, samples dropped with the
reason for each (`DROP_SAMPLES` from the decisions log, and samples dropped as incomplete by the
script), `INTEGRATE_BY` and `RES`, whether subclustering happened and at which resolutions, the
annotation outcome with the confidence spread, the final cell / sample / patient counts, the seeds
and `N_THREADS` of each run, and the `cellPipe` commit of each run.

The guard must assert the never-guess rule: anything absent from a log or a file is reported as
`not recorded`, never inferred.

- [ ] **Step 2: Run the guard to verify it fails**

Run: `bash scripts/check_skills.sh --skill summary`
Expected: non-zero, `FAIL: skill summary not found`.

- [ ] **Step 3: Write the skill**

Scope from spec 7.3.9 and 12.4.

- [ ] **Step 4: Run the guard to verify it passes**

Run: `bash scripts/check_skills.sh && bash scripts/check_docs.sh`
Expected: `CLEAN` from both.

- [ ] **Step 5: Commit**

```bash
git add -A -- plugins/taxon scripts
git commit -m "taxon: summary skill"
```

---

### Task 10: Template changes — seed logging and the raw-count assertion

**Files:**
- Modify: `templates/annot.template.py`
- Create: `scripts/check_template.sh`

**Interfaces:**
- Consumes: nothing from earlier tasks.
- Produces: `scripts/check_template.sh`, run by Task 11's final verification.

- [ ] **Step 1: Write the failing test — `scripts/check_template.sh`**

Two conditions, each expressed as the condition and not as one quoted line:

1. In `templates/annot.template.py`, a raw-count assertion on `adata.X` appears **after**
   `cp.removeLowQual(` and **before** the `adata.write_h5ad(ANNOT_H5AD)` that follows it, and its
   failure path raises rather than warns.
2. A log line recording the seed values appears in the RUN-1 setup block, before
   `cp.umapHarmony(`.

Also: `python3 -m py_compile templates/annot.template.py` succeeds.

- [ ] **Step 2: Run it to verify it fails**

Run: `bash scripts/check_template.sh`
Expected: non-zero, two `FAIL:` lines. The current template has neither.

- [ ] **Step 3: Add the seed log line**

In the RUN 1 block, before `cp.umapHarmony(`, log the seeds actually in force. Take them from the
`cellPipe` function defaults rather than hardcoding: `cp.umapHarmony` (PCA and Harmony, 0),
`cp.run_umap` and `cp.clustNmarkers` (42), alongside `N_THREADS`. One `cp.log.info` line.

Do not add a `SEED` entry to the USER INPUT block: spec 12.9 forbids it, because the two default
values differ by design and collapsing them would change every existing dataset's results.

- [ ] **Step 4: Add the raw-count assertion**

Immediately before the final `adata.write_h5ad(ANNOT_H5AD)` in RUN 2 (the one after
`cp.removeLowQual`), assert `cp._is_raw_counts(adata.X)` and raise with a message naming the
dataset when it is false; log the success case. `cp.check_raw_output` is not used here: it
re-checks metadata columns RUN 2 does not alter.

- [ ] **Step 5: Run the test to verify it passes**

Run: `bash scripts/check_template.sh`
Expected: `CLEAN`, and `py_compile` succeeds.

- [ ] **Step 6: Prove the assertion fires**

On a small synthetic AnnData only (never real data), run the assertion's condition against an
object whose `.X` has been log-normalised, and confirm it raises.
Expected: the assertion raises; record the one-line output.

- [ ] **Step 7: Commit**

```bash
git add -A -- templates scripts
git commit -m "annot template: log the seeds, assert raw counts before the final write"
```

---

### Task 11: Repository fixes, completeness, version bump, and verification from a fresh clone

**Files:**
- Modify: `README.md`, `CLAUDE.md`, `scripts/check_docs.sh`,
  `plugins/taxon/.claude-plugin/plugin.json`, `CHANGELOG.md`

- [ ] **Step 1: Run the completeness check to verify it fails**

Run: `bash scripts/check_skills.sh --complete && bash scripts/check_docs.sh`
Expected: `check_skills.sh --complete` passes (all nine exist by now); `check_docs.sh` fails,
because `README.md` and `CLAUDE.md` still name `plugins/taxon/skills/pbmc-pipeline/`. If
`check_docs.sh` passes here, its skill-path condition is not testing anything: fix it first.

- [ ] **Step 2: Correct `README.md`**

Lines 3, 47, 51, 53-55, 116 and 126. The `check_install.sh` path becomes `scripts/check_install.sh`.
The nine skills replace `/taxon:pbmc-pipeline`. **The update story is replaced**: the claim that the
plugin "loads in place" is wrong (spec 11.2). Use the three commands from the corrected
`setup.md` section 2, now `shared/install.md`, and say which files each one updates.

- [ ] **Step 3: Correct `CLAUDE.md`**

Lines 5 and 9: the skill path becomes the nine skills under `plugins/taxon/skills/`, and the server
rules move to `plugins/taxon/shared/server-rules.md`.

- [ ] **Step 4: Update `scripts/check_docs.sh`**

Its skill scan must follow `plugins/taxon/skills/*/SKILL.md` and `plugins/taxon/shared/*.md`, and
its `${user_config...}` condition must allow those only in `SKILL.md` files.

- [ ] **Step 5: Run the tests to verify they pass**

Run: `bash scripts/check_docs.sh && bash scripts/check_skills.sh --complete && bash scripts/check_template.sh`
Expected: `CLEAN` three times.

- [ ] **Step 6: Rename the marketplace to `oylab`**

`.claude-plugin/marketplace.json`: `"name": "yylim"` -> `"name": "oylab"`. The name is a label, tied
to no account; the plugin stays `taxon`, so the skills stay `/taxon:<name>` and only the install and
update strings change, to `taxon@oylab`.

Every place the old string appears must follow: `README.md`, `shared/install.md`, and any
`claude plugin` command in the skills. Add a condition to `scripts/check_docs.sh` that fails on
`taxon@yylim` or a marketplace named `yylim` anywhere outside `CHANGELOG.md`; run it before the
rename to watch it fail, then rename.

Expected: FAIL naming each stale occurrence, then `CLEAN`.

The user's own install must be redone once, because `pluginConfigs` is keyed by `taxon@yylim`:
`claude plugin marketplace remove yylim`, `claude plugin marketplace add <clone>`, then
`claude plugin install taxon@oylab` with the three `--config` values. Do not run these: give them
to the user in Step 9's report.

- [ ] **Step 7: Bump the version and write the changelog**

`plugins/taxon/.claude-plugin/plugin.json`: `version` to `0.3.0`. A dated `CHANGELOG.md` entry under
`## 2026-12-16` naming the nine skills, the shared folder, the two template changes and the README
correction, and saying that dataset scripts already generated keep the old behaviour until
regenerated.

- [ ] **Step 8: Validate both manifests**

```bash
claude plugin validate .claude-plugin/marketplace.json
claude plugin validate plugins/taxon/.claude-plugin/plugin.json
```
Expected: `Validation passed` twice.

- [ ] **Step 9: Commit and push**

```bash
git add -A
git commit -m "taxon 0.3.0: nine stage skills, shared pages, corrected update story"
git push origin master
```

- [ ] **Step 10: Verify from a fresh clone**

Clone the pushed repository into a temporary directory inside `$HOME`, and from that clone run
`bash scripts/check_skills.sh --complete`, `bash scripts/check_docs.sh`,
`bash scripts/check_template.sh` and `bash scripts/check_install.sh <clone>`.
Expected: `CLEAN` from the first three, `OK` from the fourth. Delete the clone afterwards.

This step is not optional: it is the only check that catches a file created locally but never
committed.

---

## Final verification

- [ ] `bash scripts/check_skills.sh --complete` -> `CLEAN`, nine skills, no more, no fewer
- [ ] `bash scripts/check_docs.sh` -> `CLEAN`
- [ ] `bash scripts/check_template.sh` -> `CLEAN`
- [ ] `git log --format='%an <%ae>' -11 | sort -u` -> only `yangroroe <yangroroe@users.noreply.github.com>`
- [ ] `git status -sb` -> clean and in sync with `origin/master`
- [ ] The installed copy is updated and matches the working tree:
  `claude plugin marketplace update yylim && claude plugin update taxon@yylim`, then
  `diff -rq ~/.claude/plugins/cache/yylim/taxon/0.3.0 plugins/taxon` -> no differences
- [ ] After restarting Claude Code, all nine skills appear and `/taxon:run1_QC` resolves. If the
  menu normalises the underscores, record the real names and rename the folders in a follow-up
  commit with a version bump (spec section 9).
