# Setting up the pipeline (new machine, new teammate, or a first dataset)

Use when someone says "set up this pipeline", "install cellPipe", "set up a new dataset" or hands over this skill folder
on a machine that has no pipeline yet. Everything needed is in this skill folder: `bundle/` holds the code, the marker
files and the script templates, so nothing has to be retyped or fetched.

## How generated scripts are written

Dataset scripts are **written with their values filled in**: the dataset name and the absolute paths (dataset folder,
pipeline folder, `datasets_processed/` folder) appear as plain strings near the top of the script, as in any hand-made
script, so it runs the same from a terminal, `nohup`, VS Code or a REPL. The user states the values once; Claude writes them in.

- The templates in `bundle/templates/` carry four placeholders: `<ds>` (dataset name, also the file stem),
  `<dataset_dir>` (absolute path of `<collection>/<ds>/`, with a trailing `/`), `<pipeline_dir>` (absolute path of the
  `pipeline/` folder, trailing `/`) and `<processed_dir>` (absolute path of `datasets_processed`, no trailing `/`).
- Generate a script by copying the template and replacing the placeholders everywhere (docstring, comments, code) with
  the user's values. Then check: no `<` placeholder is left (`grep -n "<ds>\|<dataset_dir>\|<pipeline_dir>\|<processed_dir>"`),
  `<PY> -I -m py_compile` passes, and show the user the filled-in lines (`datasetName`, `dataset_dir`, `sys.path.insert`,
  `PROCESSED_H5AD`) before anything runs.
- Never derive names or paths from `__file__` or the working directory. Never leave a path from another person or
  machine in a script: use the values given for this setup.
- Every tunable setting (cutoffs, resolutions, samples to drop, raw file name, thread count) lives in the boxed USER INPUT
  block, never inside the code below it.
- Scripts run as files (`<PY> <script>`), in the background with `nohup` for long jobs. Pasting a whole script into a
  Python REPL does not work (auto-indent or "multiple statements" errors, depending on the REPL); to step through one,
  use `exec(open(path).read())` or an interactive window with `# %%` cells.
- Scripts put the pipeline folder first on the path (`sys.path.insert(0, ...)`, never `append`), so a script uses the
  `cellPipe.py` of its own root even when another copy is importable.

## Target architecture

```
<ROOT>/                                the datasets root (the user chooses it)
├── pipeline/                          code only, no data (git repo)
│   ├── cellPipe.py                    shared functions, serves every dataset
│   ├── CLAUDE.md                      generic rules (layout, two scripts, contract, changing the pipeline)
│   ├── CHANGELOG.md                   one dated line per change to cellPipe.py / markers / skill
│   ├── markers/                       pbmcMarkers.csv, umap-reference/
│   └── skills/pbmc-pipeline/          this skill (SKILL.md, annotation.md, new-dataset.md, setup.md, bundle/)
├── <collection>/<ds>/                 one folder per dataset (a project or atlas name, then the dataset)
│   ├── rawData/                       inputs, never modified
│   ├── 0raw/                          <ds>.0raw.py and its outputs
│   └── annot/                         <ds>.annot.py, its outputs, figures/
└── <ROOT>_processed/                  final objects copied by annot RUN 2 (pbmc_<ds>.annot.h5ad); a sibling of <ROOT>
```

`<processed_dir>` is that last folder: the user's choice (default: next to `<ROOT>`, named `<ROOT's name>_processed`).
Claude Code finds the skill through `~/.claude/skills/pbmc-pipeline` (a symlink or copy of
`<ROOT>/pipeline/skills/pbmc-pipeline`).

## 1. Ask first (one message, then wait)

1. **`<ROOT>`**: where should the datasets root go (new folder or an existing one)? Never write outside it, apart from the skill link and the processed folder.
2. **Python environment**: an existing one (ask for the interpreter path, call it `<PY>`) or create a new one? See step 5 for the packages.
3. **Processed folder** (`<processed_dir>`): where final objects are copied (default above).
4. **Shared machine?** If yes, ask for the rules to follow (who else runs jobs, thread / memory limits, who may stop what)
   and write them to `server-rules.md`; if no, leave `server-rules.md` out and drop its link from SKILL.md.
5. **Git**: initialise `<ROOT>/pipeline` as a git repo? (Every pipeline log records the cellPipe commit.) Ask before the first commit.
6. **First dataset** (optional): collection name, dataset name `<ds>`, where its raw files are. If none yet, stop after step 6.

## 2. Create the tree

`mkdir -p` only; never overwrite, move or delete anything that already exists (use `cp -n`, and report any file skipped).

```
<ROOT>/pipeline/markers/umap-reference    <ROOT>/pipeline/skills    <processed_dir>
```

## 3. Install the code and markers from `bundle/`

Copy from this skill folder, never retype or "recreate from memory":

| From `bundle/` | To |
|---|---|
| `cellPipe.py` | `<ROOT>/pipeline/cellPipe.py` |
| `markers/pbmcMarkers.csv` | `<ROOT>/pipeline/markers/` |
| `markers/umap-reference/*` | `<ROOT>/pipeline/markers/umap-reference/` |
| this skill folder | `<ROOT>/pipeline/skills/pbmc-pipeline/` |

`pbmcMarkers.csv` is the only source of cell-type genes and labels (columns `Celltype, L1, L2, Type, Dir, Gene`;
see annotation.md). A dataset uses it through `MARKERS = "pbmcMarkers.csv"` in its annot.py, which `cellPipe.py` resolves
to `<ROOT>/pipeline/markers/`. Do **not** copy marker files into dataset folders; a tissue other than PBMC gets its own
file in `<ROOT>/pipeline/markers/` with the same columns (incl. `Dir = neg` rows).

Also create:
- `<ROOT>/pipeline/CLAUDE.md`: the generic pipeline rules (layout above, two scripts per dataset, the `0raw.h5ad`
  contract checked by `check_raw_output`, how to change the pipeline). Write it from the contract in `cellPipe.py`
  (`check_raw_output`, `META_STD`) and this file; add a shared-machine section only if asked for in step 1.
- `<ROOT>/pipeline/CHANGELOG.md`: a title and one line saying entries go newest first, one dated line per change.
- `<ROOT>/pipeline/.gitignore` with `__pycache__/` and `*.pyc`; then `git init` if the user agreed.

Link the skill: `ln -s <ROOT>/pipeline/skills/pbmc-pipeline ~/.claude/skills/pbmc-pipeline` (create `~/.claude/skills` if
missing; if a `pbmc-pipeline` already exists there, stop and ask).

## 4. Localise the skill text

The skill documents may still contain the original author's machine paths, user name, server name and environment name
as examples. In the installed copy, search `SKILL.md`, `server-rules.md`, `new-dataset.md` and `CLAUDE.md` for absolute
paths (`/home/`, `~/miniconda3`), user names and host names, and replace each with the teammate's `<ROOT>`,
interpreter and rules. Show the list of replacements before writing. Remove the author's server name from the skill
description. Do not touch `cellPipe.py` or the markers.

## 5. Python environment

Needs: `scanpy`, `anndata` (>= 0.10: `anndata.io.read_elem` is used), `harmonypy`, `igraph`, `leidenalg`, `torch` (CPU is
enough), `umap-learn`, `pynndescent`, `numpy`, `scipy`, `pandas`, `matplotlib`, `seaborn`, `h5py`, `openpyxl`.
Tested with scanpy 1.12, anndata 0.13, harmonypy 2.1, pandas 3, numpy 2.5, torch 2.14 (CPU).
Check with one `import` line; install only after the user agrees, never into an environment they did not choose.
In VS Code, the interpreter must be this one (Python: Select Interpreter), or scripts run from the editor use another Python.

## 5b. Optional: `import cellPipe` in interactive sessions

Scripts need nothing (they add the pipeline folder themselves). For a bare Python prompt, VS Code or `screen`, offer a
one-line path file in the environment: `<PY> -c "import site; print(site.getsitepackages()[0])"` gives the folder; write
`<ROOT>/pipeline` as the only line of `cellpipe.pth` there. Ask first (the environment may be shared); never use
`PYTHONPATH` or copy / symlink `cellPipe.py` (breaks `markers/` and the logged commit). New datasets under `<ROOT>` need no
change; it only breaks if `<ROOT>/pipeline` moves (edit the line). Keep one pipeline copy per environment: scripts of another
root still win because they insert their own folder first.

## 6. Verify (read-only, no real data)

- `<PY> -I -m py_compile <ROOT>/pipeline/cellPipe.py` and both templates.
- `<PY> -I -c "import sys; sys.path.insert(0, '<ROOT>/pipeline'); import cellPipe as cp; print(len(cp.load_markers('pbmcMarkers.csv')))"` prints the number of L1 groups.
- If step 5b was done: the same import from a different working directory prints a path under `<ROOT>/pipeline`.
- `ls` the tree and report it, and say what was skipped because it already existed.

## 7. Add a dataset (first or later)

1. `mkdir -p <ROOT>/<collection>/<ds>/{rawData,0raw,annot/figures}`; the user puts the inputs in `rawData/`.
2. Generate `<ROOT>/<collection>/<ds>/0raw/<ds>.0raw.py` and `.../annot/<ds>.annot.py` from `bundle/templates/`,
   filling the four placeholders with this dataset's values (see "How generated scripts are written"), then run the checks
   listed there and show the filled lines to the user.
3. Look at the inputs (read-only, backed mode for big files) and write only sections 1-3 of the 0raw script (author PCA / UMAP kept in `obsm` if the file has them: new-dataset.md); set
   `RAW_FILE` and `DROP_SAMPLES` in its USER INPUT. Follow new-dataset.md for the contract and the annot settings.
4. Do not run anything on real data: give the user the commands. Running and annotating follow SKILL.md.

## 8. Keeping the bundle current

`bundle/` is a copy. After any change to `cellPipe.py`, the markers or the templates in `<ROOT>/pipeline`, copy the
changed files into `bundle/`, add the CHANGELOG line, and ask before committing. If it is out of date, the next person
who sets up gets old code.

## Never

Run any part of the pipeline (the user runs it manually: give the command, run it only if they then say yes); modify files in `rawData/`; kill processes you did not
start; write outside `<ROOT>` and `<processed_dir>` (except the skill link); leave a placeholder or another person's path in a script.
