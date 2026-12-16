#!/bin/sh
# check_skills.sh - every taxon skill carries the cross-cutting rules and its own stage content.
#
#   check_skills.sh                every skill present must comply (fails if none exist)
#   check_skills.sh --skill NAME   that skill only
#   check_skills.sh --complete     additionally: exactly the nine expected skills exist
#
# Conditions are matched as families of phrasing, not as one quoted sentence: a guard that
# matches the exact string the spec quotes tests the spec, not the document.
set -u

ROOT=$(cd "$(dirname "$0")/.." && pwd)
SKILLS="$ROOT/plugins/taxon/skills"
SHARED="$ROOT/plugins/taxon/shared"
EXPECTED="query run0_cleanH5ad run0_setup run1_QC run1_annot_claudeLabel run1_annot_harmony run1_annot_subcluster run2_annot_UMAP summary"

fail=0
only=""
complete=0
for arg in "$@"; do
  case "$arg" in
    --complete) complete=1 ;;
    --skill) only="PENDING" ;;
    --*) echo "FAIL: unknown option $arg"; exit 2 ;;
    *) [ "$only" = "PENDING" ] && only="$arg" ;;
  esac
done
[ "$only" = "PENDING" ] && { echo "FAIL: --skill needs a name"; exit 2; }

f() { echo "FAIL: $1"; fail=1; }
need() { grep -Eiq -- "$3" "$1" || f "$2"; }
deny() { if grep -Eiq -- "$3" "$1"; then f "$2"; fi; }

# ---- the skill set -------------------------------------------------------
if [ ! -d "$SKILLS" ]; then
  echo "FAIL: no skills directory at $SKILLS"
  exit 1
fi
present=$(ls "$SKILLS" 2>/dev/null | sort | tr '\n' ' ' | sed 's/ $//')
[ -n "$present" ] || { echo "FAIL: no skills found in $SKILLS"; exit 1; }

if [ "$complete" = "1" ]; then
  want=$(echo "$EXPECTED" | tr ' ' '\n' | sort | tr '\n' ' ' | sed 's/ $//')
  if [ "$present" != "$want" ]; then
    f "skill set is '$present', expected '$want'"
  fi
fi

if [ -n "$only" ] && [ ! -d "$SKILLS/$only" ]; then
  echo "FAIL: skill $only not found"
  exit 1
fi

# ---- shared pages carry no ${user_config} --------------------------------
if [ -d "$SHARED" ]; then
  if grep -rl '${user_config' "$SHARED" 2>/dev/null | grep -q .; then
    f "\${user_config} found in plugins/taxon/shared (substituted in SKILL.md only)"
  fi
fi

# ---- per skill -----------------------------------------------------------
for dir in "$SKILLS"/*; do
  [ -d "$dir" ] || continue
  name=$(basename "$dir")
  [ -z "$only" ] || [ "$only" = "$name" ] || continue
  s="$dir/SKILL.md"
  if [ ! -f "$s" ]; then f "$name: no SKILL.md"; continue; fi

  declared=$(awk -F':[ ]*' '/^name:/{print $2; exit}' "$s")
  [ "$declared" = "$name" ] || f "$name: frontmatter name is '$declared', must equal the folder name"
  awk -F':[ ]*' '/^description:/{print $2; exit}' "$s" | grep -q '[A-Za-z]' \
    || f "$name: empty or missing description"

  # the six rules every skill carries
  need "$s" "$name: must say Claude never runs the pipeline" \
       '[Cc]laude (does not|never) runs?|[Cc]laude runs nothing'
  for key in pipeline_dir datasets_root python; do
    need "$s" "$name: missing \${user_config.$key}" '\$\{user_config\.'"$key"'\}'
  done
  need "$s" "$name: missing the bracket convention" \
       '(<pipeline_dir>|<datasets_root>|<PY>)'
  need "$s" "$name: missing the 'old -> new' reporting rule" \
       '(old -> new|old → new|old value.*new value)'
  need "$s" "$name: missing a precondition section" \
       '(precondition|^#+ .*requires|before it does anything|before doing anything)'
  need "$s" "$name: missing the decisions-log rule" \
       '(decisions\.log|decisions log)'
  need "$s" "$name: missing the statement for a log that cannot be written" \
       'log[^.]*(cannot|could not|can not) be (written|appended)|(cannot|could not) (write|append)[^.]*log'

  # the two standing rules
  need "$s" "$name: missing the raw-counts rule" '\.X[^.]*raw counts|raw counts[^.]*\.X'
  need "$s" "$name: missing the seed rule" 'seed'

  # M2: brackets are for the shared pages; a command in a SKILL.md must carry the real value
  if awk '/^```/{inblock=!inblock; next} inblock' "$s" \
     | grep -Eq '<(datasets_root|pipeline_dir|PY)>'; then
    f "$name: a command block uses <brackets>; SKILL.md substitutes \${user_config.*}, use that"
  fi

  # I12: every skill states which read-only actions are always allowed
  need "$s" "$name: must say read-only reads are always allowed" \
       '(read-only|py_compile)[^.]{0,80}(always allowed|allowed without asking)|always allowed'

  # I11: a link to a page that no longer exists
  for dead in new-dataset setup workflow-prompts; do
    deny "$s" "$name: links the deleted page $dead.md" "[^a-z-]$dead\.md"
  done

  # shared pages it must link, and every shared link must resolve
  for page in server-rules pipeline-basics; do
    need "$s" "$name: must link ../../shared/$page.md" "shared/$page\.md"
  done
  for link in $(grep -o '\.\./\.\./shared/[A-Za-z0-9_-]*\.md' "$s" | sort -u); do
    target="$SHARED/$(basename "$link")"
    [ -f "$target" ] || f "$name: link $link does not resolve to a file"
  done

  # ---- stage-specific content ------------------------------------------
  case "$name" in
    run0_setup)
      need "$s" "$name: must check the four dataset folders" \
           'rawData/.*0raw/.*annot/|annot/figures/'
      need "$s" "$name: must promise not to delete, move or overwrite" \
           '(never delete|not delete|without deleting|never overwrite|not overwrite)'
      need "$s" "$name: must cover raw files that are not one h5ad" \
           'rawData\.py'
      for col in sample patient disease subtype timepoint age sex tissue batch ethnicity; do
        need "$s" "$name: metadata column '$col' not named" "$col"
      done
      ;;
    run0_cleanH5ad)
      need "$s" "$name: must write 0raw.py from the template" '0raw\.template\.py'
      need "$s" "$name: must own RAW_FILE" 'RAW_FILE'
      need "$s" "$name: must own DROP_SAMPLES" 'DROP_SAMPLES'
      need "$s" "$name: must report where batch comes from" '(batch[^.]*(comes from|read from|taken from)|where .{0,24}batch)'
      need "$s" "$name: must say whether counts are in .X, a layer or .raw" '\.raw'
      need "$s" "$name: must ask the user to check the sample and patient CSVs" '(0raw\.sample\.csv|sample\.csv)'
      need "$s" "$name: must confirm the output contract in the log" 'Output contract'
      need "$s" "$name: must refuse a dataset folder that does not exist" '(does not exist|not found|no such dataset|cannot find)'
      ;;
    run1_QC)
      need "$s" "$name: must create annot.py from the template" 'annot\.template\.py'
      need "$s" "$name: must set QC_ONLY" 'QC_ONLY'
      for c in minCount maxCount minGene maxGene minPctMT maxPctMT; do
        need "$s" "$name: cutoff $c not named" "$c"
      done
      need "$s" "$name: must own MARKERS" 'MARKERS'
      need "$s" "$name: must own DOTPLOT_ORDER" 'DOTPLOT_ORDER'
      need "$s" "$name: must own N_THREADS" 'N_THREADS'
      need "$s" "$name: first pass leaves the cutoffs None" '(None|not applied|all off)'
      need "$s" "$name: must refuse another dataset's cutoffs" \
           "(never reuse|not reuse|never another dataset|this dataset's own)"
      need "$s" "$name: must say a changed cutoff means this skill again" \
           '(again|re-?run this|invoke this skill)'
      need "$s" "$name: must name the histogram file" 'qc_histograms'
      need "$s" "$name: must say a reclustering needs claude.output.csv deleted" \
           '[Dd]elete[^\n]{0,60}claude\.output\.csv'
      ;;
    run1_annot_harmony)
      need "$s" "$name: must set QC_ONLY False" 'QC_ONLY'
      need "$s" "$name: must set SUBCLUSTER False" 'SUBCLUSTER'
      need "$s" "$name: must own INTEGRATE_BY" 'INTEGRATE_BY'
      need "$s" "$name: must own RES" '\bRES\b'
      need "$s" "$name: patient must be stated as the default" \
           '(default[^.]*patient|patient[^.]*default)'
      need "$s" "$name: batch must be named as the alternative" 'batch'
      deny "$s" "$name: must not ask the user which integration key to use" \
           '(ask the user which|ask which key|ask the user whether to integrate)'
      need "$s" "$name: must warn the run is long" '(hours|long run|overnight)'
      need "$s" "$name: must tell the user to check free memory" 'free -g'
      need "$s" "$name: must give the background command and the PID" '(nohup|PID)'
      need "$s" "$name: must say a reclustering needs claude.output.csv deleted" \
           '[Dd]elete[^\n]{0,60}claude\.output\.csv'
      deny "$s" "$name: must not claim RUN 1 always writes an empty template" \
           'an empty[^.]{0,20}claude\.output\.csv'
      need "$s" "$name: N_THREADS must defer to run1_QC as its owner" \
           'run1_QC[^.]{0,80}N_THREADS|N_THREADS[^.]{0,80}run1_QC'
      ;;
    run1_annot_subcluster)
      need "$s" "$name: must say the stage is optional" 'optional'
      need "$s" "$name: must carry the recommend verdict" '(recommend)'
      need "$s" "$name: must carry the not-needed verdict" '(not needed|probably not|not worth)'
      need "$s" "$name: must say the user may split anyway" \
           '(may still|can still|if you want|your call)'
      need "$s" "$name: must require clearly mixed evidence to recommend" \
           '(clearly mixed|very mixed|two cell types|both lineages)'
      need "$s" "$name: must describe the before-pass mode" '(before a pass|before the pass|first mode)'
      need "$s" "$name: must describe the after-pass mode" '(after a pass|after the pass|second mode)'
      need "$s" "$name: after-pass must read merge_candidates" 'merge_candidates'
      need "$s" "$name: after-pass must read sibling_markers" 'sibling_markers'
      need "$s" "$name: must own SUBCLUSTER_RES" 'SUBCLUSTER_RES'
      need "$s" "$name: must give the three resolutions" '0\.8'
      need "$s" "$name: must give the low resolutions" '0\.3'
      need "$s" "$name: must carry the deletion rule" 'delete'
      need "$s" "$name: deletion rule must state its cost" \
           '(thrown away|lost|labelled again|label them again|again from scratch)'
      need "$s" "$name: must detect a run still in progress from the log" \
           '(still running|in progress|not finished|half-written)'
      need "$s" "$name: must handle a dataset already finalised by RUN 2" \
           'RUN 2 done|already final'
      need "$s" "$name: must state that it never writes claude.output.csv" \
           'never (fills?|writes?|edits?)[^\n]{0,40}claude\.output\.csv'
      ;;
    run1_annot_claudeLabel)
      need "$s" "$name: must link the annotation rules" 'shared/annotation\.md'
      for c in celltype L1 confidence flag evidence; do
        need "$s" "$name: column $c not named" "$c"
      done
      need "$s" "$name: must run the position check" '(position check|nearest_clusters|umap-reference)'
      need "$s" "$name: must handle the subcluster rows" 'clustR3sub'
      need "$s" "$name: must keep rows already annotated" '(already annotated|already filled|keeps? the rows)'
      need "$s" "$name: must say it may be invoked twice" '(twice|two passes|second time)'
      need "$s" "$name: must show a summary before RUN 2" '(summary|before RUN 2)'
      need "$s" "$name: must keep an unfittable cluster at low confidence" '(low confidence|closest label)'
      need "$s" "$name: must never edit the marker file" '(never[^.]*marker file|not edit[^.]*marker)'
      need "$s" "$name: must say relabelling needs RUN 2 only" '(RUN 2 only|only RUN 2|never RUN 1|not RUN 1)'
      need "$s" "$name: must check the pipeline log before trusting the tables" \
           'pipeline_log'
      need "$s" "$name: must warn the tables may be from the previous run" \
           '(previous run|stale|earlier run)'
      need "$s" "$name: must state that it never edits annot.py" \
           'never (edits?|sets?|changes?)[^.]{0,30}annot\.py'
      ;;
    run2_annot_UMAP)
      need "$s" "$name: must own UMAP_COLORS" 'UMAP_COLORS'
      need "$s" "$name: must own UMAP_EXTRA_ROW" 'UMAP_EXTRA_ROW'
      need "$s" "$name: must own FIG3_COLORS" 'FIG3_COLORS'
      need "$s" "$name: must refuse a partly filled template" \
           '(blank|empty row|not filled|partly filled)'
      need "$s" "$name: must say RUN 2 itself raises on a missing celltype" \
           '(raises|error|stops with)'
      need "$s" "$name: the condition is a filled celltype, not a non-blank row" \
           'celltype'
      deny "$s" "$name: must not claim RUN 2 carries empty labels through" \
           'does not stop for it|carried into the final object as empty'
      need "$s" "$name: must give a method for the read-only raw-count check" \
           '(backed=|read_h5ad)'
      need "$s" "$name: must name the blank rows rather than proceed" \
           '(name (the|which)|list the|say which) '
      need "$s" "$name: must check the saved object read-only after the run" \
           '(read-only|after the run)'
      need "$s" "$name: must cover scripts generated before the template change" \
           '(older script|already generated|generated before|existing dataset script)'
      need "$s" "$name: must explain removed_cells" 'removed_cells'
      need "$s" "$name: must say relabelling needs RUN 2 only" '(RUN 2 only|only RUN 2|never RUN 1|not RUN 1)'
      need "$s" "$name: must check the final map against the reference" '(umap-reference|figure3)'
      ;;
    query)
      need "$s" "$name: must say it changes no file" '(changes no file|never changes a file|writes nothing|changes nothing)'
      need "$s" "$name: must carry the whole-run map" '(run0_setup.*run1_QC|at a glance|whole run)'
      need "$s" "$name: must carry the per-stage settings table" 'QC_ONLY'
      for k in run0_setup run0_cleanH5ad run1_QC run1_annot_harmony run1_annot_subcluster run1_annot_claudeLabel run2_annot_UMAP summary; do
        need "$s" "$name: must name the skill $k" "$k"
      done
      need "$s" "$name: must answer job-status questions" '(still running|job|nohup)'
      need "$s" "$name: must read the dataset state before answering" '(before answering|read the log|check the object|current state)'
      need "$s" "$name: the lowQual example must cover the recoverable case" 'removed_cells'
      need "$s" "$name: the lowQual example must cover the cell-QC case" '(cell QC|cutoffs)'
      need "$s" "$name: must say the two cases differ" '(not possible|cannot|impossible|two cases|which of the two)'
      ;;
    summary)
      need "$s" "$name: must say it changes no file" '(changes no file|never changes a file|writes nothing|changes nothing)'
      need "$s" "$name: must read both pipeline logs" 'pipeline_log'
      need "$s" "$name: must read the decisions log" 'claude\.decisions\.log'
      need "$s" "$name: must report time per stage" '(how long|time per stage|duration|elapsed)'
      need "$s" "$name: must report the cutoffs as finally set" 'maxPctMT'
      need "$s" "$name: must report cells before and after QC" '(before and after|after QC)'
      need "$s" "$name: must report dropped samples with reasons" 'DROP_SAMPLES'
      need "$s" "$name: must report samples dropped as incomplete" 'incomplete'
      need "$s" "$name: must report the integration key" 'INTEGRATE_BY'
      need "$s" "$name: must report whether subclustering happened" 'SUBCLUSTER'
      need "$s" "$name: must report the confidence spread" 'confidence'
      need "$s" "$name: must report the seeds" 'seed'
      need "$s" "$name: must report N_THREADS" 'N_THREADS'
      need "$s" "$name: must report the cellPipe commit per run" '(cellPipe commit|commit of each run|commit each run)'
      need "$s" "$name: must never guess" '(not recorded|never guess|never infer)'
      ;;
  esac
done

[ "$fail" = "0" ] && echo "CLEAN"
exit $fail
