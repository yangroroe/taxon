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
       '(never run|does not run|the user runs|you run) '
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
      ;;
  esac
done

[ "$fail" = "0" ] && echo "CLEAN"
exit $fail
