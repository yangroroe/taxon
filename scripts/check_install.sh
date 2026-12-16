#!/usr/bin/env bash
# Verify a taxon pipeline folder is complete and is yours. Usage: check_install.sh <pipeline_dir>
# Read-only.
set -uo pipefail
DIR="${1:-}"
[ -n "$DIR" ] || { echo "usage: check_install.sh <pipeline_dir>"; exit 2; }
[ -d "$DIR" ] || { echo "FAIL: not a directory: $DIR"; exit 1; }
DIR="$(cd "$DIR" && pwd -P)"
fail=0

# The whole point of the plugin is that nobody's setup depends on another person's home. A complete
# checkout belonging to someone else would otherwise pass every file check below.
case "$DIR/" in
  "$HOME"/*) ;;
  *) echo "FAIL: $DIR is not inside your home directory ($HOME)."
     echo "      pipeline_dir must be your own clone: another person's checkout would make your logs"
     echo "      cite their commit, and you could not pull."
     fail=1;;
esac

for f in cellPipe.py \
         markers/pbmcMarkers.csv \
         markers/umap-reference/pbmcNeighbours_healthy.csv \
         markers/umap-reference/pbmcUMAPreference_healthy.csv \
         markers/umap-reference/pbmcUMAPreference_healthy.png \
         templates/0raw.template.py \
         templates/annot.template.py; do
  [ -s "$DIR/$f" ] || { echo "FAIL: missing or empty: $f"; fail=1; }
done

# How many layout files SHOULD there be: ask the repository, so adding one does not break everyone.
want=$(git -C "$DIR" ls-files markers/umap-reference/layout 2>/dev/null | grep -c '\.csv$' || true)
[ "${want:-0}" -gt 0 ] || want=12
have=$(ls "$DIR"/markers/umap-reference/layout/*.csv 2>/dev/null | wc -l)
if [ "$have" -lt "$want" ]; then
  echo "FAIL: markers/umap-reference/layout/ has $have CSV files, the repository tracks $want"
  echo "      an incomplete layout/ degrades the annotation position check silently"
  fail=1
fi

if [ "$fail" -eq 0 ]; then
  echo "OK: $DIR is your own complete pipeline folder ($have layout files)"
else
  echo "pipeline_dir is wrong, not yours, or the clone is incomplete: $DIR"
fi
exit $fail
