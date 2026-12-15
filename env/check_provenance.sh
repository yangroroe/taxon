#!/usr/bin/env bash
# Verify the env/ provenance files exist and that requirements.lock.txt matches a live environment.
#
# Usage: check_provenance.sh [python]
#   no argument  -> $CONDA_PREFIX/bin/python if a conda env is active, else the recorded default
#   argument     -> check that interpreter (use this after rebuilding the environment yourself)
# It always prints which interpreter it compared against: a pass means nothing if you do not know.
set -uo pipefail
DEFAULT=/home/ouyangjfc/home/yylim/miniconda3/envs/gongbaiwan/bin/python
PY="${1:-${CONDA_PREFIX:+$CONDA_PREFIX/bin/python}}"
PY="${PY:-$DEFAULT}"
cd "$(dirname "$0")"

fail=0
for f in requirements.lock.txt environment.yml environment.min.yml PROVENANCE.md; do
  [ -s "$f" ] || { echo "MISSING $f"; fail=1; }
done
[ "$fail" -eq 0 ] || exit 1

[ -x "$PY" ] || { echo "FAIL: not an executable interpreter: $PY"; exit 1; }
echo "comparing requirements.lock.txt against: $PY"

if diff <("$PY" -m pip freeze) <(grep -v '^#' requirements.lock.txt); then
  echo "OK ($PY)"
else
  echo "the lock file does not match $PY"
  echo "if you rebuilt the environment, regenerate env/ and add a CHANGELOG.md line"
  exit 1
fi
