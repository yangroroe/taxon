#!/usr/bin/env bash
# The annot template must log the seeds it uses and prove the final object still holds raw counts.
# Both are conditions on position in the file, not on one quoted line, so they are checked by order.
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
T=templates/annot.template.py
fail=0

python3 - "$T" <<'PY' || fail=1
import re, sys
src = open(sys.argv[1]).read().splitlines()
def find(pat, start=0):
    rx = re.compile(pat)
    for i in range(start, len(src)):
        if rx.search(src[i]):
            return i
    return -1

ok = True

# 1. the seed log line, in the RUN 1 setup, before Harmony runs
harmony = find(r'cp\.umapHarmony\(')
seedlog = find(r'cp\.log\.info\(.*[Ss]eed')
if seedlog < 0:
    print("FAIL: no cp.log.info line recording the seeds"); ok = False
elif harmony < 0:
    print("FAIL: cp.umapHarmony( not found, cannot place the seed log"); ok = False
elif seedlog > harmony:
    print("FAIL: the seed log line is after cp.umapHarmony(, it must come before"); ok = False

# 2. the raw-count assertion, after removeLowQual and before the final write
rm = find(r'cp\.removeLowQual\(')
if rm < 0:
    print("FAIL: cp.removeLowQual( not found"); ok = False
else:
    write = find(r'\.write_h5ad\(ANNOT_H5AD\)', rm)
    if write < 0:
        print("FAIL: no write_h5ad(ANNOT_H5AD) after cp.removeLowQual("); ok = False
    else:
        window = "\n".join(src[rm:write])
        if not re.search(r'_is_raw_counts\(.*\.X\)|check_raw_output\(', window):
            print("FAIL: no raw-count assertion between cp.removeLowQual( and the final write")
            ok = False
        elif not re.search(r'raise\b', window):
            print("FAIL: the raw-count check does not raise; a warning is not an assertion")
            ok = False

# M4: Harmony's seed is run_harmony's own default, not umapHarmony's. Both are 0 today, so a line
# that reads only umapHarmony is true now and wrong the moment one default moves - and `summary`
# reports these lines as the reproducibility record.
if seedlog >= 0:
    block = "\n".join(src[seedlog:seedlog + 6])
    if "run_harmony" not in block:
        print("FAIL: the seed log attributes Harmony to umapHarmony; read cp.run_harmony's own default")
        ok = False

# M6: a failed raw-count assertion must reach the pipeline log, not only nohup.out
if rm >= 0 and write > rm:
    window = src[rm:write]
    rai = [i for i, l in enumerate(window) if "raise" in l]
    if rai:
        before = "\n".join(window[:rai[0]])
        if "log.info" not in before and "log.error" not in before:
            print("FAIL: the assertion raises without logging; the pipeline log records nothing")
            ok = False

# 3. no SEED setting was added to USER INPUT: the two defaults differ by design
user_end = find(r'END OF USER INPUT')
if user_end > 0 and re.search(r'^\s*SEED\s*=', "\n".join(src[:user_end]), re.M):
    print("FAIL: a SEED setting in USER INPUT would change every existing dataset's results")
    ok = False

sys.exit(0 if ok else 1)
PY

python3 -m py_compile "$T" || { echo "FAIL: $T does not compile"; fail=1; }

[ "$fail" -eq 0 ] && echo CLEAN
exit $fail
