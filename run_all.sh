#!/bin/sh
# Runs the unit tests and executes the notebooks in the order of their inputs.
#
#   sh run_all.sh                  tests and Sessions 4 to 8 (requirements.txt)
#   S2=1 sh run_all.sh             also Session 2 Parts A and B
#   ML_KERNEL=name sh run_all.sh   also Session 2 Part C, with the Jupyter kernel of the requirements-ml.txt environment
#
# Each session is one notebook. run_session.py runs it part by part, each part in a kernel of its own.
# PY chooses the interpreter (default python3).
set -e
PY=${PY:-python3}
ROOT="$(cd "$(dirname "$0")" && pwd)"

execute() {
    (cd "$ROOT/$(dirname "$1")" && "$PY" -m nbconvert --to notebook --execute --inplace --ExecutePreprocessor.timeout=3600 \
        --ExecutePreprocessor.kernel_name="${2:-python3}" "$(basename "$1")")
}

"$PY" "$ROOT/code/test_hpge_analysis.py"
"$PY" "$ROOT/code/test_gamma_spec.py"

# The corrected reruns write session4/results and session5/results, which Sessions 7 and 8 read.
execute session7/session7_rerun_of_session4_corrected.ipynb
execute session6/session6_rerun_of_session5_partB_corrected.ipynb
execute session6/session6_rerun_of_session5_partC_corrected.ipynb

# Sessions 4 and 5 with the code of the day. They write results_as_run/ and draw the figures of the notebooks.
session() {
    "$PY" "$ROOT/run_session.py" "$@"
}
session session4/session4.ipynb
session session5/session5.ipynb

session session6/session6.ipynb
session session7/session7.ipynb
session session8/session8.ipynb

# Session 2 runs last, because Parts A and B write again the tables that every notebook above reads.
# Part C runs first, on the tables as they are stored, as it did when it was a notebook of its own.
PARTS=""
if [ -n "$ML_KERNEL" ]; then PARTS="2C"; fi
if [ -n "$S2" ]; then PARTS="$PARTS 2A 2B"; fi
if [ -n "$PARTS" ]; then
    session session2/session2.ipynb --parts $PARTS
fi
