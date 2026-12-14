#!/bin/sh
# Exports the session notebooks to PDF through LaTeX (nbconvert and xelatex), with the layout in export/labbook/.
#
#   sh export.sh                               the printed pages of every session notebook
#   sh export.sh session2/session2.ipynb       one session
#   FULL=1 sh export.sh                        the same pages with every code cell and every output
#   OUT=folder sh export.sh                    where the PDFs go (default pdf/)
#
# The printed pages hold the text of a notebook (with its typed tables and results), its figures and its code extracts.
# The code cells and their printed output are hidden as export/print_pages.py describes. The notebooks are not changed.
# PY chooses the interpreter (default python3). The notebooks are exported as they are stored, so run them first.
set -e
PY=${PY:-python3}
ROOT="$(cd "$(dirname "$0")" && pwd)"
OUT=${OUT:-"$ROOT/pdf"}
mkdir -p "$OUT"
if [ "$#" -gt 0 ]; then LIST="$*"; else LIST=$(cd "$ROOT" && ls session*/*.ipynb | grep -v _rerun_of_); fi
for nb in $LIST; do
    if [ -n "$FULL" ]; then
        "$PY" -m nbconvert --to pdf --template labbook --TemplateExporter.extra_template_basedirs="$ROOT/export" \
            --output-dir "$OUT" "$ROOT/$nb"
    else
        PYTHONPATH="$ROOT/export" "$PY" -m nbconvert --to pdf --template labbook \
            --TemplateExporter.extra_template_basedirs="$ROOT/export" --TemplateExporter.exclude_input=True \
            --PDFExporter.preprocessors=print_pages.PrintPages --output-dir "$OUT" "$ROOT/$nb"
    fi
done
