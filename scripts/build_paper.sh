#!/usr/bin/env bash
# Run from any directory. Figures and TeX sources remain under paper/.
set -euo pipefail
cd "$(dirname "$0")/.."
export SOURCE_DATE_EPOCH=1797638400 FORCE_SOURCE_DATE=1 TZ=UTC
python3 scripts/make_all_figures.py
(
 cd paper/oup
 for name in CompacTile Supplement; do
   pass() { pdflatex -halt-on-error -file-line-error -interaction=nonstopmode "$name.tex" >"$name.stdout" || { tail -40 "$name.stdout"; exit 1; }; }
   pass
   bibtex "$name"
   pass
   pass
   grep 'Output written' "$name.log"
   if grep -E 'undefined references|undefined citations|Citation .* undefined|multiply defined' "$name.log"; then exit 1; fi
   rm -f "$name.stdout"
 done
)
python3 scripts/verify_tables.py
