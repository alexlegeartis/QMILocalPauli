#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p build
export SOURCE_DATE_EPOCH="${SOURCE_DATE_EPOCH:-1798416000}"
run_tex() {
  (cd src && pdflatex -no-shell-escape -halt-on-error -file-line-error -interaction=nonstopmode -output-directory=../build article.tex) > "build/$1.log" || { tail -35 "build/$1.log"; exit 1; }
}
run_tex first
(cd build && BIBINPUTS=../src: bibtex article)
run_tex second
run_tex third
run_tex final
if grep -E 'undefined|multiply defined|Rerun to get|Overfull' build/final.log; then
  echo "Check the typesetting warnings above." >&2
  exit 1
fi
python3 -B src/flatten.py
cp build/article.pdf QMI-Local-Pauli.pdf
grep 'Output written' build/final.log
