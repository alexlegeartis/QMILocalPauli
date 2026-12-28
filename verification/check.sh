#!/bin/sh
set -eu
cd "$(dirname "$0")"

verbose=0
case "$#:${1-}" in
  0:) ;;
  1:--verbose) verbose=1 ;;
  *) printf 'Usage: sh %s [--verbose]\n' "$0" >&2; exit 2 ;;
esac
python3 -B -c '
import sys
if not __debug__:
    sys.exit("Enable Python assertions (unset PYTHONOPTIMIZE) to run the checks.")
import sympy, mpmath
print("Python", sys.version.split()[0], "SymPy", sympy.__version__, "mpmath", mpmath.__version__)
'

run_check() {
  file=$1
  location=$2
  if ! result=$(python3 -B "$file.py"); then
    printf '%s\nFAIL  %-11s %s\n' "$result" "$file.py" "$location" >&2
    exit 1
  fi
  if [ "$verbose" -eq 1 ]; then
    printf '\n--- %s ---\n%s\n' "$file" "$result"
  fi
  printf 'PASS  %-11s %s\n' "$file.py" "$location"
}

run_check blocks 'Theorems 2 and 3, (A.13)'
run_check lower  '(B.1), Lemmas 6-8, Section F.3'
run_check guide  'Lemma 12, (D.12), Section F.2'
run_check pairs  'Lemma 13, (D.13)'
run_check rates  'Lemma 15, (D.17), (D.18), Sections E.3, F.1 and F.3'
