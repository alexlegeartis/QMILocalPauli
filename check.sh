#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B -c 'import sys, sympy, mpmath; print("Python", sys.version.split()[0], "SymPy",sympy.__version__, "mpmath",mpmath.__version__); assert __debug__'
for name in blocks lower guide pairs rates; do
  printf '\n--- %s ---\n' "$name"
  python3 -B "checks/$name.py"
done
echo "All finite certificates passed."
