#!/bin/sh
# Build the book: pdflatex + bibtex.
set -e
cd "$(dirname "$0")"
pdflatex -interaction=nonstopmode main >/dev/null || true
bibtex main >/dev/null || true
makeindex -q main.idx >/dev/null 2>&1 || true
pdflatex -interaction=nonstopmode main >/dev/null || true
pdflatex -interaction=nonstopmode main >/dev/null || true
grep -E "^!|undefined|Overfull" main.log || true
pdfinfo main.pdf | grep -E "Pages|Page size"
