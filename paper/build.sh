#!/bin/sh
# Build five-term.pdf with pdflatex (two passes for cross-references).
set -e
cd "$(dirname "$0")"
pdflatex -interaction=nonstopmode -halt-on-error five-term.tex
pdflatex -interaction=nonstopmode -halt-on-error five-term.tex
