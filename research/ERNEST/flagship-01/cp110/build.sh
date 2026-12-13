#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
pandoc -f markdown+tex_math_single_backslash README.md --pdf-engine=xelatex --pdf-engine-opt=-no-shell-escape -H ernest_preamble.tex -V geometry:margin=.6in -V fontsize=10pt -V mainfont='DejaVu Serif' -V colorlinks=true -o 'Ernest Flagship 01 - CP110.pdf'
