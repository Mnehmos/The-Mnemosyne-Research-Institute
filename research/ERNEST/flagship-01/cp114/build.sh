#!/bin/bash
set -eu
cd "$(dirname "$0")"
pandoc -f markdown+tex_math_single_backslash README.md --pdf-engine=xelatex --pdf-engine-opt=-no-shell-escape -H ernest_preamble.tex -V geometry:margin=.56in -V documentclass=extarticle -V fontsize=9pt -V mainfont='DejaVu Serif' -V colorlinks=true -o 'Ernest Flagship 01 - CP114.pdf'
