#!/usr/bin/env bash
set -eu
h="$PWD/tmp/pdfs"
export TEXMFVAR="$h/texvar" TEXMFCONFIG="$h/texconf" TEXMFHOME="$h/texhome" XDG_CACHE_HOME="$h/cache"
export TEXMF="{$TEXMFVAR,$TEXMFCONFIG,/usr/share/texlive/texmf-dist,/usr/share/texmf}"
f="output/delivery/Ernest Flagship 01 - CP075.pdf"
pandoc -f markdown+tex_math_single_backslash tmp/flagship/cp075/README.md --pdf-engine=xelatex --pdf-engine-opt=-no-shell-escape -H tmp/pdfs/ernest_preamble.tex -V geometry:margin=.72in -V fontsize=10pt -V mainfont='DejaVu Serif' -V colorlinks=true -o "$f"
pdfinfo "$f" | grep -E 'Pages|File size'
sha256sum "$f"
pdftoppm -scale-to 1000 -png "$f" /tmp/cp075-checked
