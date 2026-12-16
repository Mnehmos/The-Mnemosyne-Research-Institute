#!/bin/bash
set -eu
cd "$(dirname "$0")"
root="$(cd ../../pdfs && pwd)"
export TEXMFVAR="${TEXMFVAR:-$root/texvar}" TEXMFCONFIG="${TEXMFCONFIG:-$root/texconf}" TEXMFHOME="${TEXMFHOME:-$root/texhome}" XDG_CACHE_HOME="${XDG_CACHE_HOME:-$root/cache}"
export TEXINPUTS="${TEXINPUTS:-/usr/share/texmf/tex//:/usr/share/texlive/texmf-dist/tex//:}"
export OPENTYPEFONTS="/usr/share/texmf/fonts/opentype//:/usr/share/texlive/texmf-dist/fonts/opentype//:/usr/share/fonts//:"
export TFMFONTS="/usr/share/texmf/fonts/tfm//:/usr/share/texlive/texmf-dist/fonts/tfm//:"
export TEXFONTMAPS="/usr/share/texlive/texmf-dist/fonts/map//:"
export XDG_CACHE_HOME="$root/cache"
pandoc -f markdown+tex_math_single_backslash README.md --pdf-engine=xelatex --pdf-engine-opt=-no-shell-escape -H ernest_preamble.tex -V geometry:margin=.46in -V documentclass=extarticle -V fontsize=8pt -V mainfont='DejaVu Serif' -V mathfont="Latin Modern Math" -V colorlinks=true -o 'CP243 - Both null slopes and frequency spread.pdf'
