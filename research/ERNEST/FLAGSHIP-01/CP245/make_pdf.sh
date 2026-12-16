#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
cache="${CP245_TEX_CACHE:-$PWD/.tex-cache}"
mkdir -p "$cache"/{var,config,home,xdg}
export TEXMFVAR="$cache/var" TEXMFCONFIG="$cache/config" TEXMFHOME="$cache/home" XDG_CACHE_HOME="$cache/xdg"
export TEXINPUTS="/usr/share/texmf/tex//:/usr/share/texlive/texmf-dist/tex//:"
export OPENTYPEFONTS="/usr/share/texmf/fonts/opentype//:/usr/share/texlive/texmf-dist/fonts/opentype//:"
export TFMFONTS="/usr/share/texmf/fonts/tfm//:/usr/share/texlive/texmf-dist/fonts/tfm//:"
export TEXFONTMAPS="/usr/share/texmf/fonts/map//:/usr/share/texlive/texmf-dist/fonts/map//:"
pandoc -f markdown+tex_math_single_backslash README.md --pdf-engine=xelatex --pdf-engine-opt=-no-shell-escape \
  -H ernest_preamble.tex -V geometry:margin=.46in -V documentclass=extarticle -V fontsize=8pt \
  -V mainfont='DejaVu Serif' -V mathfont='Latin Modern Math' -V colorlinks=true -o 'Ernest Flagship 01 - CP245.pdf'
