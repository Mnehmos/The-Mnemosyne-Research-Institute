# CP119 reproduction
Use Python 3 with NumPy, SciPy, MPmath, Matplotlib; set OPENBLAS_NUM_THREADS=1 for small matrix runs. Commands from the package directory:
    python kernel.py > channels.recheck.json
    python verify.py > result.recheck.json
    python crosscheck.py > crosscheck.recheck.json
    python frozen.py > frozen.recheck.json
    python plot.py
Compare to the extant JSON files with standard floating-point tolerances. The provenance of the sign and finite-time proof is in README.md; the code alone is intentionally not presented as proof of continuum completeness. The main JSON retains stress-test cases not used as weak-EFT evidence. The PDF can be rebuilt with Pandoc, XeLaTeX, DejaVu Serif and Latin Modern Math from the report Markdown; make_pdf.sh supports writable local TeX caches via environment options. The packaged PDF is already rendered.
