# Reproduce CP120
Use Python 3 with NumPy, SciPy, MPMath, Matplotlib. From the extracted directory:
    sha256sum -c SHA256SUMS
    OPENBLAS_NUM_THREADS=1 python frozen.py > frozen.recheck.json
    OPENBLAS_NUM_THREADS=1 python dynamics.py > dynamics.recheck.json
    MPLCONFIGDIR=/tmp/ernest-mpl OPENBLAS_NUM_THREADS=1 python plot.py
Compare with frozen.json and dynamics.json to precision appropriate to each computation. The plot reads frozen.json. Run make_pdf.sh only if rebuilding the already rendered PDF, using local Pandoc, XeLaTeX, DejaVu Serif and Latin Modern Math. The continuum derivation is in README.md.
