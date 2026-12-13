# Reproduce CP122
Use Python 3 with NumPy, SciPy, MPMath and Matplotlib. In the extracted directory:
    sha256sum -c SHA256SUMS
    OPENBLAS_NUM_THREADS=1 python fock.py > fock.recheck.json
    OPENBLAS_NUM_THREADS=1 python dynamics.py > dynamics.recheck.full.json
    python compact.py dynamics.recheck.full.json > dynamics.recheck.json
    python check_pressure.py > pressure.recheck.json
    MPLCONFIGDIR=/tmp/ernest-mpl OPENBLAS_NUM_THREADS=1 python plot.py
Compare the fresh JSON against the saved check outputs. The plot uses dynamics.full.json, the undownsampled included trajectory; replace this copy if desired with your own regenerated equivalent. The public repository keeps lightweight decimated data, reproducible using the same script. The plotted curves are a model comparator, not a propagation of an inhomogeneous stellar stress. make_pdf.sh can rebuild the already rendered report if Pandoc, XeLaTeX and listed fonts are available.
