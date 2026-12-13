# Reproduce CP121
Use Python 3 with NumPy, SciPy, Matplotlib. From the extracted folder:
    sha256sum -c SHA256SUMS
    OPENBLAS_NUM_THREADS=1 python spectral.py > spectral.recheck.json
    OPENBLAS_NUM_THREADS=1 python fock.py > fock.recheck.json
    OPENBLAS_NUM_THREADS=1 python clock.py > clock.recheck.json
    MPLCONFIGDIR=/tmp/ernest-mpl OPENBLAS_NUM_THREADS=1 python plot.py
Compare against the retained JSONs; the Fock matrices use projected mode subsets, not a thermodynamic simulation and not a substitute for the proof. make_pdf.sh rebuilds the already rendered PDF with Pandoc, XeLaTeX, DejaVu Serif and Latin Modern Math.
