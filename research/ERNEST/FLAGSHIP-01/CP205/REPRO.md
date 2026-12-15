# Reproduction
Run with Python, NumPy and SciPy:
    python3 certificate.py | cmp - certificate.json
    OPENBLAS_NUM_THREADS=1 python3 verify.py > check.json
    cmp check.json results_cp205.json
Exact replay was checked on the stated environment; last bits can vary across builds. The finite numerical boxes are checks, not assumptions of the analytical bounds. The PDF source is README.md; the provided build script uses Pandoc/XeLaTeX and the local font-cache setup. No input observations or external data are needed.
