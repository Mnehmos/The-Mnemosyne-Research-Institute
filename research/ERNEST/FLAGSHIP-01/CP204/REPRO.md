# Reproduction
Python 3 with NumPy/SciPy. Run:
    
    python3 certificate.py > check.json
    cmp check.json certificate.json
    OPENBLAS_NUM_THREADS=1 python3 verify.py > check-gates.json
    cmp check-gates.json results.json

Different library builds can vary in final floating-point bits. The driver contains explicit test tolerances. The analytic result does not assume those tolerances or inspect a finite matrix for universal positivity. The \(\delta=k^{-2/3}\) cases explicitly marked outside proof are pointwise symbol scans only. The report source is README.md. Use Pandoc and XeLaTeX with DejaVu Serif and Latin Modern Math; make_pdf.sh uses a locally prepared font cache. No data download is required.
