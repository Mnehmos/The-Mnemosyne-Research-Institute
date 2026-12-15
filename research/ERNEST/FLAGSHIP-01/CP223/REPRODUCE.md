# CP223 reproduction
Run bash replay.sh with Python, NumPy and SciPy. Everything needed to
reproduce the numeric endpoints is included; no downloads or measured
stellar inputs. The script checks archive hashes and reproduces results.json
in an independent temporary directory. Library versions are recorded
in ENVIRONMENT.txt. The report supplies the exact finite-time proof;
endpoint.py computes the radial basis term only. Render the PDF
with make_pdf.sh when Pandoc/XeLaTeX and the named fonts are available.
