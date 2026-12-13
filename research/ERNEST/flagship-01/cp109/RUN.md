# CP109 commands
Use Python 3 with NumPy and SciPy from this directory. Set OPENBLAS_NUM_THREADS=1.
1. `python prep_audit.py`
2. Run `CP109_OUTPUT=flux_ python evolve.py --set compact18`, and repeat with `compact30`, `sensitivity`, and `GR`.
3. `CP109_FLUX=0 CP109_KO=.55 python evolve.py --set compact30` for the direct-gradient comparison.
4. `python curved.py` and `python curved_audit.py`.
5. `python frame_match.py` and `python frame_match.py --flat`.
6. `python audit.py` writes the aggregate audit and CSV.
7. To rebuild the PDF use Bash, Pandoc, XeLaTeX and the DejaVu Serif font: `bash make_pdf.sh`.
The private archive retains all accepted raw output and two rejected-run subdirectories. The first rejected run omitted the B0 density factor; the second uses no dissipation with the corrected factor and develops a nonconvergent central instability. Those datasets are not used in the quantitative claims.
