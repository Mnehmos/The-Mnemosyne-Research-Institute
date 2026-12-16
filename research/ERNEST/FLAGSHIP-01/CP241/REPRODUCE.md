Run from the extracted directory using Python 3.12, NumPy 2.3.5 and SciPy 1.17.0:
1. sha256sum -c SHA256SUMS
2. Check each vendored CP237 source with git hash-object against SOURCES.tsv. Source ref 6ea1904f93a3729431efe37330c6192f5b1e5e94.
3. OPENBLAS_NUM_THREADS=1 python check.py
4. sha256sum -c SHA256SUMS again for the exact result.json comparison.
The separate plot.py requires Matplotlib. The coordinate and time-domain choices are in PREREG.md. Do not extend the result to ordinary stellar initial data or a certified continuum tube.
