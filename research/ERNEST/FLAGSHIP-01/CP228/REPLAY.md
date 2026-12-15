# Reproduce the calculations

Run with Python 3, SymPy 1.14.0 and mpmath 1.3.0. In the private ZIP, run python verify.py and compare the generated results.json with the retained original. For the repository download, decompress results.json.gz first, or run:

    gzip -dc results.json.gz > expected.json
    python verify.py
    cmp expected.json results.json

The JSON contains high-precision algebra/initial-data diagnostics: no time integration or observational data. The two analytic counterexamples are scoped to hypotheses H2 and H3 in PREREG.md, not to a published theorem. The source equations, exact field model and constraint/characteristic assumptions are in README.md. PDF source uses Pandoc and XeLaTeX; the original PDF is inside the private ZIP.
