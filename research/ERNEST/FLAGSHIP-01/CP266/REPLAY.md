# CP266 replay
Python 3 with NumPy and SciPy. Keep OpenBLAS single-threaded for repeatability. This folder contains two previously verified, exact upstream checkpoints reconstructed from their Git object IDs (see sources.json). In a Git-only checkout run python3 fetch.py to retrieve them; in the private ZIP they are already included and the same command verifies all 56 originals offline. Keep original241 and original261 adjacent to run.py.

Run:
    export OPENBLAS_NUM_THREADS=1
    python3 fetch.py
    python3 exact.py
    python3 verify.py
    python3 run.py weak
    python3 run.py compact
    python3 verify.py

The new runs overwrite weak.json and compact.json. Save initial reference copies in a separate folder first, and use python3 verify.py <reference-folder> to compare. CSV files are central-label samples every fourth saved step; the JSON gates use all samples and labels. Positive samples are not certified continuous enclosures. The near-margin reconstruction is independent of CP261, using distinct source profiles and a different method-of-lines solver. The exact deadline is not conditional on the simulation; its use to test these particular runs is conditional on pointwise bounds inferred only from sampled data. No general reversal or formation claim.
