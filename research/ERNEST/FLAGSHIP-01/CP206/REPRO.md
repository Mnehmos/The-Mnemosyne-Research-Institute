Run with Python, NumPy, and SciPy:
    python3 certificate.py | cmp - certificate.json
    OPENBLAS_NUM_THREADS=1 python3 verify.py >check.json
    cmp check.json results_cp206.json
Exact float bits can vary with library builds. Finite matrices only audit the split, relative phases, and refinement. The proof is in README.md and references the earlier derivations by exact checkpoint commit.
