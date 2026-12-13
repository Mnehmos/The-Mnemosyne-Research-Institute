# CP111 commands
Use Python 3, NumPy and SciPy. OPENBLAS_NUM_THREADS=1 recommended.
1. python evolve.py --fast (optional quick check)
2. python evolve.py (96 homogeneous runs, 4 matched tolerance/step controls and prepared bounce)
3. python initial.py (24 constrained initial-pressure slices, two refined mass integrations and characteristic tests)
4. python range_check.py (one-sign-change Yukawa calculation and three additional fully constraint-matched slices)
5. bash build.sh (Pandoc, XeLaTeX, DejaVu Serif)
Raw results: check.json, initial.json, range.json. The main cutoffs are D_J=50, F=.10 and |H_E|=16 in m=1 units, plus an ample safety time limit. None of the 96 tracked runs reached the F cutoff. A crossing of the algebraic screen F_star=0 is a diagnostic, not a termination or a simulated crossing of F=0. The spherical cases are initial data only. The archived logs record successful runs. The reference index a is not evolved in the spherical initialization benchmark.
