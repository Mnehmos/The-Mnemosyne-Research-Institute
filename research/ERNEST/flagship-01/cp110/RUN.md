# CP110 reproducibility
Python 3, NumPy and SciPy. Set OPENBLAS_NUM_THREADS=1. The comparison length is the Jordan stellar surface radius at the common checkpoint. Run coupled.py with the following --start, --h, --tag combinations:

    0 .0021 b0
    1 .0035 b1
    2 .0035 b2
    4 .0035 b4
    8 .0042 b8
    2 .0035 bz2 --seed empty
    4 .0035 bg4 --kind gr
    4 .0018 q4
    8 .0025 q8

For example: python coupled.py --start 4 --h .0018 --tag q4
Then run python audit.py to regenerate summary.csv and audit.json; python render_report.py builds README.md from body.md. Build the PDF with Pandoc + XeLaTeX through build.sh. Check SHA256SUMS supplied with the private bundle. The raw JSON records field/constraint diagnostics and optical integrals, not spatial snapshots of all evolved fields. The previous fixed-choice floor used unscaled B_J, which changed the meaning of the threshold with the start radius; those records are marked rejected. The initialization parser issue was a tooling error, and did not enter any run. Trapping times are interpolated in time; the first sampled sphere radius is grid-dependent.

Lower-floor sensitivity requests (floor .048; check the report for complete outcomes):

    python coupled.py --start 4 --h .0022 --tag qdeep4 --floor .048
    python coupled.py --start 4 --h .0014 --tag qdeep4fine --floor .048
    python coupled.py --start 8 --h .0030 --tag qdeep8 --floor .048
    python coupled.py --start 16 --h .005 --tag q16 --floor .048

Common-floor runs use .105. The last diagnostic records the location of the thinnest shell and terminal null margins. Some early baseline JSON outputs predate that additional diagnostic but use identical evolution and safety checks.
