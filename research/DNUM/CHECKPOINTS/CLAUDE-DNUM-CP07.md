# CLAUDE-DNUM CP07 — execution record (2026-12-05)

## Commands (from research/DNUM)
    python3 CLAUDE/EXPERIMENTS/E29_environmental_contrast.py   # ~1 min
    python3 CLAUDE/EXPERIMENTS/E30_energy_acquisition.py
    python3 REPORTS/build_cp07_pdf.py
    cd PREPRINTS/P01 && pandoc P01_v0.2.md -s --mathml --css p01.css --embed-resources --resource-path=. -o P01_v0.2.html
    node <playwright script: page.pdf, Letter, 0.75/0.8 in margins> P01_v0.2.html P01_v0.2.pdf

## Incidents
- E29: the first source-dilution formula omitted the factor 4 (F = 4 CF W σT⁴), and modelled the Sgr A* submm component as
  a 10¹¹ K diluted blackbody, which overstates mid-IR brightness. Both were corrected before any result was used: the
  submm component's spectral shape is now a diluted 8.5 K blackbody peaking at 5×10¹¹ Hz.
- P01 PDF: pandoc's math parser rejects \rm, so it was replaced by \mathrm. A reference line beginning with "024031." was
  parsed as a list item; the line break was moved.
- The publication-readiness matrix first said "12 of 15" references were checked online. The correct count is 7, plus
  1 confirmed by arXiv only; fixed before commit.

## SHA-256
    25d591aa695e9a0ee221d590bda2c3e4239de3df39f774e87f59d65e122e3394  DATA/E29_environmental_contrast.json
    a63c02727aa509a9ecc7e3e279c89b5fd772cf1e91182281f7a3bbbcac4963cf  DATA/E30_energy_acquisition.json
    53c19a8feb6dbabd5ea34134793451e55d05d6e9c9ce31f6afb245860b1a454a  FIGURES/CLAUDE-DNUM-CP07_environment.png
    1694f62d9ed971b17891e91811cbd57fcd168e588ac93e943c7350ea4635a21c  REPORTS/CLAUDE-DNUM_Checkpoint_07.pdf
    9da4ea58f22f6291ac2d5bcf68f43cf69bbd564dd0e8f3667a59fdf67d9eea38  PREPRINTS/P01/P01_v0.2.md
    831600ba8b2c7533c47eb5e885d9505fa09cf7425058dd397e27ddf2d5f4069c  PREPRINTS/P01/P01_v0.2.pdf
