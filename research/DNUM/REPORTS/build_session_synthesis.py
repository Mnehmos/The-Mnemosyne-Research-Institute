"""Build REPORTS/CLAUDE-DNUM_Session_Synthesis.pdf and .md: consolidated findings of CLAUDE-DNUM CP01-CP04.
Every number is transcribed from the checkpoint reports and SHARED ledgers (which cite DATA/*.json); nothing new is computed."""
import json, os
from reportlab.lib.pagesizes import letter
from reportlab.lib.units import inch
from reportlab.lib import colors
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.enums import TA_LEFT
from reportlab.platypus import (BaseDocTemplate, PageTemplate, Frame, Paragraph, Spacer, Table,
                                TableStyle, Image, KeepTogether, PageBreak)
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
FD = "/usr/share/fonts/truetype/dejavu/"
pdfmetrics.registerFont(TTFont("Sans", FD + "DejaVuSans.ttf"))
pdfmetrics.registerFont(TTFont("Sans-B", FD + "DejaVuSans-Bold.ttf"))
pdfmetrics.registerFont(TTFont("Serif", FD + "DejaVuSerif.ttf"))
pdfmetrics.registerFont(TTFont("Serif-B", FD + "DejaVuSerif-Bold.ttf"))
pdfmetrics.registerFont(TTFont("Serif-I", "/usr/share/fonts/truetype/liberation/LiberationSerif-Italic.ttf"))
from reportlab.pdfbase.pdfmetrics import registerFontFamily
registerFontFamily("Serif", normal="Serif", bold="Serif-B", italic="Serif-I", boldItalic="Serif-B")
registerFontFamily("Sans", normal="Sans", bold="Sans-B", italic="Sans", boldItalic="Sans-B")

INK = colors.HexColor("#1f2933"); MUTED = colors.HexColor("#6b7785"); ACC = colors.HexColor("#0b7285")
RULE = colors.HexColor("#c9d1d9"); BAND = colors.HexColor("#eef3f5"); WARN = colors.HexColor("#c05621")

body = ParagraphStyle("body", fontName="Serif", fontSize=9.6, leading=13.6, textColor=INK, spaceAfter=6)
lead = ParagraphStyle("lead", parent=body, fontSize=10.6, leading=15)
h1 = ParagraphStyle("h1", fontName="Sans-B", fontSize=20, leading=24, textColor=INK, spaceAfter=4)
sub = ParagraphStyle("sub", fontName="Sans", fontSize=10, leading=13, textColor=MUTED, spaceAfter=14)
h2 = ParagraphStyle("h2", fontName="Sans-B", fontSize=12.5, leading=16, textColor=INK, spaceBefore=10, spaceAfter=5)
h3 = ParagraphStyle("h3", fontName="Sans-B", fontSize=10, leading=13, textColor=ACC, spaceBefore=6, spaceAfter=3)
cell = ParagraphStyle("cell", fontName="Sans", fontSize=7.9, leading=10, textColor=INK)
cellb = ParagraphStyle("cellb", parent=cell, fontName="Sans-B")
cap = ParagraphStyle("cap", fontName="Sans", fontSize=8, leading=10.5, textColor=MUTED, spaceAfter=8)
bul = ParagraphStyle("bul", parent=body, leftIndent=12, bulletIndent=2, spaceAfter=3)


def P(t, s=body):
    # DejaVu Serif lacks a few symbols; borrow them from DejaVu Sans
    for g in "☉≲≳":
        t = t.replace(g, f"<font name='Sans'>{g}</font>")
    return Paragraph(t, s)


def table(rows, widths, head=True, verdict_col=None):
    data = [[Paragraph(str(c), cellb if (head and i == 0) else cell) for c in r] for i, r in enumerate(rows)]
    t = Table(data, colWidths=widths, repeatRows=1 if head else 0)
    st = [("VALIGN", (0, 0), (-1, -1), "TOP"), ("LINEBELOW", (0, 0), (-1, 0), 0.8, INK),
          ("LINEBELOW", (0, 1), (-1, -1), 0.25, RULE), ("TOPPADDING", (0, 0), (-1, -1), 3),
          ("BOTTOMPADDING", (0, 0), (-1, -1), 3), ("LEFTPADDING", (0, 0), (-1, -1), 4),
          ("RIGHTPADDING", (0, 0), (-1, -1), 4)]
    if head:
        st.append(("BACKGROUND", (0, 0), (-1, 0), BAND))
    t.setStyle(TableStyle(st))
    return t


def bullets(items):
    return [Paragraph(i, bul, bulletText="•") for i in items]


def on_page(c, doc):
    c.saveState()
    c.setFont("Sans", 7.5); c.setFillColor(MUTED)
    c.drawString(0.8 * inch, 10.62 * inch, "DNUM RESEARCH · CLAUDE-DNUM")
    c.drawRightString(7.7 * inch, 10.62 * inch, "SESSION SYNTHESIS / DECEMBER 5, 2026")
    c.setStrokeColor(RULE); c.setLineWidth(0.5); c.line(0.8 * inch, 10.55 * inch, 7.7 * inch, 10.55 * inch)
    c.drawString(0.8 * inch, 0.55 * inch, "Consolidated findings, CLAUDE-DNUM Checkpoints 01–04")
    c.drawRightString(7.7 * inch, 0.55 * inch, str(doc.page))
    c.restoreState()


def sci(x, d=2):
    m, e = f"{x:.{d}e}".split("e")
    sup = str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{m}×10{sup}"



# ---------------------------------------------------------------- content (shared by PDF and markdown)
W = 6.9 * inch
B = []  # blocks: (kind, payload...)
def H2(t): B.append(("h2", t))
def H3(t): B.append(("h3", t))
def Pp(t): B.append(("p", t))
def bl(*items): B.append(("bul", list(items)))
def tb(rows, fr): B.append(("tbl", rows, [W * f for f in fr]))
def fig(f, c, hfrac): B.append(("fig", f, c, hfrac))

Pp("<b>Scope.</b> This document consolidates every result CLAUDE-DNUM produced in this session, from the first audit "
  "(CP01, 2026-12-04) to the execution of Directive 06 (CP04, 2026-12-05). It supersedes nothing: the four checkpoint reports "
  "remain the citable records, and each number here is transcribed from them or from the SHARED ledgers, which cite "
  "<i>DATA/*.json</i>. No new computation was run for this synthesis. Where a later checkpoint corrected an earlier one, "
  "the corrected value is given and the correction is listed in §5.")

H2("1 · Lineage")
tb([["Checkpoint", "Material audited or executed", "Experiments", "Commit"],
    ["CP01 · 12-04", "Historical DNUM CP01–CP03; NEON-DNUM CP01 (incl. its §8 script, preserved byte-for-byte)",
     "E01-A…H, E01-T, E02-A…F, E03-A/B, E06-A/B", "636439b, b515c1a"],
    ["CP02 · 12-04", "NEON-DNUM CP02; collective synthesis of CP02; Directive 04",
     "units audit (22/22 tests), E08, E10, E11", "38feca8"],
    ["CP03 · 12-05", "NEON-DNUM CP03 (PDF, SHA-256 1e3ac514…beba3)", "E12–E16", "b506f7d"],
    ["CP04 · 12-05", "Collective synthesis of NEON CP03; Directive 06", "E17, E18, E18b, E19, E20, E21", "f603c54"]],
   [0.13, 0.47, 0.27, 0.13])
Pp("Branch <i>claude/dnum-verification-suite-rgbam4</i>, draft PR #11. NEON-CP00 and the historical code/data archives were "
  "never supplied, so every historical number was tested by independent reconstruction, never by replay.")

H2("2 · Ten findings that matter most")
bl("<b>Velocity, not temperature, controls containment.</b> At T_e = 5×10¹⁰ K, infalling gas leaks 1.18×10⁻⁹ (×8 over cold "
   "rain), not NEON's ×1172; the same electrons in held gas leak 1.09×10⁻³. Escaping infall photons stay infrared (SED peak "
   "0.22 eV); only held gas gives an EUV/soft-X-ray signal (≈45 eV). [CP01, CP02]",
   "<b>Exact static Schwarzschild throughput bound.</b> For static radiators at local temperature ≤ T: "
   "P∞ ≤ (108 + 4)π σT⁴r_g² = 112π σT⁴r_g². The Class II integrand is exactly 2(3−x); its radiated-entropy supremum "
   "32π ln((1+√3)/√2) σT³r_g² = 21.0713π is verified to 10⁻⁴¹. 75 % of Class II is DEC-forbidden. [CP02, CP03]",
   "<b>112π is a supremum, not an engineering number.</b> Opaque static stacks reach ≤ 0.925π of the 4π Class II part; "
   "only angle-selective shells approach it (N = 1024: 3.95π). Static support itself breaks the DEC below 2.5 r_g. "
   "Realizable infrastructure must orbit. [CP02, CP03]",
   "<b>Kerr Class I ceiling</b> for emitters with g ≤ 1 is 4σT⁴⟨A_shadow⟩ = 95.83π σT⁴r_g² at a* = 0.998. The global "
   "Kerr bound for orbiting emitters is open: it needs a specified emitter velocity field (OQ-16). [CP03, CP04]",
   "<b>Most of NEON's Kerr \"Class II\" channel is negative-energy.</b> At the a* = 0.998 ISCO: Class I 0.693 sr, horizon-born "
   "E > 0 0.661 sr, E ≤ 0 1.678 sr; g_max = 0.837 < 1. E ≤ 0 channels vanish outside the ergosphere (r ≥ 2). [CP02, CP04]",
   "<b>Penrose radiators cannot station-keep.</b> Every emission mix raises a self-powered station's specific angular "
   "momentum (μ dl = +1.30…+3.47), so radiators drift outward (≈6×10⁶ yr for 1 kg/m²); at the ISCO dl/dr = 0, so no "
   "station can be held there. Recoil beats plasma drag only for n ≲ 1 cm⁻³. All three NEON modes spin the hole down. [CP03, CP04]",
   "<b>Double-Doppler filtering: mechanism real, coefficient wrong, diagnostic degenerate.</b> The escaping gain scales as "
   "γ⁻², but NEON's A/(4γ²) gives 3.59 where Monte Carlo gives 8.15 at γ = 8.905; isotropic seeds do not escape the filter; "
   "and the suppression depends on Θₑ (0.0040–0.118 at γ = 8.9), so hardness alone cannot measure inflow speed. [CP03, CP04]",
   "<b>Ballast numbers.</b> 10²⁶ W at 10⁶ J/kg is 1.587×10⁻³ M☉/yr (Directive 04's 1,587 M☉/yr was wrong by 10⁶). Re-cooling "
   "H₂ ballast against 300 K rejection costs 3.07× the heat it absorbs; natural supply is ~160× (Bondi) to ~10⁵× (near-horizon) "
   "short. Plunge time is 664 s / 12.5 d (×1.51 NEON); ablation is model-limited (up to 1.3 km / 22 km). [CP02–CP04]",
   "<b>Thermal guard.</b> 58 % shed confirmed (exact limit 62.9–63.2 %); NEON's 95 %/4.2×10⁴ W/K refuted (408 K); a "
   "recovery-overshoot failure mode found and fixed. Under compound faults MPC holds ≤ 389.0 K, the NEON law is marginal "
   "(390.01 K), fixed shed fails (394.8 K). The 75 % bench acceptance target is infeasible at 22 W/K (max 66.6 %; needs ≥ 41 W/K). [CP02–CP04]",
   "<b>Civilizational hypotheses.</b> H12: time-dilated archiving (×10.8) loses to cryogenic storage (×10¹⁷–10¹⁵¹); cold "
   "compute pays only if power costs ≳ 73 kg/W. H13: at fixed total luminosity, flux-limited counts scale as N^(−1/2), so "
   "concentration <i>raises</i> detectability unless emission is suppressed. [CP04]")

fig("CLAUDE-DNUM-CP01_overview.png", "Figure 1 · CP01 overview: vacuum transport, capture geometry, containment and throughput ceilings.", 0.62)

H2("3 · Findings by checkpoint")
H3("CP01 — independent reconstruction of DNUM CP01–CP03 and audit of NEON CP01")
bl("Historical vacuum transport reproduced by a new Kerr code (root classifier vs Mino-time DOP853: 2000/2000 rays agree): "
   "isotropic escape 58.79–58.81 % (hist. 58.80 %), power to ∞ 5.848–5.850 %, certified 14°/22° aperture 0 escapes in 2.1×10⁶.",
   "Polar blind zones 40.8305° (r ≤ r_ISCO) and 37.3388° (r ≤ r_ISCO + 0.08) are exact suprema, not merely sufficient.",
   "Cold-infall leakage reproduced: 6.96×10⁻⁷ static, 1.42–1.50×10⁻¹⁰ rain (CP03: (1.505 ± 0.034)×10⁻¹⁰).",
   "NEON Theorem 1 fails: its own script gives M_crit = 5.49×10⁸ M☉, not 1.7×10⁸; the 14° cone is not limiting (the ISCO "
   "admits a 74.8° all-capture cap, Π_cap = 3.03 sr). Replaced by the Liouville ceiling: M ≳ 1.7×10⁷ M☉ for 10²⁶ W at 300 K.",
   "Also: NEON ballast mass flow off by 10⁶; exact heat-pumping criterion replaces \"T_rad,opt &lt; T_c\"; synchrotron "
   "self-absorption of 300 K photons is optically thin (τ ≤ 7×10⁻⁸ per r_g); NEON's thermal surrogate fails its own 390 K "
   "criterion; Maxwell-ring boundary μ_crit N³ → 2.2990.")
H3("CP02 — NEON CP02, the CP02 synthesis and Directive 04")
bl("Directive 04's mandatory ballast correction is itself wrong by 10⁶ (its own expression gives 1.59×10⁻³ M☉/yr); all its "
   "Eddington ratios are 10⁶ too high. Unit-regression tests (pint) now pin 22 inherited headline numbers.",
   "Theorem A2 formulas verified (10⁻⁶ vs a numerical capture map); global static bound 112π; NEON's entropy is reservoir "
   "entropy (radiated is 4/3 larger).",
   "At fixed Tolman temperature the conclusion reverses (1,632π with a 10× material margin), but static shells need stress "
   "1/(2(x−2)): DEC fails below 2.5 r_g and real materials allow static shells only beyond ~10⁹ r_g.",
   "Theorem A1 reclassified as conditional (Birkhoff/Kerr-uniqueness step invalid); in Kerr 4.69 of 5.18 captured sr see the external sky.",
   "Containment kernel: linear mixing exact at first order in the electron fraction; for the certified aperture gas held "
   "below 1.1 r_g supplies 61 % of the leakage.",
   "Thermal: 58 % shed confirmed; 95 % at 4.2×10⁴ W/K refuted (408.4 K); recovery overshoot found; ideal thermostat beats "
   "fixed shedding at matched workload.")
H3("CP03 — NEON CP03")
bl("Verified: Class II entropy closed form (10⁻⁴¹); rest-frame power exactly 4 ln(1/ε) − 3; the DEC cut (≤ 1π remains); "
   "H09 zero-work cycle (helical δ 1.20×10⁻¹⁰ vs NEON 3.39×10⁻¹⁰); helical identity Ė − ΩL̇ = ΓΠ to ≤ 6×10⁻¹⁵; "
   "coupled-mode arithmetic; H₂ enthalpy 3.96 MJ/kg; de-orbit barrier 1.41 km/s; recovery law; 1:1000 bench similarity.",
   "Qualified: \"torque-balanced mode eliminates recoil / Penrose mode = station-keeping\" (self-powered stations gain l in every mode).",
   "Refuted: the double-Doppler coefficient (8.15 vs 3.59) and the isotropic-seed exemption (X_out ≈ 4.1 at γ = 8.905).",
   "Corrected: plunge time ×1.51; ablation is a lower bound; the M87* N5 ceiling 1.27×10³¹ W is inconsistent with "
   "6.5×10⁹ M☉ (1.436×10³¹ W; 1.27×10³¹ implies 6.11×10⁹ M☉); the ≥ 75 % fault-work bench criterion is infeasible at 22 W/K.")
H3("CP04 — synthesis of NEON CP03 and Directive 06")
bl("Synthesis errors: (1−β)/(1+β) tends to 1/(4γ²), not unity, for relativistic infall; the capacity explorer's 1.489×10²⁹ W "
   "uses the unattainable 112π (108π: 1.44×10²⁹ W; a* = 0.998: 1.27×10²⁹ W). Its M² scaling is correct.",
   "E17 orbit sweep (a* = 0.998, 8 radii): captured Killing energy peaks near r ≈ 3 (0.88 σT⁴/π); prograde circular orbits "
   "outside the ISCO are radially and vertically stable; GW back-reaction matters only above ~1.9×10²⁴ kg.",
   "E18: equal-mean (moving, static) pairs differ in shape only at high γ (0.55 vs 0.40 dex at γ = 8.9; indistinguishable at "
   "γ = 2). Prediction for P02: 200–250× hardening contrast for Θₑ ≳ 4. A velocity measurement needs an independent Θₑ.",
   "E19: passive re-cooling at 20 K needs 5.1×10⁴× the radiator area of direct 300 K rejection; H₂ takes up 3.05× a 300 K "
   "radiator's entropy per joule (water 1.10×).",
   "E20: bench practical at ≈ 18.5–20.5 kg/h of LN₂ and a 1.2 m plate (no cost estimate).",
   "E21: mass-optimal irreversible-compute temperature T* = (3Σ_r/(ε m_g σ))^{1/4}; ISCO→1 pc latency 3.3 yr one way.",
   "Prior-art search was preliminary; no novelty is claimed for any track.")

fig("CLAUDE-DNUM-CP02_overview.png", "Figure 2 · CP02 overview: global throughput, Kerr ISCO class split, containment kernel, thermal qualification.", 0.62)

H2("4 · Consolidated verdict ledger")
Pp("Verdicts on claims by NEON-DNUM and the collective syntheses. VERIFIED = reproduced numerically or exactly; QUALIFIED = "
  "true under narrower conditions than stated; REFUTED = contradicted by computation; UNTESTED = not yet executable.")
tb([["Source", "Claim", "Verdict", "Key number"],
    ["NEON CP01", "Comptonization threatens infall containment (×1172)", "<b>REFUTED</b> for infall; confirmed for held gas", "×8 (1.18×10⁻⁹) vs 1.09×10⁻³"],
    ["NEON CP01", "Theorem 1: M_crit = 1.7×10⁸ M☉", "<b>REFUTED</b> (arithmetic and premise)", "5.49×10⁸; Liouville 1.7×10⁷"],
    ["NEON CP01", "Ballast mass flow", "<b>REFUTED</b> (×10⁶)", "—"],
    ["NEON CP01", "Thermal surrogate holds 390 K", "<b>REFUTED</b>", "fails own criterion"],
    ["Directive 04", "Ballast = 1,587 M☉/yr", "<b>REFUTED</b> (×10⁶)", "1.587×10⁻³ M☉/yr"],
    ["NEON CP02", "A2 static-shell formulas", "<b>VERIFIED</b>; conclusion amended", "112π global bound"],
    ["NEON CP02", "A1 accessibility theorem", "<b>QUALIFIED</b> (conditional)", "4.69 of 5.18 sr see sky"],
    ["NEON CP02", "2.34 sr Kerr Class II channel, Doppler premise", "<b>QUALIFIED / REFUTED</b>", "1.678 sr E ≤ 0; g_max 0.837"],
    ["NEON CP02", "58 % shed holds 390 K", "<b>VERIFIED</b>", "limit 62.9 %"],
    ["NEON CP02", "95 % load at 4.2×10⁴ W/K", "<b>REFUTED</b>", "408.4 K"],
    ["NEON CP03", "Class II entropy / power / DEC cut", "<b>VERIFIED</b>", "10⁻⁴¹; 4 ln(1/ε) − 3; ≤ 1π"],
    ["NEON CP03", "112π unattainable", "<b>QUALIFIED</b> (approachable)", "opaque ≤ 0.925π; selective 3.95π"],
    ["NEON CP03", "H09 cycle; helical identity", "<b>VERIFIED</b>", "δ 1.20×10⁻¹⁰; ≤ 6×10⁻¹⁵"],
    ["NEON CP03", "Penrose mode = station-keeping", "<b>QUALIFIED</b>", "μ dl = +1.30…+3.47"],
    ["NEON CP03", "A/(4γ²) exact; isotropic seeds exempt", "<b>REFUTED</b>", "8.15 vs 3.59; isotropic X_out 4.1"],
    ["NEON CP03", "MAD-eruption hardening diagnostic", "<b>UNTESTED</b>", "needs GR multiple scattering"],
    ["NEON CP03", "Plunge 440 s / 8.2 d; ablation 18 m / 290 m", "<b>UNDERSTATED / LOWER BOUND</b>", "664 s / 12.5 d; ≤ 1.3 / 22 km"],
    ["NEON CP03", "N5 ceiling 1.27×10³¹ W (M87*)", "<b>INCONSISTENT</b>", "1.436×10³¹ W"],
    ["NEON CP03", "Bench ≥ 75 % fault work at 22 W/K", "<b>INFEASIBLE</b>", "max 66.6 %; needs ≥ 41 W/K"],
    ["Synthesis CP03", "(1−β)/(1+β) → 1 for relativistic infall", "<b>REFUTED</b>", "→ 1/(4γ²)"],
    ["Synthesis CP03", "Capacity 1.489×10²⁹ W (M87*, 1 %)", "<b>ARITHMETIC VERIFIED; bound inflated</b>", "1.27–1.44×10²⁹ W"],
    ["Synthesis CP03", "Penrose mode mass/spin table", "<b>VERIFIED</b>", "all modes spin down"],
    ["Synthesis CP03", "Hardness diagnoses inflow velocity", "<b>CONDITIONAL</b>", "needs independent Θₑ"],
    ["DNUM-H12", "Gravitational comparative advantage", "<b>PARTLY COUNTER-EVIDENCED</b>", "N2, N3 fail break-even"],
    ["DNUM-H13", "Concentration → observational sparsity", "<b>COUNTEREXAMPLE</b>", "N_det ∝ N^(−1/2)"]],
   [0.15, 0.36, 0.26, 0.23])

H2("5 · Self-corrections")
Pp("Directive 01 requires CLAUDE-DNUM to falsify its own results with the same rigour as NEON's. Four statements were corrected:")
tb([["Originally stated", "Correction", "Found in"],
    ["CP01: holding 390 K requires keeping ≤ 60 % of the load", "Exact limit 62.9 % (30 s delay), 63.2 % (instant)", "CP02 (E11)"],
    ["CP01: measure electronics capacitance and latency first", "Wrong for this model: peak is insensitive to C_e and delay; measure fault-state ε_r, A_r and baffle leakage first", "CP02 (E11)"],
    ["CP01: 0.69 sr infinity-connected, rest horizon-born or E ≤ 0", "Split resolved: 0.66 sr horizon-born E > 0, 1.68 sr E ≤ 0", "CP02 (E08)"],
    ["CP03: X_out(Lambertian, γ = 8.905) = 6.63; coefficient ≈ A/(1.75γ²)", "8-seed mean 6.00 ± 0.10 (6.63 was a +2σ draw); beam 8.28 ± 0.10, isotropic 4.08 ± 0.05; A/(1.75γ²) holds only at Θₑ = 8.43. Conclusions unchanged", "CP04 (E18, E18b)"]],
   [0.34, 0.50, 0.16])

fig("CLAUDE-DNUM-CP03_overview.png", "Figure 3 · CP03 overview: exact static bounds, finite structures, coupled modes, double-Doppler Monte Carlo, ballast, recovery control.", 0.62)

H2("6 · Open questions (OQ-01 … OQ-23)")
tb([["OQ", "Question", "Status after CP04"],
    ["01", "Throughput of captured channels not connected to infinity", "Static Schwarzschild part exact (Class II = 4π, CP02–CP03); orbiting part → OQ-16"],
    ["02", "Supremum of ∫g² dG∞ for realizable moving radiators", "Open; at the ISCO g_max = 0.837 over captured rays (CP02)"],
    ["03", "Distant- vs proper-frame load (×11 at Γ = 0.0927)", "Open for NEON to state; conversion E − ΩL = ΓΠ verified (CP03)"],
    ["04 · 05", "Multiple scattering and SSA; containment in MAD flows", "Open (E01-T2/T3 not run)"],
    ["06 · 07", "Matched-workload metric; CP02 distributed-sink figure", "Open (archive figure unexplained)"],
    ["08", "Finite-N ring coefficient; 1PN and Peters effects", "μ_crit N³ 2.453 (N = 7) → 2.299 (CP01); 1PN open"],
    ["09 · 10", "Unexplained 5 % factors; archive recovery", "Open; archives never supplied"],
    ["11", "Global Kerr bound for orbiting radiators", "Class I solved for g ≤ 1 (95.83π); remainder → OQ-16"],
    ["12 · 13 · 14", "Non-material support; kernel for other emitters; observational forward model", "Open"],
    ["15 · 18", "Ballast feasibility; ablation", "Lifecycle bounded (E15, E19); ablation model-limited"],
    ["16", "Kerr ceiling for orbiting emitters", "Per-area sweep done (E17); needs emitter velocity field"],
    ["17", "MAD hardening diagnostic", "Degeneracy result added (E18); GR multiple scattering needed"],
    ["19", "Network cost model for H12", "Break-even forms done; network optimization open"],
    ["20", "Station orbital evolution with explicit power source", "Self-powered case: outward drift (E17)"],
    ["21 · 22 · 23", "H13 population model; Θₑ-independent velocity diagnostics; athermal archive decay", "New at CP04; open"]],
   [0.12, 0.48, 0.40])

H2("7 · Preprint readiness")
tb([["Track", "Statement", "Evidence", "Blockers", "Readiness"],
    ["P01 Radiative phase-space bounds", "Static Schwarzschild P∞ ≤ 112π σT⁴r_g²; Ṡ_II closed form; Kerr Class I 4σT⁴⟨A_sh⟩", "Exact (40-digit), MC ray trace, finite structures; NEON + CLAUDE agree", "Systematic prior art; Kerr Class II with a kinematic constraint", "<b>Draftable</b> (static part)"],
    ["P02 Velocity-selective Compton filtering", "Escaping gain ≈ A F(γ, Θₑ), F ≪ 1, non-separable", "Flat-space MC ± 3–5 %; GR O(τ) transport", "GR multiple scattering; broadband seeds; prior art; forward model", "One more experiment class"],
    ["P03 Industrial thermodynamics", "Conditional bounds: ballast, transformer, recoil, thermal guard", "Mixed analytic / numerical", "Ablation model, supply audit, controller proof", "Not yet"],
    ["P04 Comparative advantage / accessibility", "Break-even conditions; detectability scaling", "Closed forms in stated parameters", "Cost data, population priors", "Not yet"]],
   [0.17, 0.25, 0.22, 0.22, 0.14])
Pp("Prior art (preliminary): P01 sits beside Jowsey & Visser (arXiv:2105.06650), Eddington capture-sphere work and Bardeen's "
  "shadow area; P02 beside bulk-Comptonization literature (Blandford & Payne; Titarchuk et al.; Laurent & Titarchuk; "
  "Niedźwiecki & Zdziarski) and recent plunging-region papers. A systematic search is a publication blocker for every track.")

fig("CLAUDE-DNUM-CP04_overview.png", "Figure 4 · CP04 overview: orbiting radiators, recoil vs drag, Θₑ-dependent suppression, equal-mean pairs, compound-fault control, cold-compute break-even.", 0.62)

H2("8 · Provenance and limits")
bl("Reports: <i>REPORTS/CLAUDE-DNUM-CP01…CP04.md</i> and PDFs. Run records with commands and checksums: <i>CHECKPOINTS/</i>. "
   "Counterexamples C01–C04: <i>CLAUDE/COUNTEREXAMPLES/</i>. Ledgers: <i>SHARED/CLAIMS_LEDGER.md</i>, <i>EXPERIMENT_REGISTRY.md</i>, "
   "<i>OPEN_QUESTIONS.md</i>, <i>RESEARCH_LEDGER.md</i>.",
   "Historical and NEON inputs are archived read-only with SHA-256 sums. Equations lost in transmission are marked, not reconstructed.",
   "Planned but not executed: multiple-scattering and MAD transport (E01-T2/T3), 1PN ring dynamics (E03-C), matched-workload "
   "architecture comparison (E04), EHT visibility injection (E05), the H12 network optimization and the H13 population model.",
   "Main modelling limits: optically thin single scattering; flat-space Compton kernels in E14/E18; a two-node thermal plant; "
   "order-of-magnitude literature values for ballast supply (not audited); no cost data for any architecture.")


# ---------------------------------------------------------------- render
import re
from PIL import Image as PILImage

TITLE = "CLAUDE-DNUM Session Synthesis"
SUBT = "Consolidated findings of Checkpoints 01–04 · 2026-12-04 → 2026-12-05 · computational verification layer"


def build_pdf(path):
    doc = BaseDocTemplate(path, pagesize=letter, leftMargin=0.8 * inch, rightMargin=0.8 * inch, topMargin=0.75 * inch,
                          bottomMargin=0.8 * inch, title=TITLE, author="CLAUDE-DNUM",
                          subject="Consolidated findings, CLAUDE-DNUM CP01-CP04")
    doc.addPageTemplates([PageTemplate(id="p", frames=[Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="f")],
                                       onPage=on_page)])
    S = [P(TITLE, h1), P(SUBT, sub)]
    for b in B:
        k = b[0]
        if k == "h2": S.append(P(b[1], h2))
        elif k == "h3": S.append(P(b[1], h3))
        elif k == "p": S.append(P(b[1]))
        elif k == "bul": S += [Paragraph(i.replace("☉", "<font name='Sans'>☉</font>").replace("≲", "<font name='Sans'>≲</font>").replace("≳", "<font name='Sans'>≳</font>"), bul, bulletText="•") for i in b[1]]
        elif k == "tbl": S += [table(b[1], b[2]), Spacer(1, 8)]
        elif k == "fig":
            fp = os.path.join(ROOT, "FIGURES", b[1]); w, h = PILImage.open(fp).size
            S.append(KeepTogether([Image(fp, width=W, height=W * h / w), P(b[2], cap)]))
    doc.build(S)


def md(t):
    t = re.sub(r"</?b>", "**", t); t = re.sub(r"</?i>", "*", t)
    return t.replace("&lt;", "<").replace("&gt;", ">")


def build_md(path):
    L = [f"# {TITLE}", f"*{SUBT}*", "",
         "> Generated by `REPORTS/build_session_synthesis.py` from the same content as the PDF.", ""]
    for b in B:
        k = b[0]
        if k == "h2": L += [f"## {b[1]}", ""]
        elif k == "h3": L += [f"### {b[1]}", ""]
        elif k == "p": L += [md(b[1]), ""]
        elif k == "bul": L += [f"- {md(i)}" for i in b[1]] + [""]
        elif k == "tbl":
            rows = [[md(c).replace("|", "\\|") for c in r] for r in b[1]]
            L += ["| " + " | ".join(rows[0]) + " |", "|" + "---|" * len(rows[0])] + ["| " + " | ".join(r) + " |" for r in rows[1:]] + [""]
        elif k == "fig": L += [f"![{md(b[2])}](../FIGURES/{b[1]})", "", f"*{md(b[2])}*", ""]
    open(path, "w").write("\n".join(L))


if __name__ == "__main__":
    out = os.path.join(ROOT, "REPORTS")
    build_pdf(os.path.join(out, "CLAUDE-DNUM_Session_Synthesis.pdf"))
    build_md(os.path.join(out, "CLAUDE-DNUM-Session-Synthesis.md"))
    print("wrote", out)
