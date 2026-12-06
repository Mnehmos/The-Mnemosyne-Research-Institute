"""Build REPORTS/CLAUDE-DNUM_Checkpoint_15.pdf and CLAUDE-DNUM-CP15.md. Headline numbers are read from DATA/E74–E80 JSON."""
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
h2 = ParagraphStyle("h2", fontName="Sans-B", fontSize=12.5, leading=16, textColor=INK, spaceBefore=10, spaceAfter=5, keepWithNext=1)
h3 = ParagraphStyle("h3", fontName="Sans-B", fontSize=10, leading=13, textColor=ACC, spaceBefore=6, spaceAfter=3)
cell = ParagraphStyle("cell", fontName="Sans", fontSize=7.9, leading=10, textColor=INK)
cellb = ParagraphStyle("cellb", parent=cell, fontName="Sans-B")
cap = ParagraphStyle("cap", fontName="Sans", fontSize=8, leading=10.5, textColor=MUTED, spaceAfter=8)
bul = ParagraphStyle("bul", parent=body, leftIndent=12, bulletIndent=2, spaceAfter=3)


def P(t, s=body):
    # DejaVu Serif lacks a few symbols; borrow them from DejaVu Sans
    for g in "☉≲≳★ℓ":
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
    c.drawRightString(7.7 * inch, 10.62 * inch, "CHECKPOINT 15 / DECEMBER 5, 2026")
    c.setStrokeColor(RULE); c.setLineWidth(0.5); c.line(0.8 * inch, 10.55 * inch, 7.7 * inch, 10.55 * inch)
    c.drawString(0.8 * inch, 0.55 * inch, "Directive 20: resource bounds, renewable gravitational energy, integrated architecture")
    c.drawRightString(7.7 * inch, 0.55 * inch, str(doc.page))
    c.restoreState()


def sci(x, d=2):
    m, e = f"{x:.{d}e}".split("e")
    sup = str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{m}×10{sup}"

# ---------------------------------------------------------------- content
e74, e75, e76, e77 = D("E74_dec_mass_redshift.json"), D("E75_spin_equilibrium_audit.json"), D("E76_thermal_audit_and_full_band.json"), D("E77_computation_thermodynamics.json")
e78, e79, e80 = D("E78_heat_transport_modes.json"), D("E79_lens_link_propagation.json"), D("E80_shear_inheritance.json")
W = 6.9 * inch
B = []
def H2(t): B.append(("h2", t))
def Pp(t): B.append(("p", t))
def bl(*i): B.append(("bul", list(i)))
def tb(rows, fr): B.append(("tbl", rows, [W * f for f in fr]))
def fig(f, c): B.append(("fig", f, c, 0.95))
def g(x, d=2):
    if abs(x) >= 1e3 or (x != 0 and abs(x) < 1e-2): return sci(x, d - 1)
    return f"{x:.0f}" if abs(x) >= 100 else f"{x:.{d}g}"

TF = e74["A_tension_family"]; CB = e74["C_pr_nonneg_bound_test"]; PS = e74["D_periodic_search"]
SA = e75["A_synthesis_check"]; E70d = e75["B_E70_diagnosis"]; ETA = e75["C_eta_of_a"]; BC = e75["D_best_cycle_grid"]; A998 = e75["A_constant_spin"]["a=0.998"]
FB = e76["B_full_band"]; BE = e78["break_even"]; FX = e79["A_finite_distance_exact"]; WO = e79["B_wave_optics"]; DL = e79["C_delays"]
t1 = lambda w: TF[f"w={w}|S=1.0"]

Pp("<b>Inputs.</b> The DNUM collective synthesis of CP14 and Directive 20, archived in "
   "<i>NEON/DIRECTIVES/DNUM-Collective-Synthesis-CP14_and_Directive-20.md</i>. <b>Executed:</b> seven experiments (E74–E80), "
   "18 new regression tests (all 113 pass), the C15 audit, one erratum (CL-110-ERR) and a split of OQ-70. <b>Source caveat:</b> "
   "arXiv and ADS still return HTTP 000. Literature statements come from web-search snippets, not from reading the papers. "
   "The Addendum D export named in the synthesis was <b>not received</b>: the paste held only the link text. Full audit: "
   "<i>CLAUDE/COUNTEREXAMPLES/C15_synthesis_CP14_audit.md</i>.")
fig("CLAUDE-DNUM-CP15_overview.png",
    "Figure 1. (a) E74: DEC configurations with radial tension against the E67 p_r = 0 sharp bound. (b) E75: spin-equilibrium "
    "efficiency for continuous constant-a* operation (lines) and the best closed finite cycles (stars); crosses mark E70's "
    "withdrawn values. (c) E76: detection distance against radiator temperature with and without near-IR/optical surveys. "
    "(d) E79: exact Schwarzschild antipodal-node magnification relative to the thin-lens formula.")

H2("1 · Synthesis audit")
tb([["Synthesis statement", "Verdict", "Result"],
    ["M_min ∝ D^½ under the DEC (emerging conjecture)", "Refuted for full DEC; supported for p_r ≥ 0",
     f"With radial tension, D grows without bound at 2M/R_c ≈ {t1(-0.99)['twoM_over_Rc']:.1f}: ln D = {t1(-0.99)['lnD']:.0f} (w = −0.99), "
     f"{t1(-0.995)['lnD']:.0f} (w = −0.995). For p_r ≥ 0, α ≥ ⅓ is proved and the numerical optimum is ½."],
    ["Estimator 1.139×10²⁷ kg (C = 0.8, D = 10)", "Confirmed, class-limited", "Correct for p_r = 0 continua; ×0.802 with a DEC surface layer; no minimum with tension."],
    ["E70's 97 % / 65 % balance J, not a*", "Upheld → CL-110-ERR",
     f"The hole gained {E70d['rev']['dM_hole']:.3f} (reversible) and {E70d['bz']['dM_hole']:.2f} (BZ-like) per unit extracted, so a* fell. Not closed cycles."],
    ["0.320994 / 0.592118 / 0.337114 at a* = 0.998", "Confirmed",
     f"{SA['accretion']:.6f} / {SA['rev']:.6f} / {SA['bz']:.6f} (differences ≤ {max(SA['abs_diff'].values()):.0e})."],
    ["Finite cycles not excluded", "Confirmed; better",
     f"Best closed cycles: {BC['rev']['eta']:.3f} (reversible) and {BC['isco']['eta']:.3f} (disk-coupled), against continuous maxima {ETA['rev']['eta_max']:.3f} and {ETA['isco']['eta_max']:.3f}."],
    ["Capture coefficients; 5.386×10²⁴ W example", "Confirmed", "Historical audit: only E61/E62 misused 27π (already corrected)."],
    ["Concealment ×12,000 for 4.4×; refrigeration qualification", "Confirmed; superseded",
     "With near-IR/optical limits, ~28 K is the global minimum and the gain at fixed power is ×10.8 in distance (E76)."],
    ["Alignment ≠ gain", "Confirmed; quantified", "Strong field lowers gain to ×0.68 (5 r_s) and ×0.85 (10 r_s) of the thin-lens value."]],
   [0.28, 0.2, 0.52])

H2("2 · The DEC mass–redshift question (item 1; E74)")
Pp("<b>Exact reformulation.</b> Let s = ln(r/R_c), x = 2m/r, u = 8πr²ρ, P = 8πr²p_r and Q = 8πr²p_t outside an empty cavity. The static "
   "Einstein equations are dx/ds = u − x, rΦ′ = (x+P)/[2(1−x)] and Q = ½dP/ds + (u+P)(x+P)/[4(1−x)]. Because "
   "d[−½ln(1−x)]/ds = (u−x)/[2(1−x)] and x = 0 at both ends, <b>ln D = ∫(u+P)/[2(1−x)] ds</b> exactly. The integrand is non-negative "
   "whenever p_r ≥ −ρ, so boundary layers can only add redshift. The DEC is u ≥ |P| and u ≥ |Q|. Density may jump; p_r is continuous.")
bl("<b>Stationary envelopes.</b> With x and w = p_r/ρ constant, the redshift rate per e-fold of mass is h = (1+w)x/[2(1−x)], and the "
   "tangential stress is p_t/ρ = (1+w)h/2. The DEC therefore gives h ≤ 2/(1+w), i.e. α ≥ (1+w)/2. That is ½ at w = 0 and → 0 as w → −1.",
   "<b>Counterexample to the full-DEC conjecture.</b> Explicit configurations: cavity → dense entry layer (P driven to ≈ −u) → "
   "self-similar envelope with w < 0 → ramp → tail with P = −u and u ∝ r⁻¹·⁹ → vacuum. Every control stays 0.1 % inside the DEC. "
   "DEC is checked pointwise from the TOV relation and <b>independently from the Einstein tensor</b> of the reconstructed metric "
   "(sympy G^μ_ν, finite differences; ρ and p_r agree to ≤ 2×10⁻⁸).",
   "<b>p_r ≥ 0 bound.</b> Q ≤ u gives (u+P)/[2(1−x)] ≤ (2u − P′)/x. Integrating by parts, with P ≤ u: "
   "<b>ln D_out ≤ 3 ln(M/m₁) + P₁/x₁ − ½ln(1−x₁)</b> for everything outside any radius r₁. This is a rigorous α ≥ ⅓. "
   f"Tested on {CB['n']} random DEC profiles: {CB['violations']} violations; none exceeds even the 2 ln(M/m₁) form.",
   f"<b>p_r ≥ 0 optimum.</b> Smooth periodic profiles (4 Fourier modes in x and P, constraints on 15,000 points): all "
   f"{len(PS['pr_nonneg'])} runs converge to the stationary envelope x = 0.8, P = 0, at rate {PS['best_rate_pr_nonneg']:.6f} (α = ½). "
   f"Control: the same optimiser with tension allowed reaches {PS['with_tension_control'][0]['rate']:.2f} (x capped at 0.99).")
tb([["w = p_r/ρ", "envelope C", "S (e-folds)", "2M/R_c", "ln D", "E67 p_r = 0 mass for the same D (2M/R_c)"]] +
   [[f"{w}", f"{t1(w)['C']:.6f}", "1", f"{t1(w)['twoM_over_Rc']:.2f}", f"{t1(w)['lnD']:.1f}",
     g(t1(w)['E67_pr0_C08_twoM_for_same_D']) if t1(w)['E67_pr0_C08_twoM_for_same_D'] else "—"] for w in [0.0, -0.5, -0.8, -0.9, -0.95, -0.99, -0.995]],
   [0.14, 0.15, 0.13, 0.13, 0.12, 0.33])
bl("<b>Reading.</b> The E59/E67 bound holds for p_r = 0 (proved) and, conjecturally, for p_r ≥ 0. With radial tension, matter "
   "near 2m/r → 1 is almost weightless (ρ + p_r ≈ 0, as in gravastars), so the redshift integral is unbounded at bounded mass. "
   "<b>OQ-70 is split:</b> (a) p_r ≥ 0: ⅓ ≤ α ≤ ½ remains to be closed (OQ-78); (b) full DEC: answered, there is no bound.",
   "<b>Stability (item 2).</b> Along the tension envelope dp_r/dρ = w < 0, so a barotropic fluid would be locally unstable. Elastic "
   "matter is not excluded. OQ-77 asks whether stability (0 ≤ dp_r/dρ ≤ 1, or full relativistic elasticity) restores a law. "
   "The global ℓ ≥ 2 problem (OQ-71) is still not computed.",
   "<b>Literature tension.</b> Andréasson (48/49-type bounds) and Karageorgis–Stalker assume p ≥ 0 (search snippets), which is "
   "consistent with CL-114. A snippet attributes to arXiv:2411.14018 a DEC compactness limit for anisotropic stars. E74 reaches "
   "2m/r = 0.99999. That paper must be read (OQ-79). The novelty of CL-114 is unconfirmed and probably low (gravastar physics).")

H2("3 · Spin-equilibrium audit and renewable extraction (items 3–4; E75)")
Pp("Units G = c = M = 1. ISCO accretion of rest mass dm adds dM = E dm and dJ = L dm. Extraction removes dM = −dε and "
   "dJ = −dε/Ω_F. Constant a* requires dJ = 2a*M dM, giving the synthesis's ε = (L − 2a*E)/(1/Ω_F − 2a*) and η = 1 − E + ε. "
   "First law: κdA/8π = dM − Ω_H dJ = ε(Ω_H/Ω_F − 1) ≥ 0 for Ω_F ≤ Ω_H.")
tb([["Mode (a* = 0.998)", "continuous η", "max continuous η (at a*)", "best closed cycle η (a₁ → 0.998 → a₁)", "E70 (withdrawn)"],
    ["accretion only", f"{A998['accretion_eff']:.4f}", "—", "—", "—"],
    ["Ω_F = Ω_H (reversible)", f"{A998['eta_rev']:.4f}", f"{ETA['rev']['eta_max']:.4f} ({ETA['rev']['a_at_max']:.3f})", f"{BC['rev']['eta']:.4f} (a₁ = {BC['rev']['a1']:.2f})", f"{E70d['rev']['E70_efficiency']:.3f}"],
    ["Ω_F = Ω_ISCO (disk-coupled; valid a* > 0.359)", f"{A998['eta_isco']:.4f}", f"{ETA['isco']['eta_max']:.4f}", f"{BC['isco']['eta']:.4f} (a₁ = {BC['isco']['a1']:.2f})", "—"],
    ["Ω_F = Ω_H/2 (BZ-like)", f"{A998['eta_bz']:.4f}", f"{ETA['bz']['eta_max']:.4f}", "≤ continuous", f"{E70d['bz']['E70_efficiency']:.3f}"]],
   [0.3, 0.13, 0.17, 0.25, 0.15])
bl("<b>Diagnosis.</b> E70 restored J per unit extracted but let M grow, so a* fell by "
   f"{abs(E70d['rev']['da_star_per_unit_extracted']):.3f} (reversible) and {abs(E70d['bz']['da_star_per_unit_extracted']):.2f} (BZ) per unit extracted. "
   "Its 0.97 and 0.65 are not cycle efficiencies (CL-110-ERR).",
   "<b>Closed cycles.</b> Each closed cycle restores a* to 10⁻⁷, conserves energy (1 + m_acc = M_final + L_rad + E_ext) to 10⁻¹², keeps horizon area "
   "non-decreasing and keeps Ω_F ≤ Ω_H. The hole grows every cycle (irreducible-mass growth), which is the true sustainability cost. Finite "
   "cycles beat continuous operation by +0.026 (reversible) and +0.019 (disk-coupled).",
   "<b>Prior art.</b> Li & Paczyński 2000 (alternating accretion and magnetic spin-down, up to ~43 %) matches our disk-coupled cycle "
   "(0.436) in magnitude. Their model is unread, so the match is suggestive only. Renewable extraction is <b>not new</b>. "
   "Thorne's photon capture (a_eq = 0.998) and MHD equilibrium j ~ 0.9 (Gammie, Shapiro & McKinney) are not modelled (OQ-80).",
   "<b>Ceiling.</b> For any process returning a*, η = 1 − ΔM_hole/m. The area theorem alone allows η → 1 (reversible capture). The 0.63 "
   "is a property of ISCO thin-disk accretion plus field extraction, not of thermodynamics.")

H2("4 · Thermal capture consolidation and full-band observability (items 6, 8; E76)")
bl("<b>Historical audit.</b> E02, E13, E15, E22, E33, E38, E69, E70 and P01 use 108π, Kerr ⟨A_shadow⟩ or 95.83π consistently, with T measured at "
   "infinity and Killing-time power. E28 uses 112π as an upper bound (local emitter T; 3.7 % above 108π). Only E61/E62 misused 27π, already "
   "corrected by CL-100-ERR. Not computed: angular-momentum flux of captured isotropic radiation, ± Killing channels, plasma (OQ-81).",
   f"<b>Near-IR/optical added</b> (2MASS J/Ks, WISE W1–W3, Gaia G; limits recalled). For 10²⁶ W, the E63-band global minimum at 3000 K "
   f"({FB['P=1e+26|E63 MIR+FIR+submm']['d_3000K_pc']:.0f} pc) was an artefact. With full coverage a 3000 K radiator is seen to "
   f"{FB['P=1e+26|+NIR+optical (Gaia G)']['d_3000K_pc']:.0f} pc, and the global minimum is {FB['P=1e+26|+NIR+optical (Gaia G)']['T_global']:.0f} K at "
   f"{FB['P=1e+26|+NIR+optical (Gaia G)']['d_global_pc']:.0f} pc. A 300 K radiator is now visible to {FB['P=1e+26|+NIR+optical (Gaia G)']['d_300K_pc']:.0f} pc (WISE W3), "
   "so cold radiators gain ×10.8 in concealment distance at fixed power rather than ×4.4. Synthetic: no extinction, confusion or "
   "stellar contamination; UV, X-ray, radio and GW channels are not modelled.")

H2("5 · Computational thermodynamics (item 7; E77)")
A7 = e77["A_wall_cost"]
bl(f"<b>Floor.</b> Barrier-limited reliable bits (E ∝ T) never gain from refrigeration (gain {A7['Tr=300|f=0.3|L1_barrier']['gain']:.2f}).",
   f"<b>Hardware laws.</b> Cooling pays when energy per op falls faster than T: CMOS-like ∝ T² gives ×{A7['Tr=300|f=0.3|L2_cmos']['gain']:.0f} "
   f"(T_r = 300 K, 30 % of Carnot); a 4 K superconducting step gives ×{A7['Tr=300|f=0.3|L3_superconducting_4K']['gain']:.0f}. Both gains shrink to "
   f"×{A7['Tr=30|f=0.3|L2_cmos']['gain']:.1f} and ×{A7['Tr=30|f=0.3|L3_superconducting_4K']['gain']:.2f} when the rejection site is already at 30 K. "
   "Resistive-loss reduction alone does not pay after refrigeration. These laws are illustrative scalings, not device data.",
   "<b>Redshift.</b> Logic at redshift D costs E_loc/D per op at infinity and runs D times slower. The cost per bit at infinity is "
   "k(T_r/D)ln 2: the potential relabels the cold reservoir and does not create one.",
   "<b>Functional benefits not costed:</b> coherence (enabling), Arrhenius lifetime (capital, not energy), reversible computing (removes the floor).")

H2("6 · Heat transport and networks (item 5; E78)")
bl(f"<b>Break-even against a 300 K radiator</b> ({BE['radiator_300K_kg_per_W']*1e3:.2f} g/W at 1 kg/m²): material carriers at 1 MJ/kg pay only if the "
   f"round trip is under {BE['carrier_1MJkg_max_round_trip_s']/60:.0f} min. Heat pipes at 100 MW/m² pay below {BE['heat_pipe_1e8_max_length_m']:.0f} m; "
   f"copper at ΔT = 100 K below {BE['copper_100K_max_length_m']:.2f} m. Radiative beams never pay: the emitting area is itself the radiator (étendue).",
   "<b>Consequence for networks.</b> Over AU scales only work transport competes, so heat is generated where the work is consumed. "
   "This confirms the E70 framing with transport limits made explicit. Integrated multi-node optimisation (stellar, accreting and "
   "rotational producers; computing, habitation and maintenance) remains to be set up as a linear program over these ledgers.")

H2("7 · Communication: from alignment to gain (item 9; E79)")
tb([["Antipodal nodes at", "exact b_E/M", "weak-field b_E/M", "gain ratio at y = 0.1", "gain ratio at y = 1"]] +
   [[f"{v['r_over_rs']:g} r_s", f"{v['b_E_exact']:.3f}", f"{v['b_E_weak']:.3f}", f"{v['rows']['y=0.1']['ratio']:.3f}", f"{v['rows']['y=1.0']['ratio']:.3f}"] for v in FX.values()],
   [0.2, 0.18, 0.2, 0.21, 0.21])
bl("Exact Schwarzschild null geodesics with source and receiver at finite radius. At 10 r_s (E72's case) gain is ×0.85 of the thin-lens "
   "value, so gain ≥ 10 windows shorten by about 15 %. At 5 r_s the factor is ×0.68.",
   f"<b>Wave optics.</b> On-axis |F|² = πw/(1−e^−πw) is verified against ₁F₁ to 10⁻⁹. At 1 μm the cap is {WO['optical_1um|10 Msun']['max_on_axis_gain']:.1e} (10 M⊙). "
   "Real sources cap gain at √(1+4/y_s²) (200 for y_s = 0.01).",
   f"<b>Bandwidth.</b> Image delays are {DL['10 Msun|y=0.1']['delay_s']*1e3:.2f}–{DL['10 Msun|y=1.0']['delay_s']*1e3:.2f} ms (10 M⊙) and "
   f"{DL['4e6 Msun|y=0.1']['delay_s']:.0f}–{DL['4e6 Msun|y=1.0']['delay_s']:.0f} s (4×10⁶ M⊙). Coherent links see fringes every 1/Δt. "
   "Plasma deflection scales as (ω_p/ω)²: negligible optically, dominant at GHz in accretion flows.",
   "<b>Not yet:</b> moving nodes (retardation, Doppler), SNR and pointing budgets, lifecycle cost, matched-array comparison in the strong field (OQ-82).")

H2("8 · Cosmology: can geometry be inherited? (item 10; E80)")
Pp(f"In Bianchi I, shear σ² ∝ a⁻⁶ exactly, so Ω_σ ∝ a⁻² in the radiation era and ∝ a⁻³ in the matter era. If a child universe emerges "
   f"with Ω_σ = 1 at bounce temperature T_b, then today σ/H ≈ {e80['A_no_inflation']['Tb=1.2e+19 GeV']['sigma_over_H_today']:.0e} for a Planck-scale bounce. That is "
   f"far below the recalled CMB limit (~5×10⁻¹¹), even without inflation. Detectable homogeneous inheritance requires T_b ≲ "
   f"{e80['A_T_bounce_detectable_below_GeV']*1e3:.2f} MeV, below BBN. Inheritance, if observable, must work through perturbations "
   "(Agullo, Olmedo & Sreenath 2020; snippet: a bounce in all effective solutions, then isotropisation). The nested-universe "
   "hypothesis stays distinct from any of its realisations. Consistent anisotropic LQC dynamics, mass inflation and the "
   "interior state (OQ-74) were not computed this checkpoint.")

H2("9 · Resource relations (item 11, exploratory)")
tb([["Trade-off", "Governing bound (DNUM result)", "Matter-class or model dependence found"],
    ["mass–time", "ln D = ∫(u+P)/[2(1−x)] ds; α = ½ (p_r ≥ 0, numerical), E67 sharp (p_r = 0)", "no bound with radial tension (CL-114): the law is a matter-class property"],
    ["energy–entropy", "area theorem; η = 1 − ΔM_hole/m for closed spin cycles", "0.63 is an accretion-mode limit, not thermodynamic"],
    ["compactness–stability", "DEC x ≤ 4/5 (p_r = 0); Andréasson-type for p ≥ 0", "tension evades compactness limits; stability decides (OQ-77)"],
    ["computation–temperature", "k T_r ln 2 per erased bit", "hardware scaling decides whether cooling helps"],
    ["information–causality", "lens gain ≤ πw; finite-source and strong-field reductions", "geometry-specific"],
    ["concealment–material", "radiator mass ∝ T⁻⁴ against band-limited surveys", "survey coverage decides the optimum"]],
   [0.18, 0.44, 0.38])
Pp("A common pattern: every DNUM 'law' is an extremum over a <b>declared matter or model class</b>. Widening the class (tension, cycles, "
   "full survey bands) moved the extremum in three of the six rows this checkpoint. A universal resource theorem therefore has to be "
   "stated relative to a class, plus a stability or realisability condition. That is a structural lesson, not yet a theorem.")

H2("10 · Literature, Addendum D and publication roadmap (item 12)")
bl("<b>Recovered (snippets only):</b> Li & Paczyński 2000; Gammie, Shapiro & McKinney 2004; Andréasson 2008 and Karageorgis–Stalker "
   "(both assume p ≥ 0); arXiv:2411.14018 and 2608.10991 (ultracompact anisotropic stars and gravastars); Ashtekar & Wilson-Ewing 2009; "
   "Agullo et al. 2020. Full texts are blocked (MSR items 31–33).",
   "<b>Addendum D:</b> not received; please paste its Markdown content or commit the file (MSR item 30).",
   "<b>Mass–redshift manuscript:</b> premature. A paper needs a sharp p_r ≥ 0 proof or a stability-restricted class, plus the compactness and "
   "gravastar literature read. What is defensible now is a note on how the mass–redshift law depends on matter class. P01 is unchanged and consistent.")

H2("11 · Classification, blocked items and next steps")
tb([["Result", "Class"],
    ["Constant-spin formula; E70 diagnosis; capture audit; Landauer floor", "reproduced / verified"],
    ["No DEC mass–redshift bound with tension (CL-114)", "verified construction; novelty unconfirmed (likely known)"],
    ["p_r ≥ 0: α ≥ ⅓ (proved), α = ½ (numerical)", "theorem + conjecture"],
    ["Closed spin cycles 0.632 / 0.436", "idealised; prior art Li & Paczyński"],
    ["Full-band concealment; computation laws; transport break-even", "model-dependent / illustrative"],
    ["Exact strong-field lens gain; shear inheritance", "verified (static) / exploratory"]],
   [0.68, 0.32])
bl("<b>Blocked:</b> paper texts (HTTP 000), Addendum D (not received), WORK datasets, verified survey limits.",
   "<b>Next:</b> sharp p_r ≥ 0 exponent (OQ-78); stability-restricted law (OQ-77, OQ-71); read 2411.14018 (OQ-79); spin cycles with "
   "photon capture and MAD torques (OQ-80); moving-node links (OQ-82); network linear program.",
   "<b>No submission without explicit authorisation.</b>")
# ---------------------------------------------------------------- render
import re
from PIL import Image as PILImage

TITLE = "CLAUDE-DNUM Checkpoint 15"
SUBT = "Directive 20: fundamental resource bounds, renewable gravitational energy and integrated physical architecture · December 5, 2026 · CLAUDE-DNUM computational verification layer"


def build_pdf(path):
    doc = BaseDocTemplate(path, pagesize=letter, leftMargin=0.8 * inch, rightMargin=0.8 * inch, topMargin=0.75 * inch,
                          bottomMargin=0.8 * inch, title=TITLE, author="CLAUDE-DNUM",
                          subject="CLAUDE-DNUM CP15")
    doc.addPageTemplates([PageTemplate(id="p", frames=[Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="f")],
                                       onPage=on_page)])
    S = [P(TITLE, h1), P(SUBT, sub)]
    for b in B:
        k = b[0]
        if k == "h2": S.append(P(b[1], h2))
        elif k == "h3": S.append(P(b[1], h3))
        elif k == "p": S.append(P(b[1]))
        elif k == "bul": S += [Paragraph(re.sub("([☉≲≳★ℓ])", r"<font name='Sans'>\1</font>", i), bul, bulletText="•") for i in b[1]]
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
         "> Generated by `REPORTS/build_cp15_pdf.py` from the same content as the PDF.", ""]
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
    build_pdf(os.path.join(out, "CLAUDE-DNUM_Checkpoint_15.pdf"))
    build_md(os.path.join(out, "CLAUDE-DNUM-CP15.md"))
    print("wrote", out)
