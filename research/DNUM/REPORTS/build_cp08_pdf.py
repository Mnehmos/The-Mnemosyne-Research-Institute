"""Build REPORTS/CLAUDE-DNUM_Checkpoint_08.pdf and CLAUDE-DNUM-CP08.md. Headline numbers are read from DATA/E31–E34 JSON."""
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
    for g in "☉≲≳★":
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
    c.drawRightString(7.7 * inch, 10.62 * inch, "CHECKPOINT 08 / DECEMBER 5, 2026")
    c.setStrokeColor(RULE); c.setLineWidth(0.5); c.line(0.8 * inch, 10.55 * inch, 7.7 * inch, 10.55 * inch)
    c.drawString(0.8 * inch, 0.55 * inch, "Directive 14: relativistic computing screens, synthetic holes, Fermi concealment ceiling, orbiting radiators")
    c.drawRightString(7.7 * inch, 0.55 * inch, str(doc.page))
    c.restoreState()


def sci(x, d=2):
    m, e = f"{x:.{d}e}".split("e")
    sup = str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{m}×10{sup}"



# ---------------------------------------------------------------- content
e31, e32, e33, e34 = (D("E31_rce_clock_domains.json"), D("E32_synthetic_bh_feasibility.json"),
                      D("E33_fermi_concealment.json"), D("E34_orbiting_radiators_nested.json"))
W = 6.9 * inch
B = []
def H2(t): B.append(("h2", t))
def H3(t): B.append(("h3", t))
def Pp(t): B.append(("p", t))
def bl(*i): B.append(("bul", list(i)))
def tb(rows, fr): B.append(("tbl", rows, [W * f for f in fr]))
def fig(f, c): B.append(("fig", f, c, 0.62))

R = e31["A_routes"]; K = e31["A_kerr_isco"]; mx = e31["A_max_D"]
Bb = e31["B_breakeven"]; sim = e31["D_simulation"]; Ep = e31["E_preservation"]
thr = e31["D_direct_design_threshold_D (lam0 h_c = 0.05, lam0 trt = 0.2)"]
A1 = e32["Arch1_clock_domain"]; A3 = e32["Arch3_energy"]; PM = e32["positioning_M_min_kg"]
CA = e33["A_ceiling"]; SB = e33["B_sensitivity"]; WC = e33["B_worst_case_all_concealed_at_one_SMBH"]; CS = e33["C_silence"]
OR = e34["A_radiators"]; NB = e34["B_nested"]

Pp("<b>Inputs.</b> DNUM Universal Research Directive 14, with Addendum A (the original gravitational-infrastructure "
   "programme) and Addendum B (foundational questions). All three are assigned to NEON and archived in "
   "<i>NEON/DIRECTIVES/</i>. This checkpoint is CLAUDE-DNUM's computational-verification share; it does not stand in for NEON. "
   "<b>Executed:</b> a prior-art matrix (<i>SHARED/PRIOR_ART_RCE.md</i>), a 25-entry open-question inventory "
   "(<i>SHARED/OPEN_QUESTION_INVENTORY.md</i>) and four experiments:"
   "<br/>• E31: relativistic computational engineering (RCE) screens."
   "<br/>• E32: synthetic black-hole feasibility."
   "<br/>• E33: the Fermi population model with a concealment ceiling."
   "<br/>• E34: orbiting radiators and delivery in nested networks."
   "<br/>Every number is read from <i>DATA/E31–E34</i>. Population and environment parameters are labelled assumptions. "
   "Class key: AN analytic (new derivation or standard physics recomputed) · CV computational finding · NR negative result · "
   "PA prior art · SP speculative · CS conditionally supported.")

H2("1 · Verdicts")
tb([["Question", "Verdict", "Class", "Key number"],
    ["Does a far (fast-clock) coprocessor accelerate a slow-clock client?",
     "<b>Only relative to the client's own clock.</b> Never beats an ideally suspended local client", "AN, NR",
     "client speed-up D/(1 + t_rt/t_job) ≤ D (same as suspension)"],
    ["Is any region's clock faster than one far away?", "<b>No</b> (static, strong energy condition)", "AN",
     "the lapse is subharmonic, so N ≤ 1"],
    ["Largest clock ratio D without continuous power", "<b>D ≤ 2.24 for a static shell; D ≈ 10.8 on a Kerr ISCO</b>", "AN",
     f"static shell (DEC) {mx['self_supported_static_shell (DEC r>=2.5)']:.2f}; Schwarzschild ISCO "
     f"{mx['stable_Schwarzschild_orbit (ISCO)']:.2f}; Kerr ISCO, a = 0.998: {mx['stable_Kerr_ISCO_a0.998 (Thorne limit)']:.1f} "
     f"(releases {-K['0.998']['energy_cost_mc2']:.3f} mc²)"],
    ["Direct remote control across clock domains", "<b>Fails</b> beyond λ(D·h_c + τ) ≈ 0.9; autonomous control survives", "CV",
     f"design-unstable from D = {thr:.1f} (test case); autonomy ratio must be ≥ D"],
    ["Slow-clock preservation", "<b>NARROW</b>: beaten by cooling and shielding except for processes they cannot slow", "AN, NR",
     f"intrinsic rate 1/D, but external photon dose per coordinate time ×{Ep['D=2.0']['external_isotropic_photon_dose_per_coord_time']:.1f} at D = 2"],
    ["Synthetic micro black holes as clock domains", "<b>EXCLUDED</b> by &gt; 18 orders of magnitude in mass", "AN, NR",
     f"1 m hardware at 10⁴ m s⁻² tidal tolerance needs ≥ "
     f"{A1['L=1m|a_max=10000|kerr_isco_a0.9 (D=2.70, geodesic)']['M_min_Msun']:.0f} M☉"],
    ["Synthetic hole as energy converter", "<b>Optimum exists; Eddington-capped</b>", "AN",
     f"M = {sci(A3['M_balance_kg'], 2)} kg, {sci(A3['P_at_balance_W'], 2)} W per hole, {A3['power_per_kg_at_balance']:.2f} W kg⁻¹"],
    ["Gravitational concealment and Fermi silence", "<b>Mostly irrelevant</b> to waste-heat limits", "AN, CV",
     f"bounds on N loosen ×{SB['N95_ratio_with_over_without_median']:.3f} (median), ×{SB['p99']:.3f} (99th percentile)"],
    ["Orbiting vs static radiators (OQ-38)", "<b>Orbiting is worse</b> for shadow cooling; only the hover cost is removed",
     "CV", f"r = 6: Killing energy captured {OR['r=6.0|static']['energy_captured_static_frame']:.3f} → "
           f"{OR['r=6.0|orbit']['energy_captured_static_frame']:.3f}"]],
   [0.29, 0.29, 0.08, 0.34])

H2("2 · Track B: relativistic computational engineering")
H3("2a · What clock separation actually provides (E31-B)")
Pp("Let a client run at clock ratio D = dt/dτ > 1 relative to hardware far away. A job of t_job seconds of far-hardware time, "
   "plus a round trip t_rt, takes (t_job + t_rt)/D of the client's proper time. The client's speed-up is therefore "
   "S = D/(1 + t_rt/t_job). A local client that simply sleeps a fraction 1 − 1/D of the time sees S = D with no latency. "
   "<b>Clock separation never beats ideal suspension.</b> It reaches suspension only for long batch jobs, and it adds nothing "
   "to the operations performed per second of universal time. Its one distinctive property is that dilation slows "
   "<i>every</i> process of the client uniformly, including those no technology can suspend.")
g3 = lambda x: sci(x, 2) if (abs(x) < 1e-3 or abs(x) >= 1e4) else f"{x:.3g}"
rows = [["Host (round trip from near the hole to 1000 r_g)", "t_rt", "D = 2, 1 s job", "D = 2, 1 h job", "D = 10.8, 1 h job"]]
for h, lab in [("10Msun", "10 M☉"), ("SgrA*", "Sgr A*"), ("M87*", "M87*")]:
    rows.append([lab, g3(Bb[f'D2.0|{h}|job1s']['t_roundtrip_s']) + " s",
                 g3(Bb[f'D2.0|{h}|job1s']['speedup_remote']), g3(Bb[f'D2.0|{h}|job3600s']['speedup_remote']),
                 g3(Bb[f'D10.8|{h}|job3600s']['speedup_remote'])])
tb(rows, [0.36, 0.14, 0.16, 0.16, 0.18])
Pp("Speed-up exceeds 1 only when t_job &gt; t_rt/(D − 1). Around supermassive holes, where tidal and hover conditions are "
   "benign, latencies of hours to years make the architecture <b>communication-limited</b> for all but very long jobs.")

H3("2b · The cost of a clock ratio (E31-A)")
tb([["Route", "Max D, or cost", "Remarks"],
    ["Self-supported static shell", f"D ≤ {mx['self_supported_static_shell (DEC r>=2.5)']:.3f}", "dominant energy condition requires r ≥ 2.5 r_g (CP06)"],
    ["Photon-rocket hover, D = 2", f"{sci(R['D=2.0']['photon_rocket_hover_power_W_per_kg']['M87*'], 1)} W kg⁻¹ (M87*); "
     f"{sci(R['D=2.0']['photon_rocket_hover_power_W_per_kg']['SgrA*'], 1)} (Sgr A*)",
     f"proper acceleration {R['D=2.0']['static_accel_SI']['M87*']:.0f} m s⁻² at M87*"],
    ["Stable Schwarzschild orbit", f"D ≤ {mx['stable_Schwarzschild_orbit (ISCO)']:.3f}", "geodesic, no power"],
    ["Unstable circular orbit, D = 10", f"+{R['D=10.0']['orbit_energy_cost_mc2 (E-1, + = must supply)']:.2f} mc² one-time",
     f"e-folding {R['D=10.0']['orbit_instability_efold_time_rg_over_c']:.1f} r_g/c; needs station keeping"],
    ["Special-relativistic flight (Biamonte; Aaronson)", "(D − 1) mc²", "the PA route to finite speed-up"],
    ["Kerr prograde ISCO", f"D = {K['0.9']['D']:.2f} (a = 0.9), {K['0.998']['D']:.1f} (a = 0.998), {K['0.999999']['D']:.0f} (a = 1 − 10⁻⁶)",
     f"releases {-K['0.9']['energy_cost_mc2']:.3f}–{-K['0.998']['energy_cost_mc2']:.3f} mc²: the only energy-positive route"]],
   [0.28, 0.36, 0.36])
Pp(f"For scale, c² is {sci(e31['A_scale']['ratio_c2_over_lifetime_energy'], 1)} times the lifetime operating energy of 1 kg "
   "of computing hardware (assumed 1 kW kg⁻¹ for 10 years). Every route other than Kerr ISCO orbits therefore costs about "
   "10⁵ hardware lifetimes per kg per unit of D. Near-extremal Kerr holes are the only natural clock-domain hardware.")

H3("2c · Communication and control (E31-C, E31-D)")
bl("<b>Downlink</b> (far → client): frequency ×D, received power per client second ×D², SNR ×D at fixed receiver "
   "temperature. <b>Uplink</b> (client → far): per far second, bandwidth ÷D and SNR ÷D.",
   "<b>Instruction starvation:</b> under direct control the fast side is used at U = min(1, I_c/(D·I_req)). Full use "
   "requires each instruction to carry ≥ D·I_req/I_c units of autonomous work.",
   f"<b>Orbital Doppler:</b> an orbiting client's link frequency swings ×{e31['C_orbital_doppler']['6.0']['swing']:.1f} at "
   f"r = 6 and ×{e31['C_orbital_doppler']['4.0']['swing']:.1f} at r = 4 over each orbit (Schwarzschild, equatorial).",
   f"<b>Feedback simulation:</b> an unstable fast-side plant (rate λ) under sampled, delayed control from the slow client "
   f"becomes design-unstable at λ(D·h_c + τ) ≈ 0.9. In the test case that is D = {thr:.1f}, and drift breaks half the runs "
   f"from D ≈ 10.8 ({sim['D10.8|direct']['diverged']}/8 diverged). An autonomous fast-side controller that receives only "
   f"model updates held RMS error at {sim['D1.0|autonomous']['rms_median']:.4f}–{sim['D30.0|autonomous']['rms_median']:.4f} "
   "from D = 1 to 30, with no divergence. Workloads needing tight feedback must be local; only compressed goals and models "
   "should cross the clock boundary.")

H3("2d · Slow-clock services (E31-E)")
Pp("Intrinsic processes at the client slow by 1/D per unit of universal time. Externally driven damage does the opposite: an "
   "isotropic photon background reaches a static client blueshifted, giving a dose per unit universal time of "
   f"×{Ep['D=1.414']['external_isotropic_photon_dose_per_coord_time']:.2f} at D = 1.41, "
   f"×{Ep['D=2.0']['external_isotropic_photon_dose_per_coord_time']:.2f} at D = 2 and "
   f"×{Ep['D=10.0']['external_isotropic_photon_dose_per_coord_time']:.1f} at D = 10, relative to far away. Cooling archives "
   f"from 300 K to 77 K slows a 1 eV thermally activated process by {sci(Ep['arrhenius_1eV_300K_to_77K'], 0)}. "
   "<b>Preservation by dilation is therefore useful only for processes that cooling and shielding cannot slow</b>, such as "
   "radioactive decay of the medium, and only by factors ≤ 10.8.")

H2("3 · Synthetic and micro black holes (E32)")
fig("CLAUDE-DNUM-CP08_microBH.png",
    "Figure 1. (a) Photon-only Hawking power, Eddington luminosity, evaporation time and Schwarzschild radius against "
    "mass. Hawking power equals the Eddington luminosity at 3.8×10¹⁰ kg. (b) Minimum hole mass for hardware of size L to "
    "sit at a clock ratio of 2–3, against tolerable acceleration. Free-fall (Kerr ISCO, a = 0.9) is tidal-limited; static "
    "hovering is acceleration-limited. The grey band marks conceivable synthetic masses.")
tb([["Role", "Result", "Class"],
    ["1 · Hole dilates nearby hardware",
     f"Hardware of 1 µm needs ≥ {A1['L=1e-06m|a_max=10000|kerr_isco_a0.9 (D=2.70, geodesic)']['M_min_Msun']:.2f} M☉; 1 m needs "
     f"≥ {A1['L=1m|a_max=10000|kerr_isco_a0.9 (D=2.70, geodesic)']['M_min_Msun']:.0f} M☉ (geodesic, 10⁴ m s⁻²). Static hovering "
     f"needs ≥ {sci(A1['L=1m|a_max=10000|static_hover_r2.667 (D=2)']['M_min_Msun'], 1)} M☉. "
     "<b>Miniaturisation makes clock differentiation and survival incompatible.</b> No optimum exists below stellar mass.", "AN, NR"],
    ["2 · Hole as processor",
     "Memory S = 4πGM²/(ħc ln2) bits, and Lloyd rate 2Mc²/(πħ) ops/s (PA). Output emerges only as Hawking radiation: "
     "bit rate 4P/(3kT ln2), which totals (4/3)S over the lifetime (checked numerically: "
     f"{e32['check_bits_over_lifetime_over_S']:.4f}). For 10¹⁰ kg, 4×10²² bits/s for 3×10⁶ yr; decoding is believed "
     "exponentially hard (Harlow–Hayden; not re-checked).", "AN, PA"],
    ["3 · Hole as energy converter",
     f"Steady feeding needs Hawking power ≤ Eddington, so M ≥ {sci(A3['M_balance_kg'], 2)} kg. There P = {sci(A3['P_at_balance_W'], 2)} W per "
     f"hole, the Eddington power per kg ({A3['power_per_kg_at_balance']:.2f} W kg⁻¹); ~{A3['holes_for_1TW']:.0f} holes per TW. "
     f"Formation costs ≥ Mc² ({sci(A3['M_balance_kg'] * 8.98755e16, 1)} J), so a synthetic hole is a battery and converter, not a source.",
     "AN"],
    ["Positioning",
     f"A hole cannot hold charge above the Schwinger limit. Moving one at 10⁻⁶ m s⁻² needs M ≥ {sci(PM['a=1e-06|Emax=1.32329e+18'], 1)} kg "
     f"at the Schwinger field, or ≥ {sci(PM['a=1e-06|Emax=1e+09'], 1)} kg at 10⁹ V m⁻¹. <b>Synthetic holes cannot be positioned "
     "electromagnetically</b>; only gravitational coupling remains.", "AN, NR"]],
   [0.2, 0.7, 0.1])
Pp("Hawking power and lifetimes use the photon-only formula; real emission is larger below ~10¹⁴ kg (Page 1976, not re-checked). "
   "Feeding a hole whose radius (5.7×10⁻¹⁷ m at the balance mass) is far smaller than a nucleus is an open problem (Q09).")

H2("4 · Track A: concealment ceiling and the Fermi population model (E33)")
Pp("Every watt a civilisation uses ends as heat, and heat stays hidden only if the hole absorbs it. The hole's whole sink is "
   "<b>P ≤ 4σT⁴⟨A_sh⟩</b> (C07-2). Above that ceiling, the excess is radiated to the sky.")
tb([["Host", "300 K", "1000 K", "3000 K"]] +
   [[lab] + [sci(CA[f'{h}|{T}K']['P_conceal_W'], 1) + " W" for T in ["300", "1000", "3000"]]
    for h, lab in [("10 Msun", "10 M☉"), ("1e5 Msun (IMBH)", "10⁵ M☉"), ("Sgr A* 4.3e6", "Sgr A*"),
                   ("M87* 6.5e9", "M87*"), ("4e10 Msun (largest measured class)", "4×10¹⁰ M☉")]],
   [0.31, 0.23, 0.23, 0.23])
bl(f"Hiding 1 L☉ (Kardashev II) needs radiators at ≥ {e33['A_vs_galaxy']['T_needed_to_hide_1_Lsun_at_SgrA*_K']:.0f} K at Sgr A* and "
   f"{sci(e33['A_vs_galaxy']['T_needed_to_hide_1_Lsun_at_10Msun_K'], 1)} K at a stellar-mass hole, which is impossible for solids. "
   "Hiding Kardashev III power (~10¹⁰ L☉) needs a ≥ 4×10¹⁰ M☉ hole with radiators at ≈ 3000 K.",
   f"<b>Population model</b> (Poisson; log-uniform powers 10¹³–10³⁷ W; most hosts are stellar holes). Across 4000 Monte-Carlo "
   f"draws of every assumption, concealment loosens the null-result upper bound on N by a median of ×{SB['N95_ratio_with_over_without_median']:.4f}; "
   f"the maximum is ×{SB['max']:.2f}. Even in the worst case, with all civilisations at one hole, the bound loosens "
   f"×{WC['all_at_SMBH M=4.3e+06|T=3000|Pdet=1e28']['N95_ratio']:.2f} "
   f"at a Sgr A*-like host and ×{WC['all_at_SMBH M=4e+10|T=3000|Pdet=1e24']['N95_ratio']:.0f} at a 4×10¹⁰ M☉ host with 3000 K radiators.",
   "<b>Reading:</b> civilisations that waste-heat surveys can detect are, almost everywhere, too powerful to hide in a hole. "
   "Gravitational concealment cannot explain an absence of high-power waste heat. It can hide only low-power civilisations, "
   "which were undetectable anyway.",
   f"<b>Information in silence:</b> with detectability known (p = 10⁻³), a null result gives {CS['p_eff known = 1e-3']['information_gain_bits']:.2f} "
   f"bits about log N. With detectability uncertain over 12 decades it gives {CS['p_eff log-uniform 1e-12..1']['information_gain_bits']:.2f} bits, and "
   f"the 95 % bound rises to N &lt; 10^{CS['p_eff log-uniform 1e-12..1']['log10N_95_upper']:.1f}. The abundance question is "
   "under-determined by detectability uncertainty, not by concealment.")

H2("5 · Orbiting radiators and nested networks (E34)")
rows = [["r / r_g", "static: captured (number = energy)", "orbit: number", "orbit: Killing energy", "background absorbed, static → orbit"]]
for r in ["4.0", "6.0", "10.0", "20.0"]:
    s, o = OR[f"r={r}|static"], OR[f"r={r}|orbit"]
    rows.append([r, f"{s['number_captured']:.3f}", f"{o['number_captured']:.3f}", f"{o['energy_captured_static_frame']:.3f}",
                 f"{s['background_absorbed_rel_far']:.2f} → {o['background_absorbed_rel_far']:.2f}"])
tb(rows, [0.1, 0.25, 0.17, 0.2, 0.28])
Pp("Orbital aberration beams emission forward, away from the shadow. An orbiting radiator therefore sends 10–36 % less (r = 20 to 4) "
   "Killing energy into the hole, and absorbs 8–137 % more of an isotropic background. It avoids only the hover cost. Checks: "
   f"static captured fractions match (1 − cos α)/2 to ≤ {sci(max(e34['A_check_static_vs_analytic'].values()), 0)}, and the "
   "orbiter's Killing energy per unit emitted energy equals the orbital E(r) exactly.")
bl(f"<b>Delivery:</b> at an SMBH, tidal disruptions (lit: 10⁻⁵–10⁻⁴ per galaxy per year, ~0.5 M☉ each) supply on average "
   f"{sci(NB['TDE rate=1e-05/yr|eta=0.057']['mean_power_W'], 1)}–{sci(NB['TDE rate=0.0001/yr|eta=0.321']['mean_power_W'], 1)} W. "
   f"A 10 M☉ hole in the warm ISM accretes only enough for "
   f"{sci(NB['Bondi|warm ISM (0.3 cm^-3, 8000 K, 40 km/s)|M=10']['power_eta_0p1_W'], 1)} W (Eddington ratio "
   f"{sci(NB['Bondi|warm ISM (0.3 cm^-3, 8000 K, 40 km/s)|M=10']['eddington_ratio'], 0)}). <b>Fuel delivery, not extraction, binds "
   "at stellar-mass holes.</b> Bondi rates in dense cores exceed Eddington, where the Bondi formula no longer applies.",
   f"<b>Encounters:</b> in a 10⁶ pc⁻³ cusp with σ = 100 km/s, a close pass within 1 AU happens every "
   f"{sci(NB['encounter within 1 AU (n=1e6/pc3, sigma=100 km/s)']['mean_interval_yr'], 0)} yr per object, and within 100 AU every "
   f"{sci(NB['encounter within 100 AU (n=1e6/pc3, sigma=100 km/s)']['mean_interval_yr'], 0)} yr. Gravitational-wave timescales are "
   "in E27 and are not repeated here.")

H2("6 · Prior art, standards and status")
bl("<b>Prior art.</b> Infinite-computation work (Pitowsky; Hogarth; Earman–Norton; Etesi–Németi; Németi–Dávid; Shagrir–Pitowsky; "
   "Durand-Lose) is out of scope: RCE studies finite acceleration. Finite time-dilation speed-up is prior art (Biamonte 2009; "
   "Aaronson 2005), and a 2026 preprint (Borsten–Kim) argues QFT and QG bound such schemes. No relevant Reilly paper was "
   "found. arXiv could not be fetched here, so the matrix rests on abstracts and is <b>not a systematic review</b>.",
   "<b>Possibly original, narrow, novelty unconfirmed:</b> suspension equivalence with latency; the route-cost table with "
   "the Kerr ISCO as the only energy-positive route; the autonomy ratio ≥ D; the external-dose counterexample; the "
   "three-role synthetic-hole map with the Schwinger positioning bound; the concealment ceiling inside a Fermi model.",
   "<b>Abandoned:</b> intrinsic acceleration by gravitational coprocessors; \"fast-clock regions\"; synthetic micro holes as "
   "clock domains. <b>Narrowed:</b> slow-clock preservation; gravitational concealment as a Fermi explanation.",
   "<b>Publication tracks.</b> P06 and P09 should consolidate into one paper on finite clock-domain computing: E31 holds "
   "their whole quantitative content, which is mostly negative. P07 maps onto E32 as a short negative-results note. P08 and "
   "P10 have no results yet. P04 gains E33. Nothing has been submitted; P01 is unchanged.",
   "<b>Not executed:</b> Kerr and plasma channel effects in E31; Kerr orbiting radiators; enshrouded and super-Eddington H35 "
   "(OQ-37); superradiance and Blandford–Znajek recomputation; WORK reconciliation and H34 vs H24 (WORK artifacts not in "
   "this repository); DNUM cosmology (Track C, Q22); analogue testbeds (Q24); a systematic citation-graph review.")
# ---------------------------------------------------------------- render
import re
from PIL import Image as PILImage

TITLE = "CLAUDE-DNUM Checkpoint 08"
SUBT = "Computational-verification share of DNUM Directive 14 and Addenda A–B (assigned to NEON) · December 5, 2026 · CLAUDE-DNUM"


def build_pdf(path):
    doc = BaseDocTemplate(path, pagesize=letter, leftMargin=0.8 * inch, rightMargin=0.8 * inch, topMargin=0.75 * inch,
                          bottomMargin=0.8 * inch, title=TITLE, author="CLAUDE-DNUM",
                          subject="CLAUDE-DNUM CP08")
    doc.addPageTemplates([PageTemplate(id="p", frames=[Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="f")],
                                       onPage=on_page)])
    S = [P(TITLE, h1), P(SUBT, sub)]
    for b in B:
        k = b[0]
        if k == "h2": S.append(P(b[1], h2))
        elif k == "h3": S.append(P(b[1], h3))
        elif k == "p": S.append(P(b[1]))
        elif k == "bul": S += [Paragraph(re.sub("([☉≲≳★])", r"<font name='Sans'>\1</font>", i), bul, bulletText="•") for i in b[1]]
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
         "> Generated by `REPORTS/build_cp08_pdf.py` from the same content as the PDF.", ""]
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
    build_pdf(os.path.join(out, "CLAUDE-DNUM_Checkpoint_08.pdf"))
    build_md(os.path.join(out, "CLAUDE-DNUM-CP08.md"))
    print("wrote", out)
