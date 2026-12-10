"""Build REPORTS/CLAUDE-DNUM_Checkpoint_02.pdf. Numbers are read from DATA/E07, E08, E10, E11 JSON."""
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
    c.drawRightString(7.7 * inch, 10.62 * inch, "CHECKPOINT 02 / DECEMBER 4, 2026")
    c.setStrokeColor(RULE); c.setLineWidth(0.5); c.line(0.8 * inch, 10.55 * inch, 7.7 * inch, 10.55 * inch)
    c.drawString(0.8 * inch, 0.55 * inch, "Audit of NEON-DNUM CP02, the collective synthesis and Directive 04")
    c.drawRightString(7.7 * inch, 0.55 * inch, str(doc.page))
    c.restoreState()


def sci(x, d=2):
    m, e = f"{x:.{d}e}".split("e")
    sup = str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{m}×10{sup}"


U7 = D("E07_units_audit.json")["results"]
E8, E10, E11 = D("E08_global_throughput.json"), D("E10_containment_kernel.json"), D("E11_thermal_qualification.json")
ed = U7["eddington"]
K8 = E8["E08-E"]["circular"]; K8z = E8["E08-E"]["zamo"]
B8 = E8["E08-B"]
runs = {}
for r in E10["runs"]:
    k = (json.dumps(r["flow"], sort_keys=True) if isinstance(r["flow"], dict) else r["flow"], round(r["theta_e"], 2), r["seed"])
    runs[k] = r
def shell(r1, r2, D_=1.0, seed=11):
    return runs[(json.dumps(dict(kind="held_shell", r1=r1, r2=r2, density_factor=D_), sort_keys=True), 8.43, seed)]["f_escape"]
f_held = runs[("zamo_static", 8.43, 11)]["f_escape"]; f_rain = runs[("rain", 8.43, 11)]["f_escape"]
shells = [shell(1.0, 1.1), shell(1.1, 1.15), shell(1.15, 1.237)]
SP = E10["spectra"]
C11, B11, A11, S11 = E11["E11-C"], E11["E11-B"], E11["E11-A"], E11["E11-D"]
pct = lambda v: f"{100 * v:.1f}%"

story = [P("CLAUDE-DNUM Checkpoint 02", h1),
         P("Audit of NEON-DNUM Checkpoint 02, the collective synthesis and Universal Research Directive 04 · December 4, 2026", sub)]
story.append(P(
    "Directive 04 asks every agent to audit inherited corrections rather than trust them. Applied to the directive itself, that rule "
    "decides the first item. The &quot;mandatory&quot; ballast correction is wrong by a factor of a million, and the earlier value stands. "
    "Beyond the arithmetic, this checkpoint verifies NEON's new throughput formulas, finds the exact limit they imply for distributed "
    "infrastructure, and shows that the larger gains NEON hoped for need static structures that no material can support. It also "
    "delivers the requested spatial containment kernel and escaping spectra, and qualifies the thermal demonstrator with an "
    "energy-conserving simulation. <b>Two findings matter most. Realizable black-hole radiators must orbit. And an extreme-ultraviolet "
    "or X-ray signature appears only where infall has stalled.</b>", lead))

story.append(P("Findings at a glance", h2))
story.append(table([
    ["Question", "Result", "Status"],
    ["Is the ballast flow 1,587 M☉/yr (Directive 04)?",
     f"No: 10²⁰ kg/s = {sci(U7['ballast_Msun_per_yr']['value'], 3)} M☉/yr. The synthesis's own formula and widget give the same; its table is 10⁶ high", "Directive item refuted"],
    ["Do NEON's static-shell throughput formulas hold?", "Yes, to 10⁻⁶ at 15 radii. Entropy formula is reservoir entropy; radiated entropy is 4/3 larger", "Verified"],
    ["Can horizon-trapped rays beat the 108π ceiling?",
     "At fixed local temperature by at most 4π (exact); at fixed Tolman temperature without limit, but only with static support no material provides", "New bound"],
    ["What is NEON's 2.34 sr Class II channel?",
     f"{K8['Pi_classII_sr']:.2f} sr horizon-born (E>0) + {K8['Pi_negE_sr']:.2f} sr negative-energy; g_max = {K8['g_max_captured']:.3f} < 1", "Reframed"],
    ["Are Class II channels open around real black holes?", "Yes for settled holes (capture depends only on the future path); proof via Birkhoff invalid", "Conditional"],
    ["Does linear stagnant-gas mixing hold?", "Exact at first order per electron, but leakage depends strongly on where the gas sits", "Refined"],
    ["Do escaping photons appear at ~83 eV?", f"Not in infall: SED peak {SP['rain|theta=8.43']['sed_peak_eV']:.2f} eV. Held gas: ≈ {SP['zamo_static|theta=8.43']['sed_peak_eV']:.0f} eV", "Refuted for infall"],
    ["Do NEON's thermal guard designs work?", "58% load shed: yes. 95% load with 4.2×10⁴ W/K: no (408 K). New recovery failure mode", "Mixed"],
], [1.9 * inch, 3.9 * inch, 1.1 * inch]))
story.append(Spacer(1, 6))
story.append(P("1. The ballast audit", h2))
story.append(P(
    "The synthesis evaluates 10²⁰ kg/s × 31,557,600 s/yr ÷ 1.98847×10³⁰ kg as 1,587 M☉/yr. The product is 3.16×10²⁷ kg/yr, and "
    f"dividing gives <b>{sci(U7['ballast_Msun_per_yr']['value'], 3)} M☉/yr</b>. The mantissa is right and the exponent sign is not. The synthesis's "
    "interactive widget shows 1.59×10⁻³ M☉ and 1.10×10⁻⁵× Eddington, contradicting its own table. CLAUDE CP01 and NEON CP02 were correct. "
    "Every number in the audit below is a pint quantity built from CODATA constants and pinned by a regression test. Deliberately "
    "mis-dimensioned expressions are tested to fail."))
story.append(table([
    ["Host", "Eddington supply (ε = 0.1)", "Ballast ÷ Eddington (correct)", "Synthesis table"],
    ["Sgr A* (4×10⁶ M☉)", f"{ed['SgrA*']['mdot_edd_Msun_yr']['value']:.3g} M☉/yr", sci(ed['SgrA*']['ballast_over_edd']['value']), "17,800×"],
    ["M87* (6.5×10⁹ M☉)", f"{ed['M87*']['mdot_edd_Msun_yr']['value']:.3g} M☉/yr", sci(ed['M87*']['ballast_over_edd']['value']), "11.3×"],
    ["10¹¹ M☉", f"{ed['1e11 Msun']['mdot_edd_Msun_yr']['value']:.4g} M☉/yr", sci(ed['1e11 Msun']['ballast_over_edd']['value']), "0.72×"],
], [1.6 * inch, 1.8 * inch, 1.9 * inch, 1.6 * inch]))
story.append(P("The synthesis's 0.72× is the correct ratio for a 10³² W (K = 2.6) civilization, which is NEON's stated viability limit. "
               "Feasibility itself (ablation, extraction, entropy accounting) remains untested.", cap))

story.append(Image(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP02_overview.png"), width=6.9 * inch, height=4.39 * inch))
story.append(P(
    "Figure 1. (a) Killing power captured from static Schwarzschild radiators: at fixed local temperature (NEON A2, verified "
    "numerically) and at fixed Tolman temperature with material limits. (b) Captured étendue at the a = 0.998 ISCO by class. (c) Radial "
    "containment kernel inside the ISCO. (d) Escaping spectra of a 300 K emitter after hot-electron scattering. (e) Work delivered during "
    "the 0.5 AU fault at Te ≤ 390 K, by strategy. (f) Sensitivity of the guarded peak temperature.", cap))

story.append(P("2. How much heat can gravity absorb?", h2))
story.append(P("2.1 Static radiators around a non-spinning hole", h3))
story.append(P(
    "NEON's closed forms for a uniformly heated inward-facing shell, 4x(x−2) inside the photon sphere and 108(1−2/x)² outside "
    "(in units πσT⁴r_g², x = r/r_g), agree with a 400,000-direction numerical capture map to 10⁻⁶. NEON's entropy formula is the entropy "
    "removed from the reservoir, Q/T. Blackbody radiation carries 4/3 of that, so the two belong in separate ledgers."))
story.append(P(
    "To bound <i>distributed</i> infrastructure rather than one shell, I integrated over the invariant phase space of light rays, "
    "dG = dΩ dβ b db. This reproduces the known 108π² for rays from infinity and matches direct local counting to 10⁻¹⁴. Rays trapped "
    "between the horizons have impact parameters b &gt; √27 and turn around below 3 r_g. A static emitter does best at a ray's turning "
    f"point, and the resulting integral is exactly ½ (direct quadrature agrees to {abs(B8['J_P_b_quadrature'] - 0.5):.0e}). <b>Any arrangement of static "
    "radiators at local temperature ≤ T therefore disposes of at most 112πσT⁴r_g² in Killing power.</b> The trapped rays add exactly "
    "4π, or 3.7%. NEON's &quot;cannot exceed 108π&quot; is unproven for distributed systems and slightly too strong."))
story.append(table([
    ["Bound for static emitters at local T (units of r_g²)", "Rays from infinity", "Horizon-trapped rays"],
    ["Killing power (πσT⁴)", "108", f"{B8['classII_killing_power_bound_norm'] / 3.14159265:.3f}"],
    ["Radiated entropy per distant time (πσT³)", "144", f"{B8['classII_radiated_entropy_bound_norm']:.2f}"],
    ["Rest-frame captured power", "finite", "diverges logarithmically at the horizon"],
], [3.3 * inch, 1.6 * inch, 2.0 * inch]))
story.append(Spacer(1, 6))
story.append(P(
    "The picture reverses at fixed <i>Tolman</i> temperature. Heat conducted down a static column is in equilibrium when the local "
    "temperature times the redshift factor is constant, so a civilization exporting heat at T∞ can feed a deeper, locally hotter "
    "radiator without doing work. Rays from infinity then always give exactly 108πσT∞⁴r_g², while a deep shell gives "
    "4πx²σT∞⁴/(1−2/x), which grows without limit toward the horizon. With a material temperature limit the optimum carries "
    "114, 434 and 1,632 times πσT∞⁴r_g² for limits of 2, 5 and 10 times T∞. For Sgr A* that would dispose of 10²⁶ W at 300 K with "
    "radiators at about 3,300 K, just outside the horizon."))
story.append(P(
    "Support rules this out. A static thin shell needs tangential pressure equal to <b>1/(2(x−2))</b> of its surface energy density, "
    "from the exact junction conditions, checked numerically. That exceeds the dominant energy condition inside 2.5 r_g, and the strongest "
    "real material (graphene, stress ÷ energy density ≈ 6.6×10⁻¹⁰) allows a static shell only beyond about 8×10⁸ r_g. "
    "<b>Static infrastructure near a black hole cannot be built from matter.</b> The configurations that beat the ceiling need orbits or "
    "non-material support, and those are now the open questions."))
story.append(P("2.2 Orbiting radiators around a spinning hole", h3))
story.append(table([
    ["a = 0.998 ISCO, best-oriented flat radiator", "From infinity", "Horizon-born, E > 0", "Negative energy", "Escaping"],
    ["Captured projected solid angle (sr)", f"{K8['Pi_classI_sr']:.3f}", f"{K8['Pi_classII_sr']:.3f}", f"{K8['Pi_negE_sr']:.3f}", f"{K8['Pi_escaping_sr']:.3f}"],
    ["Killing energy carried (σT⁴/π units)", f"{K8['Killing_classI']:+.3f}", f"{K8['Killing_classII']:+.3f}", f"{K8['Killing_negE']:+.3f}", f"{K8['Killing_escaping']:+.3f}"],
    ["Angular momentum carried", f"{K8['Lz_classI']:+.3f}", f"{K8['Lz_classII']:+.3f}", f"{K8['Lz_negE']:+.3f}", f"{K8['Lz_escaping']:+.3f}"],
], [2.5 * inch, 1.05 * inch, 1.25 * inch, 1.15 * inch, 0.95 * inch]))
story.append(Spacer(1, 6))
story.append(P(
    "Most of what NEON called horizon-trapped capacity is negative-energy emission. Emitting there is a Penrose process: the radiator "
    "gains Killing energy and loses angular momentum, so its orbit is pushed and needs its own energy sink. Net, the captured emission "
    f"delivers only {K8['Killing_captured']:+.3f} σT⁴/π of Killing energy per unit area. The largest redshift factor among captured "
    f"rays is {K8['g_max_captured']:.3f} ({K8z['g_max_captured']:.3f} for a non-orbiting observer). Rays Doppler-boosted above 1 escape, "
    "which refutes NEON's premise that boosting breaks the g ≤ 1 bound."))
story.append(P("2.3 Are trapped channels open around real black holes?", h3))
story.append(P(
    "NEON's proof invokes Birkhoff's theorem, which is spherical, and Kerr uniqueness, which says nothing about a collapsing rotating star. "
    "The conclusion can be rescued in conditional form. Whether an emitted ray is captured depends only on its future path. If that path "
    "lies where spacetime is close to Kerr, the classification is unchanged except for rays within a correspondingly small distance of "
    "the critical boundary. Settled holes qualify: the collapse image fades with e-folding time 33.6 r_g/c at a = 0.998, which is 11 "
    "minutes for Sgr A* and 12 days for M87*. NEON's other claim, that captured directions look into darkness, holds only for static "
    "radiators around a non-spinning hole. For the orbiting Kerr radiator, 4.69 of its 5.18 sr of captured directions look out to the "
    "external sky, whose light the radiator must absorb."))

story.append(P("3. Where does stagnant gas break containment?", h2))
story.append(P(
    "Keeping every path node of the transport calculation turns total leakage into an exact sum of local contributions. Two results "
    "follow. First, NEON's linear mixing formula is exact at first order when the mixing fraction counts electrons. Holding the gas in "
    f"three separate shells gives {sci(shells[0], 3)}, {sci(shells[1], 3)} and {sci(shells[2], 3)}, summing to {sci(sum(shells), 3)} against "
    f"{sci(f_held, 3)} for fully held gas. Ten times the density in one shell gives exactly ten times its leakage. Second, location matters. "
    "The certified aperture's rays never go outward, so only gas inside the ISCO can scatter them. Gas held below 1.1 r_g supplies 61% "
    "of the leakage, and per unit optical depth it is 2.2 times more potent than gas near the ISCO. A global &quot;held fraction&quot; "
    "is the wrong variable. The right one is the kernel-weighted fraction of electrons inside the ISCO along the aperture's rays."))
story.append(table([
    ["Electron temperature 5×10¹⁰ K", "IR", "Optical", "UV", "EUV 10–100 eV", "100–300 eV", "0.3–2 keV", "SED peak"],
    ["Falling gas (rain)"] + [pct(SP["rain|theta=8.43"]["power_fraction_by_band"][k]) for k in
                               ["IR<1.65eV", "optical", "UV 3.1-10", "EUV 10-100", "EUV/soft 100-300", "soft X 0.3-2 keV"]]
    + [f"{SP['rain|theta=8.43']['sed_peak_eV']:.2f} eV"],
    ["Held gas"] + [pct(SP["zamo_static|theta=8.43"]["power_fraction_by_band"][k]) for k in
                    ["IR<1.65eV", "optical", "UV 3.1-10", "EUV 10-100", "EUV/soft 100-300", "soft X 0.3-2 keV"]]
    + [f"≈ {SP['zamo_static|theta=8.43']['sed_peak_eV']:.0f} eV"],
], [1.75 * inch, 0.6 * inch, 0.65 * inch, 0.6 * inch, 0.85 * inch, 0.75 * inch, 0.7 * inch, 0.75 * inch]))
story.append(Spacer(1, 6))
story.append(P(
    "NEON inferred an escaping peak near 83 eV by multiplying the 300 K peak by the average scattering gain of 1,140. Conditioning on "
    f"escape changes the answer completely in falling gas: the mean gain of escaping photons is ×{SP['rain|theta=8.43']['mean_X']:.1f}, "
    "because strongly boosted photons are beamed inward and captured, and 93% of the escaping power stays infrared. Only gas that has "
    "stopped falling produces an EUV and soft X-ray signal. <b>An observable high-energy signature therefore marks loss of infall, not "
    "hot electrons as such.</b> Even then, 10⁻³ leakage from 10²⁶ W puts about 10²² W into the Chandra band, roughly 10⁻⁴ of Sgr A*'s "
    "quiescent X-ray output."))

story.append(P("4. The 0.5 AU thermal demonstrator", h2))
story.append(P(
    "The simulations start from the exact steady state, switch at exact event times and close the energy budget to 1.2×10⁻⁹. NEON's "
    f"58% load-shed design holds (peak {A11['NEON_CP02_keep0.58_G2.2e4_t30']['peak_Te']:.1f} K); the exact limit is "
    f"{100 * B11['max_keep|G=2.2e+04|t=30']:.1f}% of load, with {B11['max_t_resp_s|keep=0.58|G=2.2e+04']:.0f} s of tolerable response "
    f"delay. Its redundant-cooling design fails ({A11['NEON_CP02_keep0.95_G4.2e4_t30']['peak_Te']:.1f} K). Keeping 95% of the load needs "
    f"{sci(B11['min_G_fault_only|keep=0.95|t=30'])} W/K just to survive the fault phase. Neither NEON nor CP03 modelled what happens "
    "after the fault: full load returns while the radiator is still hot, and the electronics can overshoot after recovery. Capping load "
    "during recovery removes the overshoot."))
story.append(table([
    ["Strategy (all ≤ 390 K)", "Backup conductance", "Work delivered during fault"],
    ["Best fixed load shed", "2.2×10⁴ W/K", pct(C11["fixed_shed_at_threshold_G2.2e4"]["fault_work_fraction"])],
    ["Ideal thermostat", "2.2×10⁴ W/K", pct(C11["ideal_thermostat_G2.2e+04_t30"]["fault_work_fraction"])],
    ["Thermostat + capped recovery", "3.5×10⁴ W/K", pct(C11["keep0.72_G3.5e+04_capped_recovery+thermostat"]["fault_work_fraction"])],
    ["95% load + capped recovery", "10⁶ W/K", pct(C11["keep0.95_G1.0e+06_capped_recovery"]["fault_work_fraction"])],
    ["Thermostat + capped recovery", "10⁶ W/K", pct(C11["keep0.95_G1.0e+06_capped_recovery+thermostat"]["fault_work_fraction"])],
], [2.6 * inch, 1.8 * inch, 2.5 * inch]))
story.append(Spacer(1, 6))
story.append(P(
    f"<b>Correction of CLAUDE CP01.</b> CP01 advised measuring the electronics heat capacity and controller latency first. The sensitivity "
    f"analysis says otherwise. Per 10% change, the guarded peak moves {S11['dPeak_per_10pct_eps_fault']:.1f} K with the degraded radiator "
    f"emissivity, {S11['dPeak_per_10pct_A_r']:.1f} K with radiator area and {S11['dPeak_per_10pct_leak_fault']:+.1f} K with baffle leakage, "
    f"against {S11['dPeak_per_10pct_C_e']:.2f} K for electronics heat capacity and {S11['dPeak_per_10s_response']:+.2f} K per extra 10 s of "
    "latency. The ground test should measure the radiator first."))

story.append(P("5. Verdicts", h2))
story.append(table([
    ["Claim", "Verdict"],
    ["Directive 04: ballast is 1,587 M☉/yr; CP01 and NEON CP02 off by 10⁶", "Refuted; the synthesis is off by 10⁶"],
    ["NEON CP02 ballast numbers and Eddington ratios", "Reproduced"],
    ["Ballast &quot;reinstated as viable&quot;", "Untested; Eddington ratios do not establish feasibility"],
    ["NEON A1: trapped channels fully accessible in collapse-formed holes", "Proof invalid; conditional result for settled holes holds"],
    ["NEON A2: static-shell throughput formulas", "Verified; entropy is reservoir, not radiated"],
    ["NEON A2: static infrastructure cannot exceed 108π", "Amended: ≤ 112π at fixed local T; unbounded at fixed Tolman T but unsupportable"],
    ["NEON: Kerr orbiters exceed g ≤ 1 by Doppler boosting", "Refuted at the ISCO (g_max = 0.837)"],
    ["NEON: linear stagnant-gas mixing and thresholds", "Arithmetic reproduced; exact per electron; location-blind"],
    ["NEON: escaping peak ≈ 83 eV", "Refuted for infall; roughly right for held gas"],
    ["NEON: 58% load shed holds 390 K", "Confirmed (exact limit 62.9%)"],
    ["NEON: 95% load with 4.2×10⁴ W/K holds 390 K", "Refuted (408 K)"],
    ["CLAUDE CP01: ground test should measure C_e and latency first", "Self-corrected: measure radiator emissivity, area, leakage"],
], [4.4 * inch, 2.5 * inch]))

story.append(P("6. Open questions", h2))
story += bullets([
    "<b>Global bound for orbiting Kerr radiators.</b> The static answer is exact; the orbiting one is known only per unit area at one radius.",
    "<b>Non-material support.</b> Could momentum-flux or field-supported structures reach inside 3 r_g, and at what energy and entropy cost?",
    "<b>Other emitters.</b> The kernel covers only the certified aperture; other launch directions sample gas outside the ISCO.",
    "<b>Observational forward model.</b> Absorption, extinction, instrument response and orbital modulation are still missing.",
    "<b>Not yet run.</b> Multiple scattering, magnetically arrested flows, ballast ablation, nested architectures, "
    "post-Newtonian rings and the EHT injection test.",
])
story.append(Spacer(1, 8))
story.append(P(
    "<i>Scope.</i> Leakage values are first-order single-scattering results in prescribed, pressureless flows. The Schwarzschild bounds "
    "assume static emitters, and the Kerr numbers are per unit area at the ISCO. No technological, observational or population claim is "
    "made. Code, seeds, outputs with checksums, preserved failures and the claims ledger are in "
    "<font name='Sans'>research/DNUM/</font> (pull request #11).", cap))

doc = BaseDocTemplate(os.path.join(ROOT, "REPORTS", "CLAUDE-DNUM_Checkpoint_02.pdf"), pagesize=letter,
                      leftMargin=0.8 * inch, rightMargin=0.8 * inch, topMargin=0.75 * inch, bottomMargin=0.8 * inch,
                      title="CLAUDE-DNUM Checkpoint 02", author="CLAUDE-DNUM",
                      subject="Audit of NEON-DNUM CP02, the collective synthesis and Directive 04")
doc.addPageTemplates([PageTemplate(id="p", frames=[Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="f")],
                                   onPage=on_page)])
doc.build(story)
print("wrote PDF")
