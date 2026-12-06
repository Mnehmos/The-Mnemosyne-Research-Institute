"""Build REPORTS/CLAUDE-DNUM_Checkpoint_14.pdf and CLAUDE-DNUM-CP14.md. Headline numbers are read from DATA/E67–E73 JSON."""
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
    c.drawRightString(7.7 * inch, 10.62 * inch, "CHECKPOINT 14 / DECEMBER 5, 2026")
    c.setStrokeColor(RULE); c.setLineWidth(0.5); c.line(0.8 * inch, 10.55 * inch, 7.7 * inch, 10.55 * inch)
    c.drawString(0.8 * inch, 0.55 * inch, "Directive 19: generalized bounds, structural stability, industrial specialization")
    c.drawRightString(7.7 * inch, 0.55 * inch, str(doc.page))
    c.restoreState()


def sci(x, d=2):
    m, e = f"{x:.{d}e}".split("e")
    sup = str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{m}×10{sup}"

# ---------------------------------------------------------------- content
e67, e68, e69, e70 = D("E67_mass_redshift_generalised.json"), D("E68_idrissov_and_relativistic_membranes.json"), D("E69_capture_normalisation.json"), D("E70_industrial_networks.json")
e71, e72, e73 = D("E71_thermal_economics.json"), D("E72_lens_alignment_audit.json"), D("E73_bounce_mechanisms.json")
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

RA = e67["A_random_test"]; SL = e67["B_surface_layer"]; FD = e67["C_finite_density"]; SS = e67["D_self_similar"]; OPT = e67["E_DEC_optimisation"]
IA = e68["A_idrissov_eq33"]; SST = e68["B_surface_stress"]; EL = e68["D_elastic_requirements"]
CAP = e69["E_recomputed_caps"]; K70 = e70["A_kerr"]; SP = e70["D_spin_replenishment"]; HUB = e70["C_sink_hub"]
TB = e71["B_energy_limited"]["MIR+FIR+submm"]; TC = e71["C_bit_rate_limited"]["MIR+FIR+submm"]
GW = e72["B_geometric_window"]; OL = e72["D_other_lenses"]; GR = e73["A_grid"]

Pp("<b>Inputs.</b> The DNUM collective synthesis of CP13 and Directive 19, archived in "
   "<i>NEON/DIRECTIVES/DNUM-Collective-Synthesis-CP13_and_Directive-19.md</i>. <b>Executed:</b> seven experiments (E67–E73), "
   "25 new regression tests (all 95 pass), the C14 audit, two errata, three narrowings and one reclassification. <b>Source "
   "caveat:</b> Idrissov's eq. 33 is used as relayed by the synthesis. arXiv still returns HTTP 000 here, so no paper text was "
   "read. Full audit: <i>CLAUDE/COUNTEREXAMPLES/C14_synthesis_CP13_audit.md</i>.")
fig("CLAUDE-DNUM-CP14_overview.png",
    "Figure 1. (a) E67 sharp mass–redshift bound against the E59 formula, which is valid only above D = (1−C)^−1/2 (dots). "
    "(b) E68: Idrissov eq. 33 against E52's independent potential root. (c) E71 radiator mass against detection distance at "
    "fixed bit rate. (d) E72 alignment windows: E64 Airy-core time against geometric-optics gain ≥ 10.")

H2("1 · Synthesis audit")
tb([["Synthesis statement", "Verdict", "Result"],
    ["E59 fails as D → 1", "Upheld → CL-97-ERR", "Vacuum has D = 1 and M = 0, but E59 demands M > 0. A thin shell at R_c beats E59 for every D below (1−C)^−1/2."],
    ["Piecewise bound 1 − D⁻² / C[D√(1−C)]^{2(1−C)/C}", "Confirmed; sharp; proved",
     f"Exact identity ln D = ∫g dm/m. {RA['n']} random profiles, {RA['violations']} violations. Equality: thin shell (low branch); shell + constant-C envelope (high branch)."],
    ["Idrissov eq. 33 and the finite-q radii", "Confirmed (relayed formula)",
     f"Agrees with E52's independent root to {IA['max_rel_diff']:.1e} over {len(IA['grid'])} points; all six (R_crit, jump) pairs reproduced. Finite-q criterion is <b>prior art</b>."],
    ["(1+w) bound; exponent 2(1−C)/[C(1+w)]", "Confirmed; qualified",
     "Proved and attained by an anisotropic envelope. Under the DEC that envelope gives α = (1+w)/2 ≥ ½: radial pressure does not help when the DEC binds."],
    ["27π vs 108π must be reconciled", "Upheld → CL-100-ERR", "27π is a collimated-beam cross-section. Isotropic heat gives 108π. E61's caps were 4× too small."],
    ["28.6 K least visible", "Narrowed", "A local minimum only; no near-IR/optical surveys are in the model."],
    ["Do not generalise 10⁻¹⁴ s windows", "Upheld → CL-103", "Airy-core time only; useful-gain windows are 10¹⁰–10¹⁶× longer."]],
   [0.3, 0.2, 0.5])

H2("2 · The sharp mass–redshift bound (item 1; E67)")
bl("<b>Exact identity.</b> For zero radial pressure, dΦ/dr = m/[r(r−2m)]. Writing x = 2m/r and g = x/[2(1−x)], "
   "ln D = ∫g d ln m − ∫g dx/x. The second term is the exact differential of G(x) = −½ ln(1−x); it vanishes because x = 0 both "
   "at R_c and at infinity. So <b>ln D = ∫ g(x) dm/m</b> over the matter alone.",
   "<b>Sharp bound.</b> Since g increases with x, D is largest when x(m) is pointwise largest: x(m) = min(C, 2m/R_c). This gives "
   "<b>2M/R_c ≥ 1 − D⁻²</b> for D ≤ (1−C)^−1/2 (a thin shell at R_c; D is just its surface redshift), and "
   "<b>2M/R_c ≥ C[D√(1−C)]^{2(1−C)/C}</b> above. The high-branch optimum is a shell with 2m/R_c = C at R_c plus a "
   "constant-compactness envelope. E59's 'constant-C' solution implicitly contained that inner layer. Numerics reproduce "
   f"equality to 10⁻¹²; the largest random-profile excess is {RA['max_excess_lnD']:.0e} (quadrature).",
   f"<b>Physical classes.</b> For a p_r = 0 continuum, TOV gives p_t = ρx/[4(1−x)], so the DEC is exactly x ≤ 4/5. A surface layer "
   f"at the core may reach x = 0.96 (DEC) or 0.8437 (causal-stable). That lowers the minimum mass by ×{SL['DEC']['rows']['D=100']['mass_ratio']:.3f} "
   f"(DEC) and ×{SL['causal_stable']['rows']['D=100']['mass_ratio']:.3f} (causal), at every D. Later shells are less "
   "mass-efficient than the envelope (E52 map), so only the first layer helps; the exponents are unchanged.",
   f"<b>Finite density.</b> With ρ ≤ ρ_max, the sharp bound uses r(m) = (R_c³ + 3m/4πρ_max)^1/3. At ρ_max R_c² = 1 the minimum mass "
   f"is {100*(FD['C=0.8000|rho_max_Rc2=1']['D=100']['ratio']-1):.1f} % above the thin-shell value (C = 0.8), and it converges as ρ_max → ∞.")

H2("3 · Radial pressure (item 2; E67)")
bl(f"<b>Bound proved.</b> If 0 ≤ p_r ≤ wρ, then 4πr³p_r ≤ w r m′. The identity ∫m′/(r−2m)dr = ∫m/[r(r−2m)]dr holds because the "
   f"difference is −½ d ln(1 − 2m/r); verified to {e67['D_identity_max_abs_err']:.0e}. Hence ln D ≤ (1+w)∫m/[r(r−2m)]dr, as the "
   f"synthesis proposed, and M ≥ (C R_c/2)[D^{{1/(1+w)}}√(1−C)]^{{2(1−C)/C}} at high D. Random profiles: {e67['D_random_test']['n']} tested, "
   f"{e67['D_random_test']['violations']} violations.",
   "<b>Attained.</b> The self-similar envelope x = C, p_r = wρ, p_t = (1+w)²Cρ/[4(1−C)] satisfies TOV (checked numerically) and "
   "realises the exponent α = 2(1−C)/[C(1+w)]. The bound is therefore sharp in the exponent when C is fixed externally "
   "(for example by orbital stability).",
   "<b>But not under the DEC.</b> The envelope's tangential stress obeys the DEC only for C ≤ 4/(4+(1+w)²), giving "
   f"α_DEC = (1+w)/2: 0.5 (w = 0), {SS['w=0.333']['alpha_DEC']:.3f} (w = 1/3), 1.0 (w = 1). A DEC-constrained optimisation over "
   f"smooth profiles finds a gain from p_r of only +{OPT['2M/Rc=5']['gain_from_p_r']:.2f} in ln D at 2M/R_c = 5, and none at 20. "
   "<b>Conjecture (OQ-70):</b> under the DEC the exponent ½ cannot be beaten. A first coarse-grid optimisation that seemed to "
   "contradict this was a discretisation artefact, and is recorded in C14.",
   "<b>Isotropic</b> p = wρ reproduces E59-D: C = 4w/(1+6w+w²), α = (1+w)/(2w). Elastic and collisionless matter: p_r = 0 cases "
   "(E59). Comparison with the Buchdahl, Andréasson and Ivanov bounds is <b>not done</b>: those papers are unread (MSR item 26). "
   "Novelty is therefore unconfirmed.")

H2("4 · Finite-q prior art and relativistic shells (items 3–4; E68)")
r33 = IA["causal_roots"]
tb([["q = m/M", "R_crit (eq. 33)", "R_crit (E52 curvature)", "lapse jump", "matches synthesis"]] +
   [[k.split("=")[1], f"{v['R_crit_eq33']:.8f}", (f"{v['R_crit_E52_curvature']:.8f}" if v['R_crit_E52_curvature'] else "—"),
     f"{v['lapse_jump']:.5f}", "yes" if v["agree_R_1em7"] and v["agree_j_1em5"] else "no"] for k, v in r33.items()],
   [0.12, 0.22, 0.24, 0.18, 0.24])
bl(f"<b>Exact surface stress.</b> For a shell with a flat interior, p/σ = {SST['C=0.6667']['p_over_sigma']:.3f} at C = 2/3 "
   f"(the Newtonian C/8 gives 0.083) and {SST['C=0.8437']['p_over_sigma']:.3f} at the causal-stable radius.",
   "<b>Local relativistic dispersion.</b> The transverse equation in the shell's frame is σξ̈ + p∇²ξ + κ_b∇⁴ξ = 0, so "
   "ω² = (κ_b k⁴ − p k²)/σ. A fluid shell (κ_b = 0) with positive surface pressure is unstable at every short wavelength. This is "
   "the local form of the relayed PSP/YBP instability, and shear modulus does not enter.",
   f"<b>Elastic estimate.</b> Plate theory with causal stiffness (c_L ≤ c) and E60's Newtonian global coefficient gives, at C = 2/3, "
   f"h/R ≥ {EL['C=0.6667']['rows']['cL=1c']['h_over_R_min']:.2f} and an in-plane prestrain ≥ {100*EL['C=0.6667']['rows']['cL=1c']['prestrain']:.0f} %. "
   f"At C = 1/3 the figures are {EL['C=0.3333']['rows']['cL=1c']['h_over_R_min']:.2f} and {100*EL['C=0.3333']['rows']['cL=1c']['prestrain']:.0f} %. "
   "<b>No thin, linear-elastic layer can stabilise a strongly relativistic shell.</b> Stabilisation needs thick, near-causally "
   "stiff matter, which is the continuum problem of §2–3. The global ℓ ≥ 2 relativistic elastic analysis is not done (OQ-71).")

H2("5 · Capture normalisation (item 5; E69)")
tb([["Coefficient", "Physical definition", "Use"],
    ["27π M²", f"Projected cross-section (b_c = √27 M; orbit integration {e69['A_b_crit']['cross_section_over_pi']:.6f}π)", "Collimated beam: P = F·27πM²"],
    ["108π M²", f"Isotropic radiation thermal at T∞ (Class I); étendue 108π²M² (MC {e69['B_etendue']['G_mc_over_pi2']:.2f}π²)", "Heat sink: P = 108πσT∞⁴M²"],
    ["112π M²", "Static emitters at local T ≤ T outside the horizon (Class I + Class II 4π)", "Supremum (P01); not an engineering value"],
    ["95.83π M²", "Kerr a = 0.998, isotropic Class I (4⟨A_shadow⟩)", "Rotating sink"]],
   [0.15, 0.55, 0.3])
bl("<b>Definitions.</b> All four are distant (Killing) energy per distant time. A static observer at r sees energies and rates "
   "each blueshifted by (1−2M/r)^−1/2. Class I bounds use the temperature seen at infinity, T∞ = T_loc√(1−2M/r). Negative "
   "Killing-energy deposits occur only in the ergoregion; they are the superradiant channel, not waste heat. Geometric optics "
   "holds: Mω ≥ 5×10⁷ for 3–300 K heat at ≥ 10 M⊙.",
   f"<b>Erratum CL-100-ERR.</b> E61 and E62 used 27π for isotropic heat. Correct caps are 4× larger and T_min is lower by √2. For "
   f"10²⁶ W the minimum temperature is {g(CAP['10 Msun|schw_108pi']['Tmin_K_for_1e26W'])} K (10 M⊙), "
   f"{CAP['4e6 Msun|schw_108pi']['Tmin_K_for_1e26W']:.0f} K (4×10⁶ M⊙) and {CAP['1e10 Msun|schw_108pi']['Tmin_K_for_1e26W']:.1f} K "
   "(10¹⁰ M⊙). E62's qualitative verdicts are unchanged.")

H2("6 · Specialised industrial networks (item 6; E70)")
bl("<b>Heat cannot be shipped; work can.</b> A sink hole accepts at most 108πσT⁴M² at temperature T. Specialisation therefore "
   "means beaming work to consumers sited where rejection is cheap. Four ledgers were compared per unit of useful work: "
   "co-located with radiators; heat dumped into the producer; work beamed to a sink hole; work beamed to cold space.",
   f"<b>Verdict.</b> At a = 0.998, dumping heat into the producer costs {K70['a=0.998']['k_isotropic']:.1f} J of reservoir per J. "
   "Beaming costs a factor 1/η_link in reservoir, plus link apertures. Specialisation <b>reduces</b> total cost only when "
   "co-location is physically blocked (hot sites such as an AGN sky, where 300 K radiators cannot work) or when the producer "
   "reservoir is the binding resource. Otherwise it <b>transfers</b> cost.",
   f"<b>Sink hubs.</b> A 10⁹ M⊙ hole accepts {g(HUB['Ms=1e+09|Tr=300']['cap_W'])} W at 300 K, i.e. {g(HUB['Ms=1e+09|Tr=300']['consumers_of_1e26W'])} "
   f"consumers of 10²⁶ W. A 4×10⁶ M⊙ hole accepts only {HUB['Ms=4e+06|Tr=300']['consumers_of_1e26W']:.2f} of one.",
   f"<b>Spin is a stock, but renewable at a price.</b> Restoring J by ISCO accretion needs "
   f"{SP['a=0.998|reversible (l = 1/Omega_H)']['rest_mass_accreted_per_unit_extracted']:.2f} rest-mass units per unit extracted "
   f"(reversible) or {SP['a=0.998|BZ-like (Omega_F = Omega_H/2)']['rest_mass_accreted_per_unit_extracted']:.2f} (BZ-like). If the "
   f"accretion light is also harvested, the spin-equilibrium cycle converts ≤ {SP['a=0.998|reversible (l = 1/Omega_H)']['cycle_efficiency']:.2f} "
   f"(reversible) or {SP['a=0.998|BZ-like (Omega_F = Omega_H/2)']['cycle_efficiency']:.2f} (BZ-like) of rest mass at a = 0.998. "
   "Accretion alone gives 0.32. These are idealised upper bounds; energy and area bookkeeping are checked by tests. Literature "
   "comparison is needed (OQ-73).",
   "<b>Reliability.</b> N−1 redundancy costs an overbuild of K/(K−1). Orbital-stability and degradation terms are qualitative only.")

H2("7 · Thermal observability economics (item 7; E71)")
bl("<b>Refrigeration theorem.</b> Computing at T_c < T_r and pumping heat to T_r (Carnot) deposits exactly kT_r ln 2 per erased "
   "bit at the radiator. Bit cost is set by the <b>rejection temperature</b>; refrigeration never helps.",
   f"<b>Is 29 K still optimal?</b> Only with sub-mm coverage, and only within the band the model covers (≤ 1000 K). At fixed power the "
   f"optimum stays at {TB['T_opt_K']:.1f} K, but it costs ×{g(TB['mass_premium_vs_300K'])} in radiator mass for a "
   f"{TB['d_ratio_300K_over_opt']:.1f}× shorter detection distance. At a fixed Landauer bit rate the optimum is also "
   f"{TC['T_opt_K']:.1f} K: d = {TC['d_pc']:.0f} pc against {TC['d_pc_at_300K']:.0f} pc at 300 K, for "
   f"×{TC['radiator_mass_kg']/TC['radiator_mass_kg_at_300K']:.0f} mass. With MIR or MIR+FIR coverage alone, colder always wins.",
   "<b>Model gap.</b> E63 has no near-IR or optical survey limits, so radiators above ~1000 K look artificially hidden. The 28.6 K "
   "minimum is local (CL-102-NARROW). All sources are synthetic: this is a sensitivity study, not an exclusion (OQ-72).")

H2("8 · Communication (item 8; E72)")
tb([["Hole, node radius", "E64 (Airy core, 1 μm)", "Gain ≥ 10 window", "Gain ≥ 100", "Weak field"]] +
   [[k.replace("|", ", "), g(e72["A_E64_reproduction"][k]["E64_alignment_s"]), g(v["window_s_mu>=10"]) + " s", g(v["window_s_mu>=100"]) + " s",
     "yes" if v["weak_field_ok"] else "no (indicative)"] for k, v in GW.items()],
   [0.24, 0.2, 0.2, 0.18, 0.18])
bl("<b>Audit.</b> E64's 10⁻¹⁴–10⁻¹³ s is the time a moving receiver spends inside the 1 μm diffraction core (∝ λ). Useful "
   "geometric-optics gain lasts 10¹⁰–10¹⁶× longer. Two nodes on the same circular orbit at opposite phase stay aligned "
   "indefinitely, so the E64 verdict does not generalise.",
   f"<b>Other lenses.</b> A 0.6 M⊙ white dwarf has its focal line from {OL['white dwarf 0.6 Msun']['z_min_AU']:.3f} AU, with gain "
   f"{g(OL['white dwarf 0.6 Msun']['gain_1um'])} at 1 μm; the Sun's starts at 548 AU. An M dwarf focuses from {OL['M dwarf 0.1 Msun']['z_min_AU']:.0f} AU. "
   "Plasma and magnetospheres are not modelled (OQ-75).",
   f"<b>Multi-target.</b> One SGL craft per target beats an equal-area array below ~{g(e72['E_multi_target']['crossover_N_targets'])} targets. "
   "Thermal load, drag and GW decay for orbiting relays are in E65; radiation damage is not modelled.")

H2("9 · Cosmology: bounce mechanisms (item 9; E73)")
tb([["Mechanism", "Dust (w = 0)", "Radiation (w = 1/3)", "Stiff (w = 1)"],
    ["Einstein–Cartan torsion (∝ a⁻⁶ for all w)", "fine-tuned (S < B)", "fine-tuned (S < B)", "fine-tuned (B > 1 + S)"],
    ["ρ²-type correction (LQC isotropic, braneworld)", "fine-tuned (S < ρ0/ρ_c)", "<b>generic</b>", "<b>generic</b>"],
    ["LQC Bianchi I effective (recalled)", "generic", "generic", "generic"]],
   [0.4, 0.2, 0.2, 0.2])
bl("<b>Scaling argument, checked on a grid.</b> Shear grows as a⁻⁶. EC torsion (∝ n²) also scales as a⁻⁶ for every equation of "
   "state, so it is always fine-tuned. A ρ² correction scales as a^{−6(1+w)}, so it dominates shear for any w > 0. If the collapsing "
   "interior is relativistically hot at bounce density, a ρ²-type mechanism survives anisotropy where EC does not.",
   "<b>DNUM vs its realisations.</b> EC's failure does not exclude the nested-universe hypothesis. The decisive open questions are "
   "the interior's state at bounce density and mass inflation (OQ-74). The relativistic spin → shear derivation is still open (OQ-68).")

H2("10 · Foundational cost relations (item 10; exploratory)")
tb([["Trade-off", "Quantitative relation (this programme)", "Invariant behind it"],
    ["Mass – time", "ln D ≤ (1+w) g(C) ln(M/M*) + const; α = ½ (DEC, p_r = 0)", "TOV lapse integral; ∫g dx/x exact"],
    ["Energy – entropy", "d(M − M_irr)/dE = 1 − (1 − Ω_H l)/(4κM_irr)", "First law; area theorem"],
    ["Capture – temperature", "P ≤ 108π σT⁴M²", "Radiance (Liouville) invariance"],
    ["Computation – resources", "heat ≥ kT_r ln 2 per bit at the rejection temperature", "Landauer + Carnot"],
    ["Concealment – cost", "area ∝ (T⁴ − T_bg⁴)⁻¹; d(T) set by survey coverage", "Stefan–Boltzmann; survey selection"],
    ["Compactness – stability", "p/σ → 1 at x = 0.96; stabilising strain ≳ (p/σ)(c/c_L)²", "Israel junction; causality"]],
   [0.2, 0.48, 0.32])
Pp("Each cost is bounded below by an invariance or conservation law. Gravity can move a cost between ledgers (reservoir, "
   "radiator area, mass, visibility), but none of these bounds is evaded. That is the operational meaning of “redistributes "
   "but rarely eliminates”. A unifying framework is open (OQ-76).")

H2("11 · Classification, blocked items and next steps")
tb([["Result", "Class"],
    ["Finite-q radial criterion; fluid-shell instability; capture coefficients; Landauer–Carnot rule", "established / reproduced"],
    ["Sharp piecewise bound and equality cases; (1+w) bound and attaining envelope", "verified; novelty unconfirmed"],
    ["DEC exponent ½ with radial pressure", "conjecture (numerical support)"],
    ["Elastic requirements; spin-equilibrium cycle bound", "exploratory / idealised"],
    ["Network ledgers; lens windows; compact-object lenses", "conditional"],
    ["Thermal Pareto fronts", "model-dependent (synthetic)"],
    ["Bounce-class table", "reproduced in form; literature check needed"]],
   [0.72, 0.28])
bl("<b>Blocked (item 11):</b> every paper text (arXiv HTTP 000); WORK datasets and Addendum D, which are not in the repository; "
   "near-IR and optical survey limits. Identifiers are in <i>SHARED/MISSING_SOURCES_REQUEST.md</i> items 24–29. Enabling arXiv and "
   "VizieR/IRSA in the environment's network settings needs the user's action.",
   "<b>Next:</b> prove α_DEC = ½ (OQ-70); global relativistic elastic perturbations (OQ-71); add near-IR/optical limits (OQ-72); "
   "relativistic spin → shear and the interior state at bounce (OQ-68, OQ-74).",
   "<b>No submission without explicit authorisation.</b>")
# ---------------------------------------------------------------- render
import re
from PIL import Image as PILImage

TITLE = "CLAUDE-DNUM Checkpoint 14"
SUBT = "Directive 19: generalized physical bounds, structural stability and industrial specialization · December 5, 2026 · CLAUDE-DNUM computational verification layer"


def build_pdf(path):
    doc = BaseDocTemplate(path, pagesize=letter, leftMargin=0.8 * inch, rightMargin=0.8 * inch, topMargin=0.75 * inch,
                          bottomMargin=0.8 * inch, title=TITLE, author="CLAUDE-DNUM",
                          subject="CLAUDE-DNUM CP14")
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
         "> Generated by `REPORTS/build_cp14_pdf.py` from the same content as the PDF.", ""]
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
    build_pdf(os.path.join(out, "CLAUDE-DNUM_Checkpoint_14.pdf"))
    build_md(os.path.join(out, "CLAUDE-DNUM-CP14.md"))
    print("wrote", out)
