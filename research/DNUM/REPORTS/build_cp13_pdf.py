"""Build REPORTS/CLAUDE-DNUM_Checkpoint_13.pdf and CLAUDE-DNUM-CP13.md. Headline numbers are read from DATA/E59–E66 JSON."""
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
    c.drawRightString(7.7 * inch, 10.62 * inch, "CHECKPOINT 13 / DECEMBER 5, 2026")
    c.setStrokeColor(RULE); c.setLineWidth(0.5); c.line(0.8 * inch, 10.55 * inch, 7.7 * inch, 10.55 * inch)
    c.drawString(0.8 * inch, 0.55 * inch, "Directive 18: gravitational architecture, physical scaling, foundational constraints")
    c.drawRightString(7.7 * inch, 0.55 * inch, str(doc.page))
    c.restoreState()


def sci(x, d=2):
    m, e = f"{x:.{d}e}".split("e")
    sup = str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{m}×10{sup}"

# ---------------------------------------------------------------- content
e59, e60, e61, e62 = D("E59_cavity_scaling_law.json"), D("E60_nonradial_shell_stability.json"), D("E61_energy_ledger_reconciliation.json"), D("E62_specialised_networks.json")
e63, e64, e65, e66 = D("E63_thermal_blind_spots.json"), D("E64_lens_communication.json"), D("E65_orbit_domains_placement.json"), D("E66_shear_suppression.json")
W = 6.9 * inch
B = []
def H2(t): B.append(("h2", t))
def H3(t): B.append(("h3", t))
def Pp(t): B.append(("p", t))
def bl(*i): B.append(("bul", list(i)))
def tb(rows, fr): B.append(("tbl", rows, [W * f for f in fr]))
def fig(f, c): B.append(("fig", f, c, 0.95))
def g(x, d=2):
    return sci(x, d - 1) if (abs(x) >= 1e3 or (x != 0 and abs(x) < 1e-2)) else f"{x:.{d}g}"

BB = e59["B_E52_vs_bound"]
def rat(k): return [BB[f"{k}|D={Dv}"]["ratio_E52_over_bound"] for Dv in (10, 100, 1000)]
def mb(k, Dv): return BB[f"{k}|D={Dv}"]["M_bound_Msun"]
CL = e59["A_q_to_1"]
lastC = {k: CL[k][-1]["C"] for k in ("DEC", "causal_stable", "collisionless")}
AF = e60["A_fluid_single"]; MR = e60["B_min_rigidity"]; SS = e60["B_solid_shell"]
CE = e61["A_E53_correction"]; PEN = e61["C_penalty"]["a=0.998"]; ET = e61["D_etendue_cap"]
Q1 = e62["Q1_reservoir_fraction_used_1Gyr"]["10 Msun|Pu=1e+30"]; Q3 = e62["Q3_hot_sky"]
BS = e63["A_blind_spots"]; SB = e63["B_sigma_beta"]
SG = e64["A_sgl_gain"]["lambda=1e-06|z=650AU|rho_a=0.5"]; MM = e64["B_matched_mass"]["lambda=1e-06|z=650AU|rho_a=0.5|mu=1.0|t=25yr"]
DOM = e65["A_domains"]; PL = e65["B_placement"]; FL = e65["A_domains"]["E55_domain_flags"]
nout = sum(1 for v in FL.values() if v["outside_bound_domain"])
FIT = e66["A_fit"]; BV = e66["B_viscous"]

Pp("<b>Inputs.</b> The DNUM collective synthesis of CP12 and Directive 18, archived in "
   "<i>NEON/DIRECTIVES/DNUM-Collective-Synthesis-CP12_and_Directive-18.md</i>. <b>Executed:</b> eight experiments "
   "(E59–E66), 17 new regression tests (all 70 pass), an audit of the synthesis (C13), three errata, one reclassification and one "
   "domain note. <b>Source caveat:</b> the synthesis relays sections of Idrissov 2026, Reiss &amp; Feng and four non-radial "
   "shell papers. None could be read here: arXiv and the astronomical archives return HTTP 000, and the delegated fetch was "
   "refused by the session's permission system (not worked around). Statements resting on those texts are marked "
   "<i>relayed</i>. Full audit: <i>CLAUDE/COUNTEREXAMPLES/C13_synthesis_CP12_audit.md</i>.")

fig("CLAUDE-DNUM-CP13_overview.png",
    "Figure 1. (a) E59 mass–redshift bound for a 1 m core (lines) and E52 stacks (dots). (b) E60 non-radial growth rates of "
    "fluid shells. (c) E61 heat-deposition penalty at a = 0.998 against the deposit's specific angular momentum. (d) E63 "
    "detection distance of a 10²⁶ W radiator by survey set and Galactic-plane confusion factor.")

H2("1 · Synthesis audit, errata and reclassification")
tb([["Synthesis statement", "Verdict", "Result"],
    ["Idrissov R_crit = 2.3703931 GM/c²", "Confirmed numerically; text relayed",
     f"Ours: {e59['idrissov_check_R_crit_q0']:.10f}. CL-72 reclassified as <b>reproduced prior work</b>. Eqs. 27–33 unread (OQ-62)."],
    ["Fluid thin shells are non-radially unstable (four papers)", "Confirmed (Newtonian); papers relayed",
     "E60: every ℓ ≥ 2 grows for all tested M_c/m and κ (§3)."],
    ["Scaling M ∝ D^{2(1−C)/C}, exponents 0.5 / 1 / 4", "Confirmed and proved (p_r = 0)", "E59 theorem with coefficient (§2)."],
    ["E53 should use 0.304 → 40.3 M⊕, 43×", "Upheld → CL-87-ERR",
     f"{CE['fuel_binding_Mearth']:.2f} → <b>{CE['fuel_escaping_Mearth']:.2f} M⊕</b>; {CE['advantage_vs_fusion_binding']:.1f}× → <b>{CE['advantage_vs_fusion_escaping']:.1f}×</b>. E49-B repeated the same error (18 → 19 M⊕; CL-79-ERR2)."],
    ["Specialised producer and sink holes", "Narrowed", "Fixed factor 11.5; binds only for stellar-mass reservoirs at ~10³⁰ W (§5)."],
    ["Blind spot near 30 K", "Confirmed, coverage-dependent", f"{BS['P=1e+26|fplane=1|MIR+FIR+submm']['T_blind']:.1f} K with MIR+FIR+sub-mm only (§6)."],
    ["Spin → shear should be derived", "Upheld → CL-96-ERR", f"Σ = {FIT['coefficient']:.2f} a*^{FIT['exponent']:.2f}; E58's a*² was the vorticity (§9)."],
    ["Reiss &amp; Feng precedence", "Accepted as relayed", "Broad novelty frozen; only specific computed results may be claimed after reading."]],
   [0.3, 0.2, 0.5])

H2("2 · Cavity mass–redshift theorem (item 3; E59)")
bl("<b>Statement.</b> For static matter with zero radial pressure and compactness 2m/r ≤ C outside a flat core of radius R_c, "
   "ln D = ∫g(x) d ln m − ∫g dx/x with g = x/(2(1−x)). This gives "
   "<b>M ≥ (C R_c/2)[D√(1−C)]^{2(1−C)/C}</b>. Constant compactness (ρ = C/8πr², p_t/ρ = C/4(1−C)) saturates the bound, which "
   f"was checked numerically: at C = 2/3 and R_out/R_c = 1000, M/R_c = {e59['C_continuum']['C=0.6667|Rout/Rc=1000']['M_over_Rc']:.1f} against the bound "
   f"{e59['C_continuum']['C=0.6667|Rout/Rc=1000']['bound_M_over_Rc']:.1f}. A ramp profile lies above the bound (×2.0).",
   f"<b>Limits.</b> The q → 1 limits of the E52 shell maps give C = {lastC['DEC']:.4f} (DEC), {lastC['causal_stable']:.4f} (causal) "
   f"and {CL['collisionless'][-2]['C']:.4f} (collisionless, q = {CL['collisionless'][-2]['q']}; the q = 0.999 point, {lastC['collisionless']:.3f}, is not converged). These approach 4/5 (DEC), 2/3 "
   "(null tangential orbits) and 1/3 (stable circular orbits), so the exponents tend to 0.5, 1 and 4.",
   f"<b>Discrete stacks are near-optimal.</b> E52 masses exceed the bound by {min(rat('DEC')):.2f}–{max(rat('DEC')):.2f}× (DEC), "
   f"{min(rat('causal_stable')):.2f}–{max(rat('causal_stable')):.2f}× (causal) and {min(rat('collisionless')):.1f}–{max(rat('collisionless')):.1f}× "
   f"(collisionless). Bound masses for a 1 m core at D = 10 / 100 / 1000: causal {g(mb('causal_stable',10))} / {g(mb('causal_stable',100))} / "
   f"{g(mb('causal_stable',1000))} M⊙; collisionless {g(mb('collisionless',10))} / {g(mb('collisionless',100))} / {g(mb('collisionless',1000))} M⊙.",
   "<b>Scope.</b> The theorem is proved only for p_r = 0. An isotropic singular fluid with p = wρ gives C = 4w/(1+6w+w²); the stiff "
   "case (C = 1/2) also has exponent 1, with a different coefficient (OQ-64). Buchdahl and Andréasson-type bounds are recalled, not re-read.")

H2("3 · Non-radial stability of shells (item 2; E60)")
bl("<b>Model.</b> A Newtonian self-gravitating membrane with surface tension s, compressibility κ, shear modulus μ and bending "
   "rigidity κ_b, perturbed in Y_ℓm. Validations: ℓ = 0 is stable iff κ > 3/2, and ℓ = 1 has an exact translation zero mode for "
   "1, 2 and 3 nested shells.",
   f"<b>Fluid shells always buckle.</b> Every ℓ ≥ 2 is unstable. Growth² at ℓ = 30 is {AF['Mc/m=0.0|kappa=2.0']['max_growth2']:.0f}, "
   f"{AF['Mc/m=1.0|kappa=2.0']['max_growth2']:.0f} and {AF['Mc/m=10.0|kappa=2.0']['max_growth2']:.0f} G m/R³ for M_c/m = 0, 1 and 10. "
   "This agrees with the relayed relativistic literature.",
   f"<b>What stabilises.</b> Shear modulus alone: never. Bending alone: κ_b ≥ {MR['kb|Mc/m=0.0|kappa=2']:.3f} P R² (κ = 2), falling to "
   f"{MR['kb|Mc/m=0|kappa=10000']:.3f} P R² at large κ. A solid shell of strain ε needs h/R ≥ {SS['eps=0.1']['h_over_R_min']:.3f}, "
   f"{SS['eps=0.01']['h_over_R_min']:.4f} and {SS['eps=0.001']['h_over_R_min']:.5f} at ε = 0.1, 0.01 and 0.001. That is 1.5–2.0 ε, against "
   "Zoelly's 1.65 ε (recalled).",
   "<b>No Birkhoff beyond ℓ = 0.</b> Off-diagonal blocks between shells vanish only for ℓ = 0, so layered cavities couple tidally "
   "for ℓ ≥ 1. E52's decoupling does not extend. A relativistic estimate of the strain needed, ε ≳ (C/8)(c/c_L)² (≈ 8 % at "
   "C = 2/3 for c_L = c), is exploratory and not computed (OQ-63).")

H2("4 · Energy ledger: binding vs escaping, penalty and étendue (item 5; E61)")
tb([["Experiment", "Efficiency used", "Verdict"]] + [[k, v.split(" — ")[0] if " — " in v else v, ("correct" if "correct" in v else "erratum")] for k, v in e61["A_audit"].items()],
   [0.15, 0.65, 0.2])
bl(f"<b>Heat-deposition penalty.</b> d(M − M_irr)/dE = 1 − (1 − Ω_H l)/(4κM_irr). At a = 0.998 it is {PEN['l0_isotropic_or_polar']:.2f} for "
   f"l = 0, {PEN['photons_equatorial_beam_mean']:.1f} for an equatorial beam (mean ξ = {PEN['mean_xi']:.2f}), {PEN['photons_retrograde_grazing']:.1f} "
   f"for retrograde grazing photons, +{PEN['photons_prograde_grazing']:.2f} for prograde grazing photons and +{PEN['matter_from_rest_prograde_marginal']:.2f} "
   f"for prograde marginal matter. It is reversible only at l = 1/Ω_H = {PEN['reversible_threshold_l']:.2f}.",
   f"<b>Étendue cap.</b> Radiance invariance gives P ≤ σT⁴·27πM² for heat that is thermal at T. Disposing of 10²⁶ W needs "
   f"T ≥ {g(ET['10 Msun']['Tmin_K_for_1e+26W'])} K (10 M⊙), {ET['4e6 Msun']['Tmin_K_for_1e+26W']:.0f} K (4×10⁶ M⊙) and "
   f"{ET['1e10 Msun']['Tmin_K_for_1e+26W']:.1f} K (10¹⁰ M⊙).")

H2("5 · Specialised gravitational networks (item 4; E62)")
bl(f"<b>Separation buys a fixed factor.</b> Sending heat to a separate hole raises the producer's reservoir lifetime by "
   f"{Q1['lifetime_gain_from_separation']:.1f}× at a = 0.998. For 10 M⊙ at 10³⁰ W over 1 Gyr, drawdown is {100*Q1['same_hole']:.0f} % "
   f"(same hole) against {100*Q1['separate_sink']:.0f} % (separate). SMBH producers never bind.",
   "<b>A hole is just a cold patch of sky.</b> Under a cold sky, a hole sink is equivalent to a radiator at the same T_min. "
   f"Under a hot sky it helps: in the central parsec at T_r = 30 K, space rejection is impossible; at 100 K the gain is "
   f"{Q3['central parsec|Tr=100']['advantage']:.2f}×.",
   "<b>Verdict.</b> Specialisation changes where costs fall (reservoir, radiator area, pumping work). In cold environments it "
   "does not reduce radiator area or entropy production. Power links need 538 m apertures at 1 AU and 2.4×10⁵ m at 1 pc "
   "(1 μm, 90 % capture). Hole growth by accretion is negligible.")

H2("6 · Thermal blind spots (item 6; E63)")
r = lambda f: BS[f"P=1e+26|fplane={f}|MIR+FIR+submm"]["dmax_at_blind_pc"]
bl(f"<b>The blind spot depends on survey coverage.</b> With MIR+FIR+sub-mm, the least-visible temperature is "
   f"{BS['P=1e+26|fplane=1|MIR+FIR+submm']['T_blind']:.1f} K, at d_max = {r(1):.0f} / {r(3):.0f} / {r(10):.0f} pc for plane "
   "factors 1 / 3 / 10 (10²⁶ W). With MIR or MIR+FIR only, the coldest radiators are least visible and there is no intermediate minimum.",
   f"<b>Dust degeneracy.</b> The β uncertainty at 30 K is {SB['T=30']['MIR+FIR+submm']:.3f} with the full set and "
   f"{SB['T=30']['MIR+FIR']:.2f} without sub-mm. At 5 K it is {SB['T=5']['MIR+FIR+submm']:.2f} even with sub-mm.",
   f"<b>Cost.</b> Local area per watt is {g(e63['C_cost_area_per_W_local']['T=30'])} m²/W at 30 K against "
   f"{g(e63['C_cost_area_per_W_local']['T=300'])} at 300 K. Hiding at 30 K costs ~10⁴× the radiator area. "
   "Survey beams are recalled, and the sources are synthetic. <b>No census claim.</b>")

H2("7 · Gravitational-lens communication (item 7; E64)")
bl(f"<b>SGL.</b> Peak gain {g(SG['G_peak'])}. The aperture-averaged gain for a 1 m aperture at 650 AU is {g(SG['G_avg'])} "
   f"(4√(2r_s z)/ρ_a), with a {100*SG['rho0_m']:.1f} cm spot. That is equivalent to {g(SG['equivalent_area_m2'])} m² of collecting area, "
   f"a ~{g(MM['mass_advantage'])}× mass advantage at 1 kg/m² — for <b>one fixed target</b>.",
   "<b>Limits.</b> Coronal refraction exceeds half the gravitational bending at the limb for λ ≳ 2 mm (≳ 10 cm at 2 R⊙). The focal "
   "line drifts 5–49 m/s with target proper motion, plus 6.6 m/s per year of solar reflex.",
   "<b>Hole-orbiting nodes.</b> Alignments last 10⁻¹⁴–10⁻¹³ s per orbit, so this is not a link architecture.")

H2("8 · Orbit domains and placement (item 8; E65)")
tb([["Spin", "D_isco", "D_mb", "Placement mass ratio (ISCO)", "Energy to dispose (1 − E)"]] +
   [[a, f"{DOM['a='+a]['D_isco']:.3f}", f"{DOM['a='+a]['D_mb']:.3f}", f"{PL['a='+a+'|isco']['mass_ratio']:.3f}", f"{PL['a='+a+'|isco']['energy_to_dispose_mc2']:.3f} mc²"] for a in ("0.0", "0.9", "0.998")],
   [0.12, 0.14, 0.14, 0.3, 0.3])
bl(f"<b>Domain note (CL-92).</b> {nout} of {len(FL)} E55 D_max entries exceed D_mb, which puts them in the unbound-unstable domain (E > 1). "
   "There, a disturbance means escape rather than decay. The entries are kept and the bound-domain caps recorded beside them.",
   "<b>Disturbances.</b> Drag costs 0.47 to 4.7×10⁴ km/s per proper year across the tested A/m and densities. GW decay takes ≥ 1.6×10¹⁸ yr. "
   "Thermal load dominates: T_eq near Sgr A* is 2300–5060 K (L = 10²⁹ W recalled), and 4–9×10⁵ K near bright AGN.")

H2("9 · Shear suppression in EC collapse (item 9; E66)")
bl(f"<b>Derived spin → shear.</b> For a Newtonian rotating dust spheroid with Chandrasekhar index symbols, Σ(2M) = "
   f"{FIT['coefficient']:.2f} a*^{FIT['exponent']:.2f} (fit for a* = 10⁻⁶–10⁻⁴). The vorticity ratio is ≈ 0.52 a*². E58's Σ ~ a*² was the vorticity.",
   f"<b>Corrected bound (CL-96-ERR).</b> Without damping, a bounce needs a* < {g(BV['10 Msun|a*_max_no_damping'])} (10 M⊙), "
   f"{g(BV['4e6 Msun|a*_max_no_damping'])} (4×10⁶ M⊙) and {g(BV['1e9 Msun|a*_max_no_damping'])} (10⁹ M⊙). This replaces 10⁻²¹–10⁻²⁹. "
   "The EC bounce is still fine-tuned against rotation, but less severely.",
   f"<b>Damping routes.</b> Viscosity needs Knudsen ≈ 0.5–0.8 sustained over {BV['10 Msun|a*=0.1']['efolds_N']:.0f}–{BV['1e9 Msun|a*=0.1']['efolds_N']:.0f} "
   f"e-folds, where hydrodynamics fails. Particle production reaches {g(e66['C_particle_production']['ratio'])} of the matter density "
   "at the bounce. LQC (recalled) bounces generically.")

H2("10 · Classification, blocked items and next steps")
tb([["Result", "Class"],
    ["Single-shell R_crit; fluid-shell buckling; Zoelly scale; SGL gain; Kerr ISCO / r_mb", "established / reproduced"],
    ["Mass–redshift theorem (p_r = 0); penalty function and étendue cap; Σ ∝ a*⁴ (Newtonian)", "verified original (in stated models)"],
    ["Specialisation factor; placement costs; matched budgets", "conditional"],
    ["28.6 K blind spot; σ_β", "model-dependent (synthetic sources, real limits)"],
    ["Relativistic strain estimate; viscous Knudsen requirement", "exploratory"]],
   [0.72, 0.28])
bl("<b>Blocked (item 11):</b> full texts of Idrissov, Reiss &amp; Feng and the non-radial papers; WORK datasets and Addendum D, "
   "which are not in the repository; real survey catalogues. Exact identifiers are in <i>SHARED/MISSING_SOURCES_REQUEST.md</i> items 18–23. "
   "Enabling arXiv and VizieR/IRSA in the environment's network settings needs the user's action.",
   "<b>Next:</b> read Idrissov eqs. 27–33 (OQ-62); relativistic non-radial stability (OQ-63); a theorem with radial pressure "
   "(OQ-64); real-catalogue blind-spot test (OQ-66); relativistic spin → shear (OQ-68).",
   "<b>No submission without explicit authorisation.</b>")
# ---------------------------------------------------------------- render
import re
from PIL import Image as PILImage

TITLE = "CLAUDE-DNUM Checkpoint 13"
SUBT = "Directive 18: gravitational architecture, physical scaling and foundational constraints · December 5, 2026 · CLAUDE-DNUM computational verification layer"


def build_pdf(path):
    doc = BaseDocTemplate(path, pagesize=letter, leftMargin=0.8 * inch, rightMargin=0.8 * inch, topMargin=0.75 * inch,
                          bottomMargin=0.8 * inch, title=TITLE, author="CLAUDE-DNUM",
                          subject="CLAUDE-DNUM CP13")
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
         "> Generated by `REPORTS/build_cp13_pdf.py` from the same content as the PDF.", ""]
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
    build_pdf(os.path.join(out, "CLAUDE-DNUM_Checkpoint_13.pdf"))
    build_md(os.path.join(out, "CLAUDE-DNUM-CP13.md"))
    print("wrote", out)
