"""Build REPORTS/CLAUDE-DNUM_Checkpoint_12.pdf and CLAUDE-DNUM-CP12.md. Headline numbers are read from DATA/E52–E58 JSON."""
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
    c.drawRightString(7.7 * inch, 10.62 * inch, "CHECKPOINT 12 / DECEMBER 5, 2026")
    c.setStrokeColor(RULE); c.setLineWidth(0.5); c.line(0.8 * inch, 10.55 * inch, 7.7 * inch, 10.55 * inch)
    c.drawString(0.8 * inch, 0.55 * inch, "Directive 17: collective stability, integrated infrastructure, falsifiability")
    c.drawRightString(7.7 * inch, 0.55 * inch, str(doc.page))
    c.restoreState()


def sci(x, d=2):
    m, e = f"{x:.{d}e}".split("e")
    sup = str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{m}×10{sup}"

# ---------------------------------------------------------------- content
e52, e53, e54 = D("E52_layered_cavity_stability.json"), D("E53_integrated_infrastructure.json"), D("E54_cold_waste_heat.json")
e55, e56, e57, e58 = D("E55_nonlinear_orbit_control.json"), D("E56_gravitational_information_processing.json"), D("E57_extraction_cycle.json"), D("E58_anisotropic_ec_collapse.json")
W = 6.9 * inch
B = []
def H2(t): B.append(("h2", t))
def H3(t): B.append(("h3", t))
def Pp(t): B.append(("p", t))
def bl(*i): B.append(("bul", list(i)))
def tb(rows, fr): B.append(("tbl", rows, [W * f for f in fr]))
def fig(f, c): B.append(("fig", f, c, 0.95))
A52 = e52["A_per_shell"]; S52 = e52["B_stack"]; C52 = e52["C_mass_for_1m_core"]
MO = e53["matched_output"]; A54 = e54["A_radiation_floor"]; C54 = e54["C_observability"]; T54 = e54["B_optimal_T_star"]
A55 = e55["A_spectrum"]; L55 = e55["D_lifecycle"]; F55 = e55["B_fault"]["rows"]; R55 = e55["B_recovery"]
A56 = e56["A_echo_delay"]; C56 = e56["C_lens_gain"]
P57 = e57["A_penrose"]; H57 = e57["C_entropy_sink"]; B58 = e58["B_physical_thresholds"]
def j(q, c): return A52[f"q={q}"][c]["j"]
def pen(a): return max(r["eta_max"] for r in P57[f"a={a}"] if r.get("eta_max") is not None)
def m52(c, Dv): return C52[f"{c}|D={Dv}"]["M_total_Msun"]
def dm(spin, M, T, s): return L55[f"{spin}|{M}|T={T}yr|sigma={s}m"]["D_max_unstable_orbit"]
def g(x): return sci(x, 1) if (x >= 1e3 or x < 1e-2) else f"{x:.2g}"

Pp("<b>Inputs.</b> The DNUM collective synthesis of CP11 and Directive 17, archived in "
   "<i>NEON/DIRECTIVES/DNUM-Collective-Synthesis-CP11_and_Directive-17.md</i>. <b>Executed:</b> seven experiments "
   "(E52–E58), 16 new regression tests (all 53 pass), an audit of every number and concern in the synthesis (C12), two errata "
   "and an extended missing-sources request. <b>Not executed:</b> item 3 (real catalogues), because every astronomical archive "
   "is blocked by the network policy, and item 10 (full texts), because the fetch path was refused by the session's permission "
   "system and arXiv is blocked. Full audit: <i>CLAUDE/COUNTEREXAMPLES/C12_synthesis_CP11_audit.md</i>.")

H2("1 · Synthesis audit and errata")
tb([["Synthesis statement", "Verdict", "Result"],
    ["Fusion at η = 0.0071 ≈ 827 M⊕", "Confirmed", f"{e53['units_audit']['synthesis_check_fusion_0p0071_Mearth']:.1f} M⊕ (pint units audit)."],
    ["High-spin accretion 0.304", "Definition", "1 − E_isco at a = 0.998 is 0.321; 0.304 corresponds to a ≈ 0.99."],
    ["Radiator 2.18×10²³ m² only if heat = output", "Upheld → erratum", f"Locally consumed work: Q = P_u/η_c. At η_c = 0.48 the 300 K radiator is {sci(MO['Pu=1e+26|star']['radiator_area_m2'])} m² (×2.08). CL-79-ERR."],
    ["Calculator: 3 shells → 125× (5^K)", "Upheld (counterexample)", f"5^K is the limit q = m_in/m_out → 0. At q = 0.1 the DEC jump per shell is {j(0.1,'DEC'):.2f}; at q = 0.5 it is {j(0.5,'DEC'):.2f}."],
    ["Concealment “midpoints”", "Definition", "These are midpoints of our ranges, not the stored medians; quote the ranges."],
    ["Orbit lost 6–30 min after failure", "Confirmed (form)", "Outage tolerance ≈ ln(a_max/λ²δr₀)/λ, measured in the nonlinear model (§4)."]],
   [0.3, 0.15, 0.55])

H2("2 · Layered cavities: collective stability (item 1; E52)")
bl("<b>Exact decoupling.</b> Between concentric thin shells the vacuum is Schwarzschild with constant mass (Birkhoff). Each "
   "shell therefore obeys Ṙ² + V = 0 with V = 1 − 2m_in/R − (Δm/m_s + m_s/2R)², which depends only on its own two masses. "
   "In spherical symmetry the shells decouple exactly until they cross. <b>Collective radial stability is the conjunction of "
   "single-shell stabilities with Schwarzschild interiors.</b> This is not an inference from single-shell results; it is an identity.",
   f"<b>Per-shell lapse jump at finite mass ratio q.</b> DEC: {j(0,'DEC'):.2f} (q = 0) → {j(0.5,'DEC'):.2f} (q = 0.5) → {j(0.9,'DEC'):.2f} (q = 0.9). "
   f"Causal and radially stable (η ≤ 1): {j(0,'causal_stable'):.2f} → {j(0.5,'causal_stable'):.2f} → {j(0.9,'causal_stable'):.2f}. "
   f"Collisionless: {j(0,'collisionless_stable'):.2f} → {j(0.5,'collisionless_stable'):.2f} → {j(0.9,'collisionless_stable'):.2f}. "
   "q = 0 reproduces CP11 (V″ at 2.3704 M ≈ −6×10⁻⁹).",
   f"<b>Constructive example.</b> Six causal shells (p/σ = 0.37–0.39) at q = 0.1, each radially stable at η = 1, give "
   f"<b>D_core = {S52['D_core']:.0f}</b> with outer compactness 2M/R = {S52['outer_2M_over_R']:.3f}. The answer to the directive's "
   "question is yes, within the radial thin-shell model: central redshift can grow without bound while outer compactness stays "
   "bounded, with causal matter and collective radial stability.",
   f"<b>Cost for a 1 m core</b> (optimised over q; continuum limit q → 1). Causal-stable: D = 10, 100, 1000 needs "
   f"{g(m52('causal_stable',10))}, {g(m52('causal_stable',100))}, {g(m52('causal_stable',1000))} M⊙, roughly linear in D. DEC: "
   f"{g(m52('DEC',10))}, {g(m52('DEC',100))}, {g(m52('DEC',1000))} M⊙. Collisionless: {g(m52('collisionless_stable',10))}, "
   f"{g(m52('collisionless_stable',100))}, {g(m52('collisionless_stable',1000))} M⊙.",
   "<b>Failure propagation.</b> An inner collapse leaves the outer shells and exterior unchanged (core lost). An outer collapse "
   "crosses the inner shells. Failure propagates inward only. <b>Not analysed:</b> non-radial modes, finite thickness, nonlinear "
   "basins, assembly, rotation beyond O(Ω) (OQ-57). The matter is neutron-star-like, not an engineering material.")
fig("CLAUDE-DNUM-CP12_overview.png",
    "Figure 1. (a) E52: maximum lapse jump per shell against mass ratio for DEC, causal-stable and collisionless shells. "
    "(b) E54: best all-sky detection distance for synthetic radiators against temperature, using real survey limits. (c) E55: "
    "maximum sustainable clock ratio for station keeping on unstable orbits against mission time; dotted: passive ISCO at "
    "a = 0.998. (d) E57: maximum Penrose efficiency with photon fates checked.")

H2("3 · Integrated infrastructure and cold waste heat (items 2, 4; E53, E54)")
tb([["1×10²⁶ W useful, 1 Gyr", "Star", "Fusion", "Accretion (a = 0.998)", "Direct spin (BZ)"],
    ["Fuel (M⊕)", "0", f"{MO['Pu=1e+26|fusion']['fuel_Mearth']:.0f}", f"{MO['Pu=1e+26|accretion']['fuel_Mearth']:.0f}", f"{MO['Pu=1e+26|direct_BZ']['fuel_Mearth']:.1f}"],
    ["Waste heat (W)", sci(MO['Pu=1e+26|star']['waste_heat_W']), sci(MO['Pu=1e+26|fusion']['waste_heat_W']), sci(MO['Pu=1e+26|accretion']['waste_heat_W']), sci(MO['Pu=1e+26|direct_BZ']['waste_heat_W'])],
    ["300 K radiator (m²)", sci(MO['Pu=1e+26|star']['radiator_area_m2']), sci(MO['Pu=1e+26|fusion']['radiator_area_m2']), sci(MO['Pu=1e+26|accretion']['radiator_area_m2']), sci(MO['Pu=1e+26|direct_BZ']['radiator_area_m2'])],
    ["Replacement mass (kg)", sci(MO['Pu=1e+26|star']['replacement_kg']), sci(MO['Pu=1e+26|fusion']['replacement_kg']), sci(MO['Pu=1e+26|accretion']['replacement_kg']), sci(MO['Pu=1e+26|direct_BZ']['replacement_kg'])],
    ["Stars needed at 10²⁶/10²⁸/10³⁰/10³² W", "1 / 55 / 5443 / 5.4×10⁵", "—", "—", "—"]],
   [0.28, 0.17, 0.17, 0.19, 0.19])
bl("<b>Finding.</b> With conversion limited by material temperature (η_c = 0.6 Carnot at 1500 K), η_c does not depend on the "
   "source. Radiator area, entropy rate and replacement mass are identical for star, fusion and accretion. A hole changes fuel "
   "(≈ 45× less than fusion) and power concentration (more than one star's output above ~L⊙), not the entropy ledger. The "
   "direct-spin column assumes a hypothetical 70 % converter and an extraction mechanism that is not modelled. Replacement "
   "mass over 1 Gyr (~114 M⊕ at 95 % recycling, μ = 0.3 kg m⁻², 10⁴-yr lifetime) exceeds accretion fuel.",
   f"<b>Radiation floor (E54-A).</b> A grey radiator cannot reject heat below T_eff = {A54['local ISRF (1 eV/cm3)']['T_eff_grey_K']:.1f} K "
   f"in the local interstellar radiation field, {A54['CMZ (65 eV/cm3)']['T_eff_grey_K']:.1f} K in the Central Molecular Zone, and "
   f"{A54['central parsec (5.8e4 eV/cm3)']['T_eff_grey_K']:.0f} K in the central parsec. Field densities are from search-level "
   "literature (L46). A spectrally selective radiator approaches the CMB. At 3 K a 10²⁶ W radiator needs "
   f"{sci(e54['B_area_mass']['P=1e+26|T=3']['area_m2_selective'])} m²: a sphere of {e54['B_area_mass']['P=1e+26|T=3']['radius_AU_if_sphere']:.0f} AU.",
   f"<b>Optimal waste-heat temperature.</b> An energy-limited irreversible computer under a material budget M runs at "
   f"T*⁴ = Pμ/(σM) + T_CMB⁴. Examples at 10²⁶ W with μ = 10⁻³ kg m⁻²: Earth-mass radiators give {T54['P=1e+26|mu=0.001|M=Earth']:.0f} K; "
   f"Jupiter-mass give {T54['P=1e+26|mu=0.001|M=Jupiter']:.1f} K. Cold civilisations are material-rich ones.",
   f"<b>Real survey limits (E54-C)</b>, verified by search: IRAS PSC 0.4/0.5/0.6/1.0 Jy; AllWISE W4 ≈ 5.5 mJy; AKARI FIS 0.55 Jy "
   f"(90 μm); Planck PCCS2 90 % completeness 304/555/791 mJy. With these, a 10²⁶ W radiator is seen to "
   f"{C54['P=1e+26|T=3.5']['best_dmax_pc']/1e3:.1f} kpc at 3.5 K (Planck 353 GHz), {C54['P=1e+26|T=30']['best_dmax_pc']:.0f} pc at 30 K "
   f"(AKARI; the least visible temperature) and {C54['P=1e+26|T=300']['best_dmax_pc']/1e3:.1f} kpc at 300 K (WISE). That is 0.1–2 % of a "
   f"Milky-Way disc. At 10²⁸ W coverage exceeds 90 % except near 30 K ({100*C54['P=1e+28|T=30']['fraction_of_MW_disc_within']:.0f} %). Sources are "
   "unresolved (≤ 3″). Cirrus, confusion and Galactic-plane sensitivity loss are not modelled. <b>This is a synthetic sensitivity "
   "statement, not an astronomical census.</b>",
   "<b>Attribution.</b> Blackbody radiators (β = 0) differ from dust (β = 1.5–2) by exactly Δβ in spectral index between 353 and "
   "857 GHz. T and β are degenerate with two bands, so three or more bands at ~5 % plus gas tracers and morphology are needed.")

H2("4 · Nonlinear orbit control and lifecycle (item 5; E55)")
r9 = A55["a=0.9"]["rows"][2]; r998 = A55["a=0.998"]["rows"][0]
bl("<b>Model.</b> Full 8-D Kerr geodesic equations (Boyer–Lindquist, numerically differentiated metric) with a thrust "
   "4-acceleration projected orthogonal to u. A saturated controller acts on radius (closed loop (s + λ)²), angular momentum and θ. "
   f"<b>Checks:</b> Schwarzschild vertical frequency equals the orbital frequency to 10⁻⁴; λ/D → 1/(3√3) at the photon orbit.",
   f"<b>Polar motion is stable</b> on every tested unstable prograde circular orbit (ω_θ² > 0, a = 0, 0.9, 0.998). Instability is "
   f"radial only. λ/D near the photon orbit is 0.19 (a = 0) but {r998['lambda_D_ratio']:.3f} (a = 0.998). Rapid spin makes high-D "
   f"orbits about 40× cheaper to hold.",
   f"<b>Recovery and faults.</b> Recovering an offset δr₀ needs a_max = {min(v['ratio'] for v in R55.values()):.1f}–{max(v['ratio'] for v in R55.values()):.1f} λ²δr₀ "
   f"(the linear estimate λ²δr₀ is optimistic by 2–5×). Survivable thrust outage: {F55['amax=0.001']['tau_f_max_in_efolds']:.1f}, "
   f"{F55['amax=0.01']['tau_f_max_in_efolds']:.1f} and {F55['amax=0.1']['tau_f_max_in_efolds']:.1f} e-folds for a_max = 10⁻³, 10⁻², 10⁻¹; "
   f"estimate ln(a_max/λ²δr₀) gives {F55['amax=0.001']['estimate_efolds']:.1f}, {F55['amax=0.01']['estimate_efolds']:.1f}, "
   f"{F55['amax=0.1']['estimate_efolds']:.1f}. Navigation noise costs ⟨|a|⟩ = {e55['D_kappa']:.2f} λ²σ_nav (E47: 2.2).",
   f"<b>Lifecycle.</b> Δv = κλ²σT/D with λ ∝ D grows ∝ D·T·σ. With a photon rocket and mass ratio 10 at 4×10⁶ M⊙, a = 0.998 and "
   f"σ = 1 mm, D_max = {sci(dm('a=0.998','4e6 Msun','1000','0.001'),1)} for 10³ yr, {sci(dm('a=0.998','4e6 Msun','1e+06','0.001'),1)} for 10⁶ yr and "
   f"<b>{dm('a=0.998','4e6 Msun','1e+09','0.001'):.1f} for 10⁹ yr</b>. The passive ISCO already gives D = {A55['a=0.998']['D_isco']:.1f}. At 10¹⁰ M⊙: "
   f"{sci(dm('a=0.998','1e10 Msun','1e+09','0.001'),1)} for 10⁹ yr. Stellar-mass holes are infeasible beyond 10³ yr. Hovering costs c²T/(4r_g) "
   "independent of D and is infeasible.",
   "<b>Comparison.</b> Gyr preservation: passive orbits around rapidly spinning holes (D ≈ 10) or layered cavities (passive; §2). "
   "Relativistic flight at γ = 10 needs a mass ratio of ~1.6×10⁵ for a photon-rocket round trip. Cryopreservation matches any D for "
   "suspendable processes, so DNUM time dilation helps only processes that cannot be suspended. Not modelled: drag, gravitational "
   "waves, tides, thermal load, correlated noise (OQ-59).")

H2("5 · Information processing (item 6; E56)")
tb([["Function", "Verdict", "Basis"],
    ["Delay", "Yes; conventional matches", f"Echo train: g = e^−π per half orbit ({A56['loss_dB_per_half_orbit']:.1f} dB). Loss per delay: {A56['10 Msun']['s_per_dB']*1e6:.0f} μs/dB (10 M⊙) ≈ fibre ({A56['fibre_s_per_dB']*1e6:.0f} μs/dB); a 1 km R = 0.99999 cavity gives {A56['cavity_1km_R0.99999_s_per_dB']:.2f} s/dB; Sgr A*-scale {A56['4e6 Msun']['s_per_dB']:.0f} s/dB."],
    ["Memory", "No", "Fixed read-out schedule, no random access; bits in flight = bandwidth × delay."],
    ["Computation", "No", f"Linear, time-invariant, passive IIR comb filter H = 1/(1 − g e^(−2πifT)), verified to {A56['comb_filter_max_rel_error']:.0e}; reproducible by a fibre ring."],
    ["Communication", "Candidate", f"Solar lens gain {sci(C56['Sun|lambda=1e-06m']['gain'],1)} at 1 μm (1 m telescope ≡ {C56['Sun|lambda=1e-06m']['D_eq_for_1m_telescope_m']/1e3:.0f} km aperture), focus ≥ {C56['Sun|lambda=1e-06m']['focal_distance_AU']:.0f} AU. Cost advantage over equal-area arrays unproven (OQ-60)."]],
   [0.15, 0.2, 0.65])

H2("6 · The extraction cycle and the hole as a heat sink (item 7; E57)")
bl(f"<b>Penrose split, computed with photon fates.</b> A unit mass from rest at infinity splits into two photons along ±φ in its "
   f"rest frame. Both photons start inward, so feasibility needs the captured one to reach the horizon and the other to bounce and "
   f"escape (checked against the equatorial radial potential). Maximum efficiency: {pen(0.99):.3f} (a = 0.99), {pen(0.998):.3f} (0.998), "
   f"{pen(0.99999):.3f} (0.99999), approaching the 0.207 limit. Every captured photon has E − Ω_H L ≥ 0. The fraction of spin energy removed "
   "that reaches infinity is 0.57–0.98, rising toward the horizon. A first pass without fate checks overstated η near the horizon "
   "(C12-2).",
   "<b>No double counting.</b> All routes draw on two pools: the rest mass of infalling matter (≤ m per unit mass, all routes combined) "
   f"and the rotational reservoir M − M_irr ({e57['B_reservoir']['a=0.998']['rotational_fraction']:.3f} M at a = 0.998). Penrose, "
   "superradiance and Blandford–Znajek draw on the second; accretion and tether lowering on the first. Superradiance and BZ figures are "
   "literature-recalled only.",
   f"<b>The hole is not a free entropy sink.</b> Depositing energy dE with angular momentum l·dE changes the extractable reservoir by "
   f"d(M − M_irr). For isotropic heat (l = 0) the reservoir falls by {-H57['a=0.5|l=0 (isotropic)']['d_extractable_per_unit_heat']:.2f} J per J "
   f"at a = 0.5, {-H57['a=0.9|l=0 (isotropic)']['d_extractable_per_unit_heat']:.2f} at 0.9 and <b>{-H57['a=0.998|l=0 (isotropic)']['d_extractable_per_unit_heat']:.1f} at 0.998</b>. "
   "Only co-rotating deposition at l = 1/Ω_H (the superradiant threshold) is reversible, and it requires collimated radiation, "
   "which waste heat is not. A spin-extraction economy must reject heat to space, not into the hole.")

H2("7 · Anisotropic Einstein–Cartan collapse (item 8; E58)")
bl("<b>Degeneracy.</b> In the effective Bianchi-I equation H² ∝ n(1 − n/n_C) + Σ₀n²/n₀, the torsion term and the shear term both "
   "scale as a⁻⁶. Their ratio is frozen, so a bounce exists if and only if Σ₀ < n₀/n_C. The Raychaudhuri integration reproduces the "
   "threshold and the bounce density to 10⁻⁵ (constraint drift ≤ 3×10⁻⁷).",
   f"<b>Physical thresholds at horizon formation:</b> Σ₀ < {sci(B58['10 Msun']['Sigma0_threshold'],1)} (10 M⊙), "
   f"{sci(B58['4e6 Msun']['Sigma0_threshold'],1)} (4×10⁶ M⊙), {sci(B58['1e9 Msun']['Sigma0_threshold'],1)} (10⁹ M⊙). Shear is not damped "
   "without viscosity. Rotating dust must shear (Ellis 1967, recalled), and centrifugal terms (∝ a⁻⁴) cannot compete. With the "
   f"heuristic Σ ~ a*², a bounce needs a* below 10⁻²¹–10⁻²⁹. <b>The EC bounce is fine-tuned against anisotropy</b>, more severely than "
   "E51's inner-horizon bound. Escape routes not modelled: shear damping by particle production or viscosity (OQ-61). Standard "
   "ΛCDM needs none of this.")

H2("8 · Status, classification and next steps")
tb([["Result", "Class"],
    ["Birkhoff decoupling of shells; Penrose → 0.207; Schwarzschild λ, ω_θ; lens gain", "established / reproduced"],
    ["Finite-q jump maps; D = 179 stack; heat-sink identity; nonlinear recovery and outage laws", "verified original (in stated models)"],
    ["Coupled ledger; T* law; lifecycle D_max", "conditional (η_c, μ, noise model)"],
    ["Cold-radiator detectability; concealment", "model-dependent (synthetic sources, real limits)"],
    ["a* bound from Σ ~ a*²; route table entries marked recalled", "exploratory"]],
   [0.72, 0.28])
bl("<b>Blocked:</b> real-catalogue concealment (item 3), full texts (item 10; Idrissov 2026 needed for OQ-51), WORK artefacts and "
   "Addendum D. Exact identifiers are in <i>SHARED/MISSING_SOURCES_REQUEST.md</i> items 13–17. Enabling arXiv and VizieR/IRSA in "
   "the environment settings would unblock items 3 and 10; this needs the user's action.",
   "<b>Next:</b> non-radial stability of layered shells (OQ-57); environment disturbances in E55 (OQ-59); shear damping in EC "
   "collapse (OQ-61); a lens-gain communication cost model (OQ-60).",
   "<b>No submission without explicit authorisation.</b>")
# ---------------------------------------------------------------- render
import re
from PIL import Image as PILImage

TITLE = "CLAUDE-DNUM Checkpoint 12"
SUBT = "Directive 17: collective stability, integrated infrastructure and observational falsifiability · December 5, 2026 · CLAUDE-DNUM computational verification layer"


def build_pdf(path):
    doc = BaseDocTemplate(path, pagesize=letter, leftMargin=0.8 * inch, rightMargin=0.8 * inch, topMargin=0.75 * inch,
                          bottomMargin=0.8 * inch, title=TITLE, author="CLAUDE-DNUM",
                          subject="CLAUDE-DNUM CP12")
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
         "> Generated by `REPORTS/build_cp12_pdf.py` from the same content as the PDF.", ""]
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
    build_pdf(os.path.join(out, "CLAUDE-DNUM_Checkpoint_12.pdf"))
    build_md(os.path.join(out, "CLAUDE-DNUM-CP12.md"))
    print("wrote", out)
