"""Build REPORTS/CLAUDE-DNUM_Checkpoint_11.pdf and CLAUDE-DNUM-CP11.md. Headline numbers are read from DATA/E45–E51 JSON."""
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
    c.drawRightString(7.7 * inch, 10.62 * inch, "CHECKPOINT 11 / DECEMBER 5, 2026")
    c.setStrokeColor(RULE); c.setLineWidth(0.5); c.line(0.8 * inch, 10.55 * inch, 7.7 * inch, 10.55 * inch)
    c.drawString(0.8 * inch, 0.55 * inch, "Directive 16: physical architecture, identifiability, foundations")
    c.drawRightString(7.7 * inch, 0.55 * inch, str(doc.page))
    c.restoreState()


def sci(x, d=2):
    m, e = f"{x:.{d}e}".split("e")
    sup = str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{m}×10{sup}"


# ---------------------------------------------------------------- content
e45, e46, e47, e48 = D("E45_multichannel_identifiability.json"), D("E46_cavity_stability.json"), D("E47_orbit_control.json"), D("E48_photon_ring_wave_optics.json")
e49, e50, e51 = D("E49_ledger_and_architectures.json"), D("E50_fermi_selection_farIR.json"), D("E51_cosmology_alternatives.json")
W = 6.9 * inch
B = []
def H2(t): B.append(("h2", t))
def H3(t): B.append(("h3", t))
def Pp(t): B.append(("p", t))
def bl(*i): B.append(("bul", list(i)))
def tb(rows, fr): B.append(("tbl", rows, [W * f for f in fr]))
def fig(f, c): B.append(("fig", f, c, 0.95))
A46 = e46["A_thin_shell_dynamics"]; B46 = e46["B_einstein_cluster_shell"]; C2 = e46["C2_two_shell_hierarchy"]
def f5(env, T, s):
    v = e45["results"][f"{env}|Tw={T}|{s}"]
    lo, hi = v["f5_min"], v["f5_max"]
    fm = lambda x: "≤ 0.01 %" if x <= 1.0001e-4 else f"{100 * x:.2g} %"
    return fm(lo) if fm(lo) == fm(hi) else f"{fm(lo)}–{fm(hi)}"
ring = e48["kerr_ring"]; st = e48["sgr_times"]; q = e48["qnm"]
L49 = e49["A_ledger"]; k0 = list(L49.keys())[0]
r50 = e50["runs"]
cs = {r["case"]: r for r in e51["A_curvature_inheritance"]["cases"]}
rot = {r["parent"]: r for r in e51["B_rotation_obstruction"]}

Pp("<b>Inputs.</b> The DNUM collective synthesis of CP10 and Directive 16, archived in "
   "<i>NEON/DIRECTIVES/DNUM-Collective-Synthesis-CP10_and_Directive-16.md</i>. <b>Executed:</b> seven experiments "
   "(E45–E51), 21 new regression tests (all 37 pass), a response audit of every concern in the synthesis (C11), one "
   "clarification of our own CP10 claim (CL-61) and a request for missing sources. Literature work is at web-search level "
   "only. The network policy still refuses arXiv and the scholarly APIs, so <b>no full text was read</b>, and no search "
   "is presented as a completed review. Full audit: <i>CLAUDE/COUNTEREXAMPLES/C11_synthesis_response_audit.md</i>.")

H2("1 · Answers to the synthesis's seven concerns")
tb([["Concern", "Verdict", "What the new experiment shows"],
    ["Control is not free (E47)", "Upheld", "Δv ≈ 2.2 λ²σ_nav + drag per unit proper time: 0.6–1.9 km/s per proper year at Sgr A* with 1 mm navigation in thin gas, rising to ~5×10⁸ m/s in dense gas. This is still 10⁷–10¹² times cheaper than hovering at the same lapse."],
    ["D = 5 is static only (E46)", "Upheld", f"Causal, radially stable thin shells: D ≤ {A46['D_max_stable_causal']:.2f}. The D = 5 shell needs dp/dσ ≥ 4.75. Collisionless shells: D ≤ {B46['D_max_stable']:.2f}."],
    ["Residence ≠ memory (E48)", "Upheld", "The ring is an open resonator: energy decays at rate λ at every frequency. It is a leaky delay line with no addressable storage."],
    ["Test degeneracy independently (E45)", "Partly answered", "Spatial and temporal channels break the degeneracy in dusty and AGN hosts. Super-Eddington hosts at 3000 K stay at 6–22 %. Untested on real data."],
    ["Silence & power is prior-dependent (E50)", "Upheld", "Cold waste heat evades mid-IR surveys but not far-IR and sub-mm all-sky limits."],
    ["Rotation needs a model (E51-B)", "Partly answered", "The exact Kerr inner horizon gives a necessary condition: a* &lt; √(2R_b/r_g) ≈ 10⁻⁷. No consistent rotating EC model was built."],
    ["Femto-scale assumptions (C11)", "Answered", "Stated: nuclear binding, the tidal tolerance law, photon-only Hawking power as a lower bound, and no absorption model."]],
   [0.25, 0.13, 0.62])
Pp("<b>Corrections to the synthesis text.</b> Spin 0.998 gives 2.58 orbits per e-fold, not 2.56. The capture range it "
   "quotes is the 300 K case; at 3000 K the upper case is 3.4×10³³ W. <b>Correction to our own CP10.</b> "
   "\"D = 185 at a = 0.9999\" was evaluated at r = 1.0005 r_mb. The supremum over bound orbits is reached only as "
   "E → 1: D = 5.81, 43.8 and 199.0 at a = 0.9, 0.998 and 0.9999. No conclusion changes, and regression tests now "
   "lock both values.")
fig("CLAUDE-DNUM-CP11_overview.png",
    "Figure 1. (a) E46: the dp/dσ a thin cavity needs for radial stability, against its clock ratio. (b) E47: Δv per "
    "proper year for station keeping at Sgr A*, against hovering at the same lapse. (c) E45: 5σ injection thresholds f₅ "
    "for a 300 K component by host and channel set. (d) E50: survival of the high-N, high-P corner under five survey and "
    "prior sets.")

H2("2 · Cavities beyond the static shell (item 3; E46)")
bl(f"<b>Dynamics.</b> The Israel junction gives Ṙ² + V(R) = 0 with V = 1 − (M/m_s + m_s/2R)², m_s = 4πσR². "
   f"With a linearised equation of state p = p₀ + η(σ − σ₀), σ(R) has a closed form. Checks: V(R₀) and V′(R₀) vanish to "
   f"10⁻¹², and the stability threshold converges to 10⁻⁸ in step size. The shell is stable when η exceeds a threshold that "
   f"reaches 1 at R = {A46['causal_stability_radius_R_over_M']:.3f} M. With dp/dσ ≤ 1, D ≤ {A46['D_max_stable_causal']:.2f}. "
   f"For η = 1/3 or 1/2, D ≤ {A46['stability_radius_eta=0.333']['D']:.2f} or {A46['stability_radius_eta=0.500']['D']:.2f}. "
   "<b>Prior art:</b> Idrissov 2026 (arXiv:2610.17629; title and abstract only) reports an exact causal stability radius "
   "for this same configuration. Our 2.370 M is an independent number awaiting comparison (OQ-51). For a solid shell, η is "
   "an elastic response rather than a sound speed, so whether η ≤ 1 binds is itself a modelling question.",
   f"<b>Collisionless shell.</b> Particles with fixed angular momentum give m_s ∝ √(1 + ℓ²/R²). Static solutions exist "
   f"to D &lt; 3, but they are radially stable only for R &gt; {B46['stability_radius']:.3f} M, so D ≤ {B46['D_max_stable']:.2f}.",
   f"<b>Layering (exploratory).</b> Nested static shells, each satisfying DEC, multiply: D_core = 5^K, with outer "
   f"compactness 0.96 in every case. Bounded compactness therefore does not bound central redshift. Two shells with mass "
   f"ratio 0.5 give D ≈ {C2['q=0.5']['D_core']:.0f}; ratio ≤ 0.01 approaches 25. Stability of nested shells is not "
   "analysed, and the literature status is unknown.",
   "<b>Construction, communication, heat and failure.</b> Assembly releases binding energy (1 − s)/2 of the shell's proper "
   "mass-energy: 40 % at D = 5, which must be radiated away. Outgoing bandwidth falls by 1/D and outgoing heat by 1/D². "
   "A 1 m cavity dissipating 1 kW runs its shell at 194 K. An unstable shell collapses to a hole in about 10–30 M of "
   "proper time (10⁻⁸ s for a 1 m cavity). Slow rotation leaves D unchanged at first order; second order was not computed.")

H2("3 · High-dilation orbital control (item 4; E47)")
Pp("The proper-time Lyapunov exponent comes from the Kerr radial potential and reproduces the Schwarzschild closed form "
   "to 10⁻⁷. At Sgr A* the proper e-fold time is 17–64 s on orbits with D = 4–171. A discrete LQG loop covers the "
   "unstable radial mode with sampling, navigation noise and white acceleration noise. Its cost is "
   "Δv/τ = g λ² σ_nav with g ≈ 2.2 at λΔt = 0.3 and g = 0.8–17 across the grid. Drag adds a secular term, because it "
   "changes E and L. Mean radial radiation pressure only shifts the equilibrium; its fluctuations cost.")
rows = [["Case (Sgr A*, A/m = 10⁻⁴ m²/kg)", "Δv per proper yr", "Propellant per proper yr (fusion, v_e = 10⁷ m/s)"]]
for c_ in e47["sgr_cases"]:
    if c_["A_over_m"] == 1e-4 and c_["v_rel_c"] == 0.1 and c_["n_e_cm3"] == 1e5 and c_["frac"] in (0.3, 0.02) and c_["a"] in (0.998, 0.9999):
        rows.append([f"a = {c_['a']}, D = {c_['D']:.0f}, σ_nav = {c_['sigma_m']:g} m, n_e = 10⁵ cm⁻³",
                     (f"{c_['dv_per_proper_yr'] / 1e3:.0f} km/s" if c_['dv_per_proper_yr'] >= 1e5 else f"{c_['dv_per_proper_yr'] / 1e3:.2g} km/s"), f"{100 * c_['prop_frac_fusion']:.2g} %"])
hv = e47["hover_comparison"]
rows.append(["Hovering at the same lapse (D = 43)", sci(hv['D=43']['dv_per_proper_yr'], 1) + " m/s", "impossible"])
tb(rows, [0.5, 0.2, 0.3])
Pp("<b>Verdict.</b> Useful dilation survives for compact hardware (A/m ≲ 10⁻⁴ m²/kg) with millimetre navigation in "
   "gas thinner than about 10⁶ cm⁻³. It fails for light structures in dense flows, where drag reaches 1–15 m/s². If "
   "control lapses, the orbit is lost after 6–30 min of proper time. Combined with the CP10 time-scaling equivalence, "
   "each skipped external year costs Δv/D per kg, and only clients that cannot be suspended need to pay it (item 6). "
   "The gas density near the ISCO is an assumption (10⁵–10⁸ cm⁻³).")

H2("4 · The photon ring as an optical element (item 5; E48)")
bl(f"<b>Exact quasinormal modes.</b> A Leaver continued fraction reproduces the gravitational l = 2 mode, "
   f"Mω = {q['s=2,l=2']['M_omega_re']:.5f} − {abs(q['s=2,l=2']['M_omega_im']):.5f}i, and the electromagnetic l = 1 mode "
   f"0.24826 − 0.09249i. The eikonal (photon-ring) formula (l + ½)Ω_c − i(n + ½)λ is accurate to 0.07 % at "
   "electromagnetic l = 20. The energy e-fold time is 1/λ = 5.2 M at <i>every</i> frequency. Q rises as ω/λ, but the "
   "storage time does not: higher frequency buys phase resolution, not retention.",
   f"<b>Loss budget at Sgr A*.</b> Thomson loss is ≤ 8×10⁻⁴ per orbit at n_e ≤ 10⁸ cm⁻³; optical dispersion is ≤ 10⁻¹¹ s "
   f"per orbit. Geometric leakage is 1 − e^(−λT): {100 * (1 - ring['a=0.9999']['energy_retained_per_orbit']):.1f} % per "
   "orbit at a = 0.9999 and 99.8 % at a = 0. Instability dominates attenuation by 10²–10⁵.",
   f"<b>Times and capacity.</b> The energy e-fold time is {st['a=0.0']['energy_efold_s']:.0f} s (a = 0) to "
   f"{st['a=0.9999']['energy_efold_s'] / 60:.0f} min (a = 0.9999), with orbital periods of 4–11 min. Each retrieval "
   "after k orbits is a pure-loss channel with η = e^(−kλT)·f_ret. With f_ret = 0.5 and 10³ photons per mode, the "
   "capacity is 10 bits per mode after 1 orbit and 0.4 bits after 100 orbits (a = 0.9999). At a = 0 it is below 10⁻⁹ "
   "after 5 orbits. <b>Baselines:</b> optical fibre e-folds in about 0.1 ms; a rare-earth atomic-frequency-comb memory has "
   "stored light coherently for 1 h (Ma et al. 2021). <b>Classification:</b> a passive, leaky delay line. Writing to it, "
   "addressing it and reading it on demand are not available.")

H2("5 · Identifiability across channels (item 1; E45)")
Pp("The test is an Asimov injection–recovery: a blackbody at T_w carrying a fraction f of the natural 1 μm–1 mm "
   "luminosity is added to a host and refitted with natural-only bounded models. f₅ is the fraction at which "
   "Δχ² = 25. Channels and uncertainties:")
bl("<b>S:</b> spectrum (2 % floor).",
   "<b>P:</b> polarised flux (0.5 %).",
   "<b>V:</b> variable or reverberating flux (2 %).",
   "<b>C:</b> unresolved-core flux (3 %).")
Pp("Natural model families: synchrotron (RIAF, MAD); disc plus two-temperature torus (AGN); three modified blackbodies "
   "(dusty hosts); photosphere plus reprocessed dust (super-Eddington).")
tb([["Host", "Tw = 300 K: S only", "S+P+V+C", "Tw = 3000 K: S only", "S+P+V+C"],
    ["RIAF", f5("RIAF", 300, "S"), f5("RIAF", 300, "S+P+V+C"), f5("RIAF", 3000, "S"), f5("RIAF", 3000, "S+P+V+C")],
    ["MAD", f5("MAD", 300, "S"), f5("MAD", 300, "S+P+V+C"), f5("MAD", 3000, "S"), f5("MAD", 3000, "S+P+V+C")],
    ["AGN", f5("AGN", 300, "S"), f5("AGN", 300, "S+P+V+C"), f5("AGN", 3000, "S"), f5("AGN", 3000, "S+P+V+C")],
    ["Dusty", f5("DUSTY", 300, "S"), f5("DUSTY", 300, "S+P+V+C"), f5("DUSTY", 3000, "S"), f5("DUSTY", 3000, "S+P+V+C")],
    ["Super-Eddington", f5("SEDD", 300, "S"), f5("SEDD", 300, "S+P+V+C"), f5("SEDD", 3000, "S"), f5("SEDD", 3000, "S+P+V+C")]],
   [0.2, 0.2, 0.2, 0.2, 0.2])
Pp("<b>Reading.</b> The physically constrained families are rigid, so spectra alone already detect 0.1–1 % in "
   "synchrotron hosts. This agrees with the CP10 constrained-family result; flexible families remained "
   "indistinguishable. Extra channels gain ≤ 2× except where the host is thermal:")
bl("<b>Dusty hosts:</b> the core fraction gains about 10×, provided warm dust is resolved.",
   "<b>AGN:</b> reverberation and core fraction gain 2–3×.",
   "<b>Polarisation</b> adds little, because thermal hosts have free, small natural polarisation.",
   "<b>Untested:</b> misspecified natural models, noise realisations and real data (OQ-53).")

H2("6 · Energy and entropy ledger (item 7; E49-A) and integrated architectures (item 2; E49-B)")
iso = L49[k0]["isotropic"]; bx = L49[k0]["beamed_max_extraction"]; be = L49[k0]["beamed_max_escape"]
Pp(f"The ledger is per local joule emitted by a prograde circular emitter at a = 0.998 (ISCO and r = 1.4, 1.7, 1.95). "
   f"<b>Identity:</b> isotropic emission carries exactly the emitter's (E, L); the residual is "
   f"{sci(iso['identity_err_E'], 0)}. <b>First law:</b> every captured photon has E − Ω_H L ≥ 0 (minimum +0.007), "
   f"including the {100 * iso['neg_energy_captured_fraction']:.0f} % with E &lt; 0. <b>No double counting:</b> "
   "escaping energy = rest energy spent − energy given to the hole − recoil. What this means:")
bl(f"<b>Isotropic emission feeds the hole</b> (+{iso['e_cap']:.3f} at the ISCO).",
   f"<b>Forward beaming</b> sends {be['e_esc']:.2f} per joule to infinity, but the whole surplus is emitter recoil "
   f"({be['ledger_recoil']:.2f}); the hole contributes nothing.",
   f"<b>True extraction</b> (10° cones aimed at negative-energy capture) takes {abs(bx['e_cap']):.2f} per joule from the "
   f"hole and {abs(bx['l_cap']):.2f} of angular momentum. It ends up as emitter orbital energy, and turning that into work "
   "at infinity is not modelled (OQ-55).")
B49 = e49["B_architectures"]
Pp(f"<b>Matched-output comparison (10²⁶ W for 1 Gyr).</b>")
bl(f"<b>Fusion</b> needs {B49['fusion_H_to_He']['fuel_mass_kg'] / 5.972e24:.0f} Earth masses of hydrogen.",
   f"<b>Accretion</b> needs {B49['accretion_a0.998']['fuel_mass_Mearth']:.0f}–{B49['accretion_a0']['fuel_mass_Mearth']:.0f} "
   "Earth masses, delivered to the hole.",
   f"<b>A 10 M☉ hole at a = 0.9</b> stores enough rotational energy for {sci(B49['spin_reservoir_M=10Msun_a=0.9']['lifetime_at_Pu_Gyr'], 1)} Gyr, "
   "given an extraction mechanism.",
   "<b>A Sun-like star</b> needs a collector intercepting 26 % of its light.",
   "<b>The sink is the same for all:</b> a 300 K radiator needs 2×10²³ m², and the bits per joule are set by the radiator "
   "temperature. The hole changes the fuel ledger, not the entropy ledger.")

H2("7 · Fermi model with selection functions and far-IR (item 8; E50)")
Pp(f"The model now places civilisations in an exponential disc with WISE-, IRAS- and Planck-like all-sky flux limits, and "
   f"adds far-IR galaxy surveys with low attribution probability (0.01–0.3). It also extends the waste-heat temperature "
   f"down to 3 K. Survival of the high-N, high-P corner (log N &gt; 2, P &gt; 10³⁰ W):")
bl(f"MIR only, 30–3000 K: {r50['MIR only, Tw 30-3000 K (E43-like)']['hiNP_survival']:.3f}.",
   f"MIR only, 3–3000 K: {r50['MIR only, Tw 3-3000 K']['hiNP_survival']:.2f}.",
   f"MIR only, 3–30 K: {r50['MIR only, cold Tw 3-30 K']['hiNP_survival']:.2f}.",
   f"Adding FIR and sub-mm: {r50['MIR+FIR+SUBMM, cold Tw 3-30 K']['hiNP_survival']:.0f}. In that case FIR does "
   f"{100 * r50['MIR+FIR+SUBMM, cold Tw 3-30 K']['hiNP_dominant_channel_share']['FIR']:.0f} % of the excluding.")
Pp("CL-70 is narrowed: what silence constrains depends on which surveys are modelled and on how anomalies are attributed. "
   "Named discriminating observations:")
bl("<b>Capture:</b> a deficit of waste heat against an independent accretion-energy budget, from X-ray and radio data and "
   "event-horizon imaging. A per-object capture fraction of 99 % still leaves 10³⁰ W sources individually detectable.",
   "<b>Camouflage:</b> reverberation lags, IR polarimetry and interferometric core fractions (JWST/MIRI, VLT/GRAVITY+, "
   "ALMA), and silicate/PAH feature-to-continuum ratios.",
   "<b>Cold spectral transformation:</b> a far-IR or sub-mm excess without matching CO or [CII] gas tracers, from "
   "Planck/Herschel catalogues and future far-IR missions.",
   "<b>Low power:</b> only targeted deep observations constrain it.")

H2("8 · Cosmology alternatives (item 9; E51)")
bl(f"<b>Curvature inheritance (derived).</b> A parent collapsing from rest at R₀ is a cap of a closed FRW with "
   f"sin²χ₀ = 2GM/R₀c², so today |Ω_k| = (2GM/R₀c²)(M_obs/M_child)^(2/3). Without particle production, Planck's "
   f"|Ω_k| ≲ 0.005 needs M ≥ M_obs ({sci(e51['inputs']['M_obs_Msun'], 1)} M☉) <i>and</i> R₀ ≥ 200 R_s. A 10 M☉ core needs "
   f"production amplification ≥ {sci(cs['10 Msun core from 3000 km']['production_amplification_needed'], 1)}.",
   f"<b>Rotation obstruction.</b> The torsion bounce occurs before the Kerr inner horizon only if a* &lt; √(2R_b/r_g): "
   f"{sci(rot['10 Msun']['a_max_kerr_inner_horizon'], 1)} for 10 M☉ and {sci(rot['1e6 Msun']['a_max_kerr_inner_horizon'], 1)} "
   "for 10⁶ M☉. Observed holes spin at a* ≈ 0.1–0.99. Realistic parents therefore reach inner-horizon physics (mass "
   "inflation, Poisson & Israel 1989) first. This replaces the E44 scaling argument as the binding constraint but is not "
   "a rotating EC model (OQ-54).")
Pp("<b>Distinguishing predictions.</b>")
bl("<b>Standard ΛCDM + inflation:</b> |Ω_k| ~ 10⁻⁵ with either sign.",
   "<b>EC bounce without production:</b> closed geometry with |Ω_k| set by the parent's initial compactness. It requires "
   "an astrophysically implausible parent.",
   "<b>EC bounce with production:</b> Ω_k suppressed by A^(−2/3), and baryon number no longer inherited, so the "
   "predictive content moves into the production law.",
   "<b>Smolin's cosmological natural selection:</b> PSR J0740+6620 at about 2.08 M☉ conflicts with its stated "
   "neutron-star test. Whether that falsifies it depends on which threshold is held; we checked this only at "
   "encyclopedic level.")

H2("9 · Literature status, missing documents and open questions")
bl("<b>Found by search, not read:</b> Brady–Louko–Poisson 1991; Idrissov 2026 (closest prior art for E46-A); "
   "Karageorgis–Stalker 2008; Ma et al. 2021; Poisson–Israel 1989; Popławski 2014/2020; Smolin 1997/2008. These are "
   "entries L37–L45 in <i>SHARED/PRIOR_ART_RCE.md</i>. Leaver 1985 is reproduced numerically.",
   "<b>Request for portable copies</b> (<i>SHARED/MISSING_SOURCES_REQUEST.md</i>): Addendum D (never received), "
   "Reiss & Feng, Idrissov 2026, Biamonte, Aaronson, Reilly & Lloyd, \"Falling Forward\", Hsiao et al., Popławski, the "
   "WORK data and code archive, and Giovannetti et al. (formula recalled, not checked).",
   "<b>New open questions:</b> OQ-51 (Idrissov comparison), OQ-52 (stability of layered cavities), OQ-53 (E45 on real "
   "data), OQ-54 (rotating torsion collapse), OQ-55 (using Penrose-extracted energy), OQ-56 (Addendum D and WORK data).",
   "<b>Verification:</b> <i>TESTS/test_cp10_cp11_regressions.py</i> independently recomputes the central claims or "
   "checks them against the data: CL-61 sup and tabulated D, the Lyapunov closed form, the DEC cavity limit, the "
   "stability radii, the photon-ring numbers, the Leaver mode, the 3000 K capture ceiling, the per-photon first law, "
   "ρ_C, the OS identity and LQG scaling. All 37 tests pass. No publication has been submitted, and none will be without "
   "explicit authorisation.")
# ---------------------------------------------------------------- render
import re
from PIL import Image as PILImage

TITLE = "CLAUDE-DNUM Checkpoint 11"
SUBT = "Directive 16: physical architecture, environmental identifiability and foundations · December 5, 2026 · CLAUDE-DNUM computational verification layer"


def build_pdf(path):
    doc = BaseDocTemplate(path, pagesize=letter, leftMargin=0.8 * inch, rightMargin=0.8 * inch, topMargin=0.75 * inch,
                          bottomMargin=0.8 * inch, title=TITLE, author="CLAUDE-DNUM",
                          subject="CLAUDE-DNUM CP11")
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
         "> Generated by `REPORTS/build_cp11_pdf.py` from the same content as the PDF.", ""]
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
    build_pdf(os.path.join(out, "CLAUDE-DNUM_Checkpoint_11.pdf"))
    build_md(os.path.join(out, "CLAUDE-DNUM-CP11.md"))
    print("wrote", out)
