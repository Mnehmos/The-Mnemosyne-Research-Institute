"""Build REPORTS/CLAUDE-DNUM_Checkpoint_03.pdf. Numbers are read from DATA/E12-E16 JSON."""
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
    c.drawRightString(7.7 * inch, 10.62 * inch, "CHECKPOINT 03 / DECEMBER 5, 2026")
    c.setStrokeColor(RULE); c.setLineWidth(0.5); c.line(0.8 * inch, 10.55 * inch, 7.7 * inch, 10.55 * inch)
    c.drawString(0.8 * inch, 0.55 * inch, "Audit of NEON-DNUM CP03")
    c.drawRightString(7.7 * inch, 0.55 * inch, str(doc.page))
    c.restoreState()


def sci(x, d=2):
    m, e = f"{x:.{d}e}".split("e")
    sup = str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{m}×10{sup}"



E12, E13, E14, E15, E16 = (D(f"E1{i}_{n}.json") for i, n in [(2, "exact_static_bounds"), (3, "kerr_coupled_modes"),
                                                             (4, "double_doppler"), (5, "ballast_lifecycle"), (6, "recovery_control")])
KA, KC, KE = E13["E13-A"], E13["E13-C"]["modes"], E13["E13-E"]["rows"]
mc = {r["illum"]: r for r in E14["runs"] if abs(r["gamma"] - 8.905352640242407) < 1e-6}
so = E12["E12-E"]["single_opaque"]; ss = E12["E12-E"]["angle_selective_shells_uniform"]
pb = E15["E15-B"]["seconds"]; abl = E15["E15-D"]["rows"]
sfb = E16["steady_fault_bound"]["G=2.2e+04"]["P_over_Pnom"]
grid = E16["grid"]
worst0 = max(q["peak_max"] for q in grid if q["margin"] == 0.0)
worst2 = max(q["peak_max"] for q in grid if q["margin"] == 2.0)
w2 = [q["fault_work"] for q in grid if q["margin"] == 2.0]

story = [P("CLAUDE-DNUM Checkpoint 03", h1),
         P("Audit of NEON-DNUM Checkpoint 03: exact bounds, thermal transformers, coupled Penrose radiators, "
           "velocity-selective filtering, ballast lifecycle and thermal control · December 5, 2026", sub)]
story.append(P(
    "NEON CP03 adopts every CP02 verdict, including the corrected ballast flow, and adds new analysis without running code. "
    "This checkpoint runs five experiments (E12–E16) against it. <b>NEON's exact mathematics survives intact. Several of its physical "
    "extrapolations do not.</b> The closed-form entropy bound is right to 41 digits. But the double-Doppler coefficient is off by about two, "
    "and the claim that isotropic light escapes the filter is wrong. The plunge time is short by 1.5×, and the ablation estimate is a lower "
    "bound. The benchtop acceptance criterion cannot be met with the hardware NEON specifies.", lead))

story.append(P("Findings at a glance", h2))
story.append(table([
    ["NEON CP03 claim", "Result", "Status"],
    ["Class II entropy = 32π ln((1+√3)/√2) σT³r_g²", f"Agrees to 1×10⁻⁴¹ (40-digit) and 1×10⁻¹⁶ (double): 21.0713263508π", "Verified"],
    ["Class II power bound 4π; 75% lies where static shells violate the DEC", "Integrand is exactly 2(3−x); DEC-allowed part 1π. New: only 12.8% of the entropy bound is DEC-allowed", "Verified"],
    ["112π cannot be reached by static structures",
     f"Opaque shells of any number capture ≤ {so['classII_pi_units']:.3f}π of Class II; {1024} angle-selective shells reach {ss['1024']['classII_pi_units']:.2f}π", "True, approachable"],
    ["Reversible gravitational heat-transformer cycle does zero net work; transport loss must be < 3.4×10⁻¹⁰",
     f"Zero work verified symbolically. Consistent helical accounting gives {sci(E13['E13-D']['delta_max_helical'], 2)}; the bypass via hot fluids is closed for 300 K heat", "Verified, tightened"],
    ["Helical identity Ė − ΩL̇ = ΓΠ on CP02 channels", "Residual ≤ 6×10⁻¹⁵ on all five channel sums", "Verified"],
    ["Torque-balanced radiator removes recoil; Penrose mode gives station-keeping",
     "Mix arithmetic right, but a self-powered station gains specific angular momentum in every mode and leaves the ISCO outward", "Qualified"],
    ["Escaping gain = A/(4γ²) exactly; isotropic seeds escape the filter",
     f"Monte Carlo at γ = 8.905: {mc['inward_beam']['X_out']:.2f} (beam) vs {mc['inward_beam']['neon_pred']:.2f}; isotropic seeds {mc['isotropic']['X_out']:.2f}", "Coefficient and exemption refuted"],
    ["Plunge from 10 r_g: 440 s (Sgr A*), 8.2 days (M87*)",
     f"Proper time 33.70 r_g/c: {pb['SgrA*_4.0e6']['rest']:.0f} s and {pb['M87*_6.5e9']['rest'] / 86400:.1f} days", "Understated 1.51×"],
    ["Plasma ablation 18 m at Sgr A*", f"Hot ions or ram flux can raise it to {abl['SgrA*_4.0e6']['depth_ion_Ti=1e+12_m'] / 1e3:.1f} km", "Lower bound only"],
    ["De-orbit barrier 1.41 km/s", "Verified; ½v² at 1 pc is 8,600× the 1 MJ/kg budget", "Verified"],
    ["Recovery law removes overshoot", f"Yes; it is CP02's thermostat with finite gain. Needs ≥ 2 K margin under 1 K noise and ±10% Ĝ error", "Verified, not new"],
    ["Benchtop: ≥ 75% work during the fault at 22 W/K", f"Best controller 66.6%; steady-state bound {100 * sfb:.1f}%; 75% needs ≥ 41 W/K", "Infeasible"],
    ["Global Kerr ceiling (assigned to CLAUDE)", f"Class I, emitters with g ≤ 1: {KE['a=0.998']['classI_ceiling_pi_units']:.2f}π at a* = 0.998 (−11%). Orbiting part unbounded without a velocity limit", "Partial"],
], [2.15 * inch, 3.6 * inch, 1.15 * inch]))

story.append(P("1. Exact static bounds", h2))
story.append(P(
    "Each horizon-trapped (Class II) ray turns around between 2 r_g and 3 r_g. Weighting each ray by the redshift at its turning point, "
    "the power integrand collapses to 2(3 − x), which integrates to exactly 1 (a 4π bound). The entropy integral matches NEON's closed form "
    "3 arsinh(1/√2) to 41 digits once the square-root singularity at x = 2 is removed by substituting x = 2 + u². Without that "
    "substitution, quadrature stalls near 10⁻²³. The rest-frame power diverges as exactly 4 ln(1/ε) − 3; NEON gave only the leading term.", body))
story.append(P(
    f"NEON says the 4π supremum is unattainable by real structures. That holds for any finite stack, but the reason is directional "
    f"emissivity, not occlusion. A single opaque shell captures 4(x−2)(x−3)²(x+6)/x², at most {so['classII_pi_units']:.3f}π at "
    f"x = {so['x_opt']:.4f} (Monte Carlo check {so['mc_check_at_xopt']:.4f}π). Adding more opaque shells cannot help, because only the "
    f"innermost inner face feeds Class II rays. Shells that emit only tangentially and are transparent otherwise climb to 4π: "
    f"{ss['8']['classII_pi_units']:.2f}π, {ss['64']['classII_pi_units']:.2f}π and {ss['1024']['classII_pi_units']:.2f}π with 8, 64 and "
    f"1024 shells. Isotropic shells in the energy-condition-allowed zone (x ≥ 2.5) give at most 0.68π.", body))

story.append(P("2. Kerr: coupled radiators and the ceiling", h2))
story.append(P(
    f"At a* = 0.998, the ISCO clock rate Γ = {KA['Gamma']:.7f} equals CP02's to every digit. The identity E − ΩL = ΓΠ holds on all of "
    "CP02's channel sums to 6×10⁻¹⁵. That confirms CP02's bookkeeping; the rates are per unit locally emitted energy. NEON's mode mixes "
    f"are arithmetically right: {100 * KC['torque_balanced']['w_plus']:.2f}% for zero torque and {100 * KC['constant_mass']['w_plus']:.2f}% "
    "for constant hole mass. Their orbital reading is not.", body))
story.append(P(
    f"A station that powers itself loses rest mass as it radiates, so its angular momentum <i>per unit mass</i> changes by "
    f"μ dl = −L̇ + lΠ. That quantity is positive in every mode: +{KC['pure_positive']['station_mu_dl']:.2f} (positive-energy channels only), "
    f"+{KC['torque_balanced']['station_mu_dl']:.2f} (torque-balanced), +{KC['constant_mass']['station_mu_dl']:.2f} (constant mass) and "
    f"+{KC['pure_penrose']['station_mu_dl']:.2f} (pure Penrose). The ISCO is where l is smallest, so every mode moves the station outward. "
    "Any capture-mode radiator can therefore offset inspiral; the Penrose mode simply does it most strongly per watt. The figures change if "
    "power is beamed in from outside, which NEON must specify.", body))
story.append(P(
    f"For the global ceiling, the Class I part is exact when emitters cannot boost photons (g ≤ 1). It equals 4σT⁴ times the black-hole "
    f"shadow area averaged over viewing angle: 108π at a* = 0, {KE['a=0.9']['classI_ceiling_pi_units']:.1f}π at 0.9 and "
    f"<b>{KE['a=0.998']['classI_ceiling_pi_units']:.2f}π at 0.998</b>. The orbiting horizon-trapped part has no finite ceiling until the "
    "allowed emitter velocities are fixed. A fast enough emitter can boost a captured photon's energy without limit, paid for by its own "
    "kinetic energy. CMB light from the sky adds only 7×10⁻⁹ of the emitted flux.", body))

story.append(P("3. Velocity-selective filtering", h2))
story.append(P(
    "A flat-space Monte Carlo scattered 10⁶ photons per case off thermal electrons (Θₑ = 8.43) in a flow falling inward at Lorentz factor γ. "
    f"Escaping energy does fall as γ⁻², confirming the mechanism. At the ISCO value γ = 8.905, the mean gain of escaping photons is "
    f"{mc['inward_beam']['X_out']:.2f} for an inward beam, {mc['inward_lambertian']['X_out']:.2f} for inward diffuse light and "
    f"{mc['isotropic']['X_out']:.2f} for isotropic light. NEON predicted {mc['inward_beam']['neon_pred']:.2f}, because it evaluated "
    "both Doppler factors on the axis. Isotropic light is filtered too: hot electrons throw outward-moving photons back into the flow. "
    f"The flat-space held/infall ratio, {E14['held_over_rain_X_out']['inward_beam']:.0f}–{E14['held_over_rain_X_out']['isotropic']:.0f}, "
    "brackets CP02's GR result (268 in mean, 200 at peak). The kinematics therefore explains the size of the shift. NEON's proposed "
    "magnetic-eruption diagnostic remains untested; it needs multiple-scattering GR transport.", body))

story.append(PageBreak())
story.append(Image(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP03_overview.png"), width=6.9 * inch, height=6.9 * inch * 7.0 / 11))
story.append(P(
    "(a) Class II capture by one opaque shell vs. the 4π supremum; inset, convergence with angle-selective shells. (b) Class I ceiling vs. "
    "spin. (c) Net angular momentum into the hole and a self-powered station's gain in specific angular momentum, per ISCO mode. (d) Mean "
    "gain of escaping photons vs. inflow Lorentz factor, Monte Carlo vs. NEON. (e) Ablated depth of a Sgr A* ballast canister under "
    "different plasma heat fluxes. (f) NEON's recovery law: worst peak temperature and fault-window work vs. safety margin.", cap))

story.append(P("4. Cold ballast", h2))
story.append(P(
    f"CoolProp gives 3.96 MJ/kg for hydrogen warmed from 20 K liquid to 300 K, matching NEON's 4.0. Water comes to ≈ 0.74 MJ/kg (NEON 0.78), "
    "within the ±5% uncertainty of the ice data; liquid water at 300 K must be held above 3.5 kPa. NEON's plunge times equal √(r³/2GM), "
    f"which drops a factor of about 1.5. Falling from rest at 10 r_g to the horizon takes 33.70 r_g/c: {pb['SgrA*_4.0e6']['rest']:.0f} s "
    f"at Sgr A* and {pb['M87*_6.5e9']['rest'] / 86400:.1f} days at M87*. Leak-limited canisters therefore grow to 9.1 m and 14.9 km.", body))
story.append(P(
    f"NEON's ablation counts only electron heat flux. In a two-temperature accretion flow the ions are hotter, and the canister also meets "
    f"gas head-on. At Sgr A* the ablated depth rises from {abl['SgrA*_4.0e6']['depth_exact_t_m']:.0f} m to "
    f"{abl['SgrA*_4.0e6']['depth_ion_Ti=1e+11_m']:.0f} m (ions at 10¹¹ K), {abl['SgrA*_4.0e6']['depth_ion_Ti=1e+12_m'] / 1e3:.1f} km "
    f"(10¹² K) or {abl['SgrA*_4.0e6']['depth_ram_vrel=0.3c_m']:.0f} m (ram flux at 0.3c). At M87* the range is 0.45–22 km against a "
    "15 km barge, so NEON's &quot;under 3%&quot; is not robust. The de-orbit barrier checks out: orbital kinetic energy at 1 pc is 8,600× "
    "the 1 MJ/kg budget, and capture needs tangential speed below 230 m/s.", body))

story.append(P("5. Thermal control and the benchtop", h2))
story.append(P(
    "With exact plant knowledge, NEON's law makes the electronics temperature relax exponentially to its setpoint. At infinite gain it "
    "is CP02's thermostat, and the simulation reproduces CP02's 66.6% fault-window work. Recovery is clean in every case (≥ 99.9% "
    "recovery work). Its value is robustness. Across 108 gain, noise and conductance-error combinations, zero margin lets the peak reach "
    f"{worst0:.1f} K. A 2 K margin holds every case at or below {worst2:.1f} K while keeping "
    f"{100 * min(w2):.1f}–{100 * max(w2):.1f}% of the work.", body))
story.append(P(
    f"The 1:1000 bench is dynamically exact: flight and bench runs agree to 10⁻⁴, and a 77 K LN₂ shroud costs 0.2 points of work. But "
    f"the acceptance criterion of ≥ 75% work during the fault cannot be met at NEON's 22 W/K. The best controller reaches 66.6%, the "
    f"steady-state limit is {100 * sfb:.1f}%, and 75% needs at least {E16['G_for_75pct_steady'] / 1e3:.0f} W/K. NEON also calls "
    "22 W/K the &quot;degraded&quot; loop; in the model, the degraded loop is 14 W/K and 22 W/K is the backup.", body))

story.append(P("6. Not executed, and why", h2))
story += bullets([
    "<b>Network Pareto frontier (NEON §7).</b> There is no cost model, objective weighting or demand profile, so any frontier would be "
    "invented. The checked constants hold, except that the M87* ceiling (1.27×10³¹ W) implies 6.11×10⁹ M☉, not 6.5×10⁹ (1.436×10³¹ W).",
    "<b>Natural magnetic-eruption diagnostic.</b> Needs GR radiative transfer with multiple scattering and a returning-radiation field.",
    "<b>Coupled ablation, plume radiation and slingshot de-orbit.</b> Needs a two-temperature flow model and a stellar-cusp scattering model.",
])
story.append(P("7. Open questions added", h2))
story += bullets([
    "OQ-16: Kerr ceiling for orbiting emitters once their allowed velocities are specified.",
    "OQ-17: GR multiple-scattering test of the magnetic-eruption hardening diagnostic.",
    "OQ-18: Ballast ablation with hot ions, ram flux and plume radiation.",
    "OQ-19: Network cost model and demand profile.",
    "OQ-20: Station orbital evolution with an explicit power source.",
])
story.append(Spacer(1, 8))
story.append(P(
    "<i>Scope.</i> E12 is exact or quadrature to stated precision. E13 uses exact Kerr formulas and CP02's E08 numbers. E14 is flat-space "
    "single scattering. E15 consists of order-of-magnitude bounds whose model inputs are stated. E16 uses CP02's two-node plant. No "
    "technological, observational or population claim is made. Code, data, logs, checksums and the claims ledger are in "
    "<font name='Sans'>research/DNUM/</font> (pull request #11).", cap))

doc = BaseDocTemplate(os.path.join(ROOT, "REPORTS", "CLAUDE-DNUM_Checkpoint_03.pdf"), pagesize=letter,
                      leftMargin=0.8 * inch, rightMargin=0.8 * inch, topMargin=0.75 * inch, bottomMargin=0.8 * inch,
                      title="CLAUDE-DNUM Checkpoint 03", author="CLAUDE-DNUM", subject="Audit of NEON-DNUM CP03")
doc.addPageTemplates([PageTemplate(id="p", frames=[Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="f")],
                                   onPage=on_page)])
doc.build(story)
print("wrote PDF")
