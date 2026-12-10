"""Build REPORTS/CLAUDE-DNUM_Checkpoint_04.pdf. Numbers are read from DATA/E17-E21 JSON."""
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
    c.drawRightString(7.7 * inch, 10.62 * inch, "CHECKPOINT 04 / DECEMBER 5, 2026")
    c.setStrokeColor(RULE); c.setLineWidth(0.5); c.line(0.8 * inch, 10.55 * inch, 7.7 * inch, 10.55 * inch)
    c.drawString(0.8 * inch, 0.55 * inch, "Directive 06: orbiting radiators, diagnostics, ballast, control, comparative advantage")
    c.drawRightString(7.7 * inch, 0.55 * inch, str(doc.page))
    c.restoreState()


def sci(x, d=2):
    m, e = f"{x:.{d}e}".split("e")
    sup = str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{m}×10{sup}"



E17, E18, E18b, E19, E20, E21 = (D(f) for f in ["E17_kerr_orbit_sweep.json", "E18_compton_degeneracy.json", "E18b_mc_uncertainty.json",
                                                "E19_ballast_exergy.json", "E20_robust_control.json", "E21_comparative_advantage.json"])
R17 = {round(d["r"], 3): d for d in E17["rows"]}; B17 = E17["budget"]
F = E18["F_gamma"]["8.9054"]; PR = list(E18["degeneracy_pairs"].values())
H2 = E19["E19-A"]["rows"]["Hydrogen"]; RS = E20["results"]
pk = lambda s, c: RS[f"{s}|{c}"]["peak_max"]

story = [P("CLAUDE-DNUM Checkpoint 04", h1),
         P("Directive 06: orbiting Kerr radiators, spectral velocity diagnostics, ballast exergy, robust thermal control, "
           "and comparative advantage · December 5, 2026", sub)]
story.append(P(
    "Directive 06 widens the program from bounds to architecture. This checkpoint tests the parts that can be computed without invented "
    "inputs, in six experiments (E17–E21, plus an uncertainty run). <b>The physics results sharpen. Several architectural hypotheses "
    "fail explicit break-even tests.</b> Radiation recoil cannot steer a station inside an accretion flow, and spectral hardness cannot "
    "measure inflow speed without an independent temperature. Cold ballast pays only if nature delivers it cold. Time-dilated archives "
    "and cryogenic computing nodes lose to simpler alternatives under stated cost models. And concentrating activity makes it easier "
    "to detect, not harder, unless the emission is hidden.", lead))

story.append(P("Findings at a glance", h2))
story.append(table([
    ["Question", "Result", "Status"],
    ["Can photon recoil steer near-ISCO stations (Penrose actuator)?",
     f"Recoil scale {sci(B17['P_rad_scale_Pa'], 1)} Pa; plasma drag wins above ~1 cm⁻³ (accretion flow: 10⁶–10⁷). No station-keeping at the ISCO itself; self-powered radiators always drift outward", "Qualified"],
    ["Does escaping hardness measure inflow speed?",
     f"Suppression at γ = 8.9 ranges {F['8.43']:.4f}–{F['0.25']:.3f} with electron temperature: not A/γ². Spectral shape separates the cases only for γ ≳ 4", "Needs independent Θₑ"],
    ["Is cold ballast a net gain?",
     f"Re-cooling H₂ costs {H2['W_over_dh']:.1f}× the heat it absorbs; natural supply 10²–10⁵× short", "Only if delivered cold"],
    ["Are near-ISCO archives useful (H12, N2)?", "×10.8 time dilation vs ×10¹⁷–10¹⁵¹ from cryogenic storage; retrieval 2.9×10¹⁶ J/kg", "No advantage"],
    ["Is cold computing optimal (H12, N3)?", "Only if power systems weigh ≳ 73 kg/W; otherwise the mass-optimal temperature is 280–1,560 K", "Rarely"],
    ["Does concentration hide civilizations (H13)?", "Flux-limited counts scale as N^(−1/2) at fixed total power: fewer, brighter nodes are more detectable", "Counterexample"],
    ["Which thermal controller survives compound faults?",
     f"MPC ≤ {pk('compound+pump2%', 'mpc'):.1f} K; NEON law {pk('compound+pump2%', 'neon'):.2f} K (marginal); fixed shed {pk('compound+pump2%', 'shed'):.1f} K", "Closed loop required"],
    ["Synthesis: (1−β)/(1+β) → 1 for fast infall?", "No: it tends to 1/(4γ²)", "Refuted"],
], [2.0 * inch, 3.8 * inch, 1.1 * inch]))

story.append(P("1. Orbiting Kerr radiators", h2))
story.append(P(
    f"A flat radiator was placed on prograde circular orbits at eight radii around a black hole with spin 0.998. Negative-energy "
    f"(Penrose) channels vanish exactly at the ergosphere edge, r = 2, as they must. Captured Killing power peaks near r ≈ 3 "
    f"({R17[3.0]['E_captured']:.2f} σT⁴/π per unit local emission), where capture is still large but no channel carries negative energy. "
    "At the ISCO it is only "
    f"{R17[1.237]['E_captured']:.3f}. Every orbit outside the ISCO is radially and vertically stable. At the ISCO the radial restoring "
    "force vanishes and l is minimal, so no torque can hold a station there. A self-powered radiator gains specific angular momentum at every "
    "radius and drifts outward, over about 6 million years for 1 kg/m² at 300 K.", body))
story.append(P(
    f"As an actuator, photon recoil is weak. Its pressure scale is {sci(B17['P_rad_scale_Pa'], 1)} Pa. Ram pressure from plasma moving "
    f"at 0.1c exceeds it above {B17['n_max_cc_for_recoil_gt_drag|vrel=0.1c']:.0f} cm⁻³. Near Sgr A*, where the flow has 10⁶–10⁷ cm⁻³, "
    f"drag is ten million times larger. Gravitational-wave reaction matters only for stations above {sci(B17['station_mass_kg_GW_equals_recoil|Sigma=1kg/m2,r=2'], 1)} kg. "
    "Recoil control is possible only in near-vacuum.", body))

story.append(P("2. Can spectral hardness measure inflow speed?", h2))
story.append(P(
    f"Using exact relativistic transformations for every angle, the energy suppression of escaping photons at the ISCO inflow speed is "
    f"{F['8.43']:.4f} for electrons at Θₑ = 8.43, {F['1.0']:.3f} at Θₑ = 1 and {F['0.25']:.3f} at Θₑ = 0.25. Cool electrons are suppressed "
    "far less, so hardness alone mixes temperature and speed. Pairs of moving hot gas and static cooler gas with the same mean energy "
    f"differ in spectral width at high speed ({PR[0]['moving']['logE_sd_ew']:.2f} vs {PR[0]['static']['logE_sd_ew']:.2f} dex at γ = 8.9). "
    f"They are indistinguishable at γ = 2 ({PR[2]['moving']['logE_sd_ew']:.2f} vs {PR[2]['static']['logE_sd_ew']:.2f}). The falsifiable "
    "prediction is conditional: with Θₑ measured independently and above ~4, stalling a γ ≈ 9 inflow hardens scattered returning light "
    "by 200–250×. Eight-seed runs give Monte Carlo errors of 3–5%. They also correct CP03's diffuse-illumination value from 6.63 to "
    f"{E18b['inward_lambertian']['mean']:.2f} ± {E18b['inward_lambertian']['sem']:.2f}; no conclusion changes.", body))

story.append(Spacer(1, 4))
story.append(Image(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP04_overview.png"), width=6.9 * inch, height=6.9 * inch * 7.0 / 11))
story.append(P(
    "(a) Captured étendue, its negative-energy part and captured Killing energy vs orbit radius. (b) Radiation recoil vs plasma drag. "
    "(c) Escaping-energy suppression vs inflow Lorentz factor for four electron temperatures. (d) Moving hot gas vs static gas with the same "
    "mean: 10–50–90% energy quantiles. (e) Worst peak electronics temperature under compound faults. (f) Mass-optimal computing temperature "
    "vs power-system specific mass.", cap))

story.append(P("3. Cold ballast", h2))
story.append(P(
    f"Hydrogen warmed from 20 K to 300 K absorbs {H2['dh_MJkg']:.2f} MJ/kg. It takes up {H2['entropy_per_J_vs_300K_radiator']:.1f}× more "
    f"entropy per joule than a 300 K radiator emits. But making it cold again with the same 300 K system needs at least {H2['W_min_rej300_MJkg']:.1f} MJ/kg "
    "of work. Doing it passively at 20 K needs 51,000× the radiator area of simply radiating the waste heat at 300 K. Ballast is a net gain "
    "only if it arrives cold. The preserved requirement (1.587×10⁻³ M☉/yr for 10²⁶ W) is ~160× the usual Bondi-rate estimate for Sgr A* "
    "and ~10⁵× its near-horizon inflow. Larger reservoirs exist, but delivering them meets the CP03 de-orbit barrier.", body))

story.append(P("4. Thermal control under compound faults", h2))
story.append(P(
    f"The fault was made 10% worse than the controllers' model and combined with 1 K noise, a 1 K sensor bias, a 10% conductance error "
    f"and pump heat. Under these conditions the fixed 58% shed reaches {pk('compound+pump2%', 'shed'):.1f} K. NEON's law with a 2 K "
    f"margin reaches {pk('compound+pump2%', 'neon'):.2f} K, a marginal failure. Model-predictive control holds "
    f"{pk('compound+pump2%', 'mpc'):.1f} K for 1–2 points less work; note that its model included the pump heat. The bench is "
    "practical: about 20 kg/h of liquid nitrogen and a 1.2 m plate, within standard thermal-vacuum facilities.", body))

story.append(P("5. Comparative advantage and concentration", h2))
story.append(P(
    "Directive 06 proposes that functions specialize across gravitational environments (H12) and that this concentrates activity and makes "
    "it hard to see (H13). Two of NEON's five node classes fail simple break-even tests. Time-dilated archives gain ×10.8, while "
    "cooling the same archive slows thermally driven decay by factors of 10¹⁷ or more; bringing a kilogram back from the ISCO also costs "
    "2.9×10¹⁶ J. Under a mass budget, computing is cheapest per kilogram at T* = (3Σ_r/(ε m_g σ))^¼. That is several hundred kelvin for "
    "realistic power systems, and only ≳ 73 kg/W systems favour 30 K. On H13: at fixed total power, splitting it among N nodes gives "
    "flux-limited detections ∝ N^(−1/2). Concentration therefore helps detection unless the emission is captured. "
    "The full network optimization and population models were not run, because they need cost data and priors the program has not set.", body))

story.append(P("6. Preprint readiness", h2))
story.append(table([
    ["Track", "Core statement", "Status", "Blockers"],
    ["P01 Radiative bounds", "112π static supremum, exact entropy integral; Kerr Class I 4σT⁴⟨A⟩", "Draftable (static)", "Systematic prior art; Kerr Class II needs a velocity constraint"],
    ["P02 Compton filtering", "Inflow suppresses escaping hot-electron Comptonization; depends on Θₑ", "Needs one experiment class", "GR multiple scattering, broadband seeds, prior art, forward model"],
    ["P03 Industrial thermodynamics", "Conditional limits: ballast, transformers, recoil, thermal guard", "Not yet", "Ablation model, supply audit, controller proof"],
    ["P04 Comparative advantage", "Break-even conditions; detectability scaling", "Not yet", "Cost data, population priors"],
], [1.35 * inch, 2.45 * inch, 1.2 * inch, 1.9 * inch]))
story.append(Spacer(1, 6))
story.append(P(
    "Prior art, from a preliminary search only: P01 must be placed against Jowsey & Visser (arXiv:2105.06650), Eddington capture spheres and "
    "Bardeen's shadow; P02 against bulk-motion Comptonization (Blandford & Payne 1981; Titarchuk et al.; Laurent & Titarchuk) and "
    "plunging-region studies (arXiv:2504.15486, 2206.12018); P03 against Penrose-process and radiation-reaction literature "
    "(arXiv:2601.19616; gr-qc/9512018). No novelty is claimed.", cap))
story.append(P(
    "<i>Scope.</i> E17 uses exact Kerr geodesic classification with a sampled sky. E18 is flat-space single scattering. E19 uses CoolProp "
    "plus approximate ice data and literature supply rates (flagged). E20 uses the CP02 plant. E21 consists of closed forms evaluated on "
    "labelled illustrative grids. No technological, observational or population claim is made. Everything is in "
    "<font name='Sans'>research/DNUM/</font> (pull request #11).", cap))

doc = BaseDocTemplate(os.path.join(ROOT, "REPORTS", "CLAUDE-DNUM_Checkpoint_04.pdf"), pagesize=letter,
                      leftMargin=0.8 * inch, rightMargin=0.8 * inch, topMargin=0.75 * inch, bottomMargin=0.8 * inch,
                      title="CLAUDE-DNUM Checkpoint 04", author="CLAUDE-DNUM", subject="Directive 06 execution")
doc.addPageTemplates([PageTemplate(id="p", frames=[Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="f")],
                                   onPage=on_page)])
doc.build(story)
print("wrote PDF")
