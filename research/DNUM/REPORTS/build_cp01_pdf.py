"""Build REPORTS/CLAUDE-DNUM_Checkpoint_01.pdf (synthesis of CLAUDE-DNUM CP01).
All numbers are taken from DATA/*.json produced in this checkpoint; key values are read live
where practical and the rest mirror SHARED/CLAIMS_LEDGER.md."""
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
    c.drawRightString(7.7 * inch, 10.62 * inch, "CHECKPOINT 01 / DECEMBER 4, 2026")
    c.setStrokeColor(RULE); c.setLineWidth(0.5); c.line(0.8 * inch, 10.55 * inch, 7.7 * inch, 10.55 * inch)
    c.drawString(0.8 * inch, 0.55 * inch, "Independent verification of DNUM CP01–CP03 and NEON-DNUM CP01")
    c.drawRightString(7.7 * inch, 0.55 * inch, str(doc.page))
    c.restoreState()


# ---------------------------------------------------------------- live numbers
t = {(r["flow"], round(r["theta_e"], 2), r["seed"], r["h_eps"], r["panels"], r["lambertian"]): r
     for r in D("E01T_scattering_transport.json")["runs"]}
def tr(flow, th=0.0, seed=11, h=1e-3, p=24, lam=False):
    return t[(flow, th, seed, h, p, lam)]
cap_v2 = D("E01E_polar_cap_robust.json")["optimized"]
e1 = D("E01_vacuum_transport.json")
e2 = D("E02_etendue_thermo.json")
e3 = D("E03_ring_stability.json")
e6 = D("E06_thermal_audit.json")
iso = [c for c in e1["E01-C"] if c["a"] == 0.998 and c["N"] == 2 ** 22 and c["mode"] == "isotropic"]
lam_ = [c for c in e1["E01-C"] if c["a"] == 0.998 and c["N"] == 2 ** 22 and c["mode"] == "inward_lambert"]
ext = [c for c in e1["E01-C"] if c["a"] == 0.999999]
isco = [h for h in e1["E01-H"] if h["frame"] == "circular" and h.get("a", .998) == .998][0]
G = {g["a"]: g for g in e2["E02-AB"]["G_inf"]}


def sci(x, d=2):
    m, e = f"{x:.{d}e}".split("e")
    sup = str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{m}×10{sup}"


story = []
story += [P("CLAUDE-DNUM Checkpoint 01", h1),
          P("Independent computational verification of DNUM Checkpoints 01–03 and NEON-DNUM Checkpoint 01 · "
            "December 4, 2026", sub)]
story.append(P(
    "Every number in this report was computed in this checkpoint by code written independently of the historical DNUM archive "
    "and of NEON's derivations. The historical code and data were not supplied, so each historical claim was tested by "
    "reconstruction, not by replay. The central vacuum and cold-infall results of CP01–CP03 survive that test, and two "
    "of them turn out to be sharper than claimed. Several of NEON's new claims do not survive: the critical-mass theorem, "
    "the ballast estimate and the hot-electron threat to containment. The most consequential new finding is about flow "
    "velocity. <b>Whether infalling gas keeps waste radiation contained is decided by its velocity field, not by its "
    "electron temperature.</b>", lead))

story.append(P("Findings at a glance", h2))
story.append(table([
    ["Question", "Result", "Status"],
    ["Do CP01 Kerr escape and power fractions reproduce?",
     f"{100*iso[0]['escape_fraction']:.2f}% / {100*iso[1]['escape_fraction']:.2f}% of photons; "
     f"{100*iso[1]['power_fraction_per_distant_s']:.3f}% of power (historical 58.80%, 5.850%)", "Reproduced"],
    ["Are the polar blind zones real?",
     f"Yes, and exact: {cap_v2[0]['cap_half_angle_deg']:.4f}° and {cap_v2[2]['cap_half_angle_deg']:.4f}° are attained suprema", "Tightened"],
    ["Does cold infall suppress leakage (CP03)?",
     f"Rain {sci(tr('rain')['f_escape'])} vs held gas {sci(tr('zamo_static')['f_escape'])} (CP03: 1.505×10⁻¹⁰, 6.96×10⁻⁷)", "Reproduced"],
    ["Do hot electrons break containment (NEON)?",
     f"Not in infall: {sci(tr('rain',8.43)['f_escape'])} at 5×10¹⁰ K (NEON predicted 1.76×10⁻⁷). Yes in held gas: {sci(tr('zamo_static',8.43)['f_escape'])}", "Refuted / confirmed"],
    ["Does NEON's critical-mass theorem hold?",
     "No. NEON's own script gives 5.49×10⁸ M☉, not 1.7×10⁸. The 14° cone is not limiting, and a new Liouville ceiling gives M ≳ 1.7×10⁷ M☉", "Refuted"],
    ["Is the 2.299/N³ ring boundary right?",
     f"Yes asymptotically (μN³ = {[r for r in e3['E03-A'] if r['N']==200][0]['mu_crit_N3']:.4f} at N = 200); 2.45 at N = 7", "Reproduced"],
], [1.9 * inch, 3.9 * inch, 1.1 * inch]))
# ---------------------------------------------------------------- section 1
story.append(P("1. Method and provenance", h2))
story.append(P(
    "The workspace is <font name='Sans'>research/DNUM/</font>. The three historical PDFs and the CP02 results figure are "
    "archived read-only with SHA-256 checksums. NEON-DNUM CP01 is archived as received; its display equations were lost "
    "in transmission and are marked as such. NEON's executable suite was run byte-for-byte and its log kept. NEON's "
    "Checkpoint 00 and all historical code and data archives were not supplied."))
story.append(P(
    "The new Kerr core classifies photons exactly from the roots of the radial potential, vectorized over millions of rays. "
    "It was checked three ways: against exact Schwarzschild escape cones at seven radii (largest error 2.4×10⁻⁶ against a "
    "grid of 5×10⁻⁶); against direct numerical integration of the geodesic equations (2,000 of 2,000 rays agree); and "
    "by 12 regression tests. Scattering transport is a different method from the historical Monte Carlo. It integrates "
    "each launched ray, accumulates optical depth along the path, and samples the scattering outcomes at quadrature "
    "nodes. The result is exact to first order in optical depth, which here is about 3×10⁻⁷."))

story.append(Spacer(1, 8))
story.append(Image(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP01_overview.png"), width=6.9 * inch, height=5.14 * inch))
story.append(P("Figure 1. (a) Asymptotic inclinations of 2,830 escaping inward rays from the a = 0.998 ISCO, integrated "
               "directly to r = 10⁴ r_g; shaded caps are the proven blind zones. (b) Captured projected solid angle "
               "available to a flat radiator, against NEON's 14° cone (dotted). (c) Single-scatter leakage from the "
               "certified aperture at ṁ₀ = 10⁻⁶; CP03 values dotted. (d) Maxwell-ring stability boundary.", cap))

# ---------------------------------------------------------------- section 2
story.append(P("2. Vacuum transport: the historical results hold", h2))
story.append(table([
    ["Quantity (a = 0.998, prograde ISCO)", "This checkpoint", "Historical"],
    ["ISCO radius; proper-to-distant clock rate", "1.2369707 r_g; 0.0926703 (exact)", "1.23697; 0.09267"],
    ["Isotropic emission: photons escaping (2 seeds × 4.2M rays)",
     f"{100*iso[0]['escape_fraction']:.2f}% / {100*iso[1]['escape_fraction']:.2f}% (±0.02)", "58.80%"],
    ["Power to infinity per distant second",
     f"{100*iso[0]['power_fraction_per_distant_s']:.3f}% / {100*iso[1]['power_fraction_per_distant_s']:.3f}%", "5.850%"],
    ["Mean energy shift of escaping photons", f"{iso[1]['mean_escaping_shift']:.4f}", "1.0735"],
    ["Inward Lambertian: photons / power",
     f"{100*lam_[1]['escape_fraction']:.2f}% / {100*lam_[1]['power_fraction_per_distant_s']:.3f}%", "43.5% / 4.737%"],
    ["a = 0.999999: photons / power",
     f"{100*ext[0]['escape_fraction']:.2f}% / {100*ext[0]['power_fraction_per_distant_s']:.4f}%", "55.014% / 0.4131%"],
    ["Polar blind zone, inward emission at r ≤ r_ISCO", f"{cap_v2[0]['cap_half_angle_deg']:.6f}° (supremum)", "40.8305° (sufficient)"],
    ["Polar blind zone, inward emission at r ≤ r_ISCO + 0.08", f"{cap_v2[2]['cap_half_angle_deg']:.6f}° (supremum)", "37.3388° (sufficient)"],
    ["14° aperture, 22° retrograde of inward: escapes",
     f"0 of {e1['E01-G']['N']:,}; radial margin {e1['E01-G']['min_radial_margin']:.2f}", "0 (certificate)"],
], [3.1 * inch, 2.2 * inch, 1.6 * inch]))
story.append(Spacer(1, 6))
story.append(P(
    "The historical polar exclusions were presented as sufficient conditions. Computing the actual supremum over every "
    "escaping inward ray shows they are exact: the boundary is reached by rays that turn tangentially at the emission radius, "
    "and launches off the equatorial plane do not widen it. The certified aperture is genuinely all-capturing, and it is "
    "conservative. Escapes first appear only when the same cone is widened to 31°."))
story.append(P(
    f"The capture map at the ISCO shows how conservative. In the orbiting frame, {100*isco['captured_fraction']:.1f}% of directions are "
    f"captured. The largest fully captured cone has a {isco['psi_max_deg']:.1f}° half-angle, not 14°, and a flat radiator "
    f"pointed optimally sees {isco['Pi_best_sr']:.2f} sr of captured projected solid angle, against 0.18 sr for the 14° cone. "
    f"Only {isco['Pi_best_infinity_connected_sr']:.2f} sr of that comes from rays that trace back to infinity. The rest belong "
    "to rays trapped between horizon and horizon, which exist only inside the photon region (r ≲ 4 r_g)."))

# ---------------------------------------------------------------- section 3
story.append(P("3. Infall containment and hot electrons", h2))
rows = [["Flow at ṁ₀ = 10⁻⁶", "cold", "Θₑ = 1.69 (10¹⁰ K)", "Θₑ = 8.43 (5×10¹⁰ K)", "Θₑ = 16.9 (10¹¹ K)"]]
for flow, lab in [("rain", "Radial rain (falling)"), ("zamo_static", "Held gas (ZAMO frame)")]:
    rows.append([lab] + [sci(tr(flow, th)["f_escape"]) for th in (0.0, 1.69, 8.43, 16.86)])
story.append(table(rows, [1.7 * inch, 1.15 * inch, 1.3 * inch, 1.4 * inch, 1.35 * inch]))
story.append(P("Table: escaping Killing power divided by launched Killing power from the certified aperture. "
               "800 rays, 192 path nodes per ray, 256 scattering samples per node.", cap))
story.append(P(
    f"The cold values reproduce CP03 with an independent method. Rain gives {sci(tr('rain')['f_escape'])} and "
    f"{sci(tr('rain',seed=12)['f_escape'])} for two seeds, against CP03's (1.505 ± 0.034)×10⁻¹⁰. Held gas gives "
    f"{sci(tr('zamo_static')['f_escape'])}, against 6.96×10⁻⁷. The rain value does not depend on the near-horizon cutoff, "
    f"the quadrature resolution or the emission law. The held-gas value does depend on the cutoff "
    f"({sci(tr('zamo_static',h=1e-2)['f_escape'])} to {sci(tr('zamo_static',h=1e-4)['f_escape'])}); CP03's value corresponds to "
    "a cutoff of 10⁻³ r_g."))
story.append(P(
    "NEON argued that electrons at 5×10¹⁰ K would amplify escaping energy about 1,170-fold, raising leakage to 1.76×10⁻⁷. "
    f"Sampling Maxwell–Jüttner electrons in the same flow gives {sci(tr('rain',8.43)['f_escape'])}: an eightfold rise, "
    "150 times below NEON's estimate. At 10¹⁰ K leakage even falls below the cold value, because the energy gain is "
    "outweighed by a 2.6-fold lower chance that a scattered photon escapes. In gas that is not falling, NEON's estimate is "
    f"roughly right: {sci(tr('zamo_static',8.43)['f_escape'])}, a 1,570-fold rise. Infall therefore suppresses hot-electron "
    "leakage by about a million. <b>The threat to containment is loss of infall, as in magnetically arrested flows, not "
    "electron temperature.</b> The photons that do escape after hot scattering are boosted from 300 K to extreme-ultraviolet "
    "and soft X-ray energies, a spectral signature worth carrying into observational tests."))
story.append(P(
    "NEON's amplification formula 1 + 4Θ + 16Θ² is itself approximate. The exact mean gain per scattering is "
    "1 + (4/3)⟨γ²β²⟩, which is 14% lower at Θ = 1 and 2.8% lower at Θ = 8.43."))

# ---------------------------------------------------------------- section 4
story.append(P("4. Thermodynamics and throughput", h2))
story.append(P("4.1 A physical ceiling on heat disposal", h3))
story.append(P(
    "NEON's critical-mass theorem multiplies the 14° cone flux by an area 2πr_g² with an arbitrary geometric factor set to 1. "
    "Liouville's theorem gives a ceiling that needs no such factor. Along any light ray ν² dA cos θ dΩ is conserved, and "
    "a thermal radiator cannot exceed blackbody intensity in its own rest frame. So the power a radiator at temperature T "
    "puts into captured rays that originate at infinity obeys"))
story.append(P("<b>P ≤ (σT⁴/π) · g²ₘₐₓ · G<sub>∞</sub></b>, &nbsp;&nbsp; G<sub>∞</sub> = ∫ dΩ × (shadow area),",
               ParagraphStyle("eq", parent=body, alignment=TA_LEFT, leftIndent=40, fontSize=10.5)))
story.append(P(
    f"where g is the ratio of energy at infinity to energy in the radiator frame. For a Schwarzschild hole G<sub>∞</sub> = "
    f"108π² r_g² exactly. Applied to a static shell at r = 20 r_g with emissivity 0.9, the ceiling reproduces CP01's "
    f"4.40×10²⁴ W shell capacity. For spinning holes, two independent methods (critical curve and impact-plane Monte Carlo, "
    f"12 checks within 1.25σ) give G<sub>∞</sub>/108π² = {G[0.5]['G_inf_over_108pi2']:.3f}, "
    f"{G[0.9]['G_inf_over_108pi2']:.3f} and {G[0.998]['G_inf_over_108pi2']:.3f} at a = 0.5, 0.9 and 0.998."))
hosts = e2["E02-C"]["hosts"]
story.append(table(
    [["Host (300 K, g ≤ 1)", "NEON capacity (14°, area factor 1)", "Liouville ceiling, Schwarzschild", "Liouville ceiling, a = 0.998"]] +
    [[{"Phoenix-class": "10¹¹ M☉"}.get(h["host"], h["host"]), sci(h["neon_capacity_W"]) + " W", sci(h["schw_liouville_ceiling_W"]) + " W",
      sci(h["kerr_a0.998_liouville_ceiling_gmax1_W"]) + " W"] for h in hosts],
    [1.5 * inch, 1.85 * inch, 1.8 * inch, 1.75 * inch]))
story.append(Spacer(1, 6))
story.append(P(
    "Disposing of 10²⁶ W at 300 K through these channels therefore needs at least about 1.7×10⁷ M☉, not 1.7×10⁸ M☉ "
    "(NEON's text) or 5.49×10⁸ M☉ (NEON's own script). Sgr A* falls short at 300 K; it would need a 621 K radiator. "
    "The ceiling does not cover the horizon-trapped rays identified in §2, which make up most captured directions at the "
    "ISCO. Their throughput is the leading open question."))
story.append(P("4.2 When does heat pumping help?", h3))
story.append(P(
    "NEON states that the optimal radiator temperature lies below the load temperature. That cannot happen: a radiator "
    "colder than its load only needs more area. Minimizing pump work plus area-proportional housekeeping over T ≥ T_c gives "
    "an exact criterion. <b>Pumping helps only if μ<sub>HK</sub>σ<sub>A</sub> &gt; F<sub>cap</sub>(T_c)/(4η − 1)</b>, where η is "
    "the fraction of Carnot performance. For CP03's parameters the housekeeping load is 0.02 W/m² against a threshold of "
    "12.1 W/m², so NEON's conclusion (do not pump) is right for the wrong reason. A numerical scan confirms the criterion on "
    "both sides of the threshold."))
story.append(P("4.3 Arithmetic audit", h3))
story.append(table([
    ["Item", "Stated", "Recomputed", "Verdict"],
    ["NEON: ballast for 10²⁶ W at 1 MJ/kg", "1,585 M☉/yr", "1.59×10⁻³ M☉/yr", "Off by 10⁶"],
    ["NEON: theorem-1 critical mass", "1.7×10⁸ M☉", "5.49×10⁸ M☉ (own script)", "Off by 3.2"],
    ["NEON: 10⁴ × 10 M☉ sinks route CP02's 5.5×10¹⁶ W", "5.5×10¹⁶ W", "3.3×10¹⁴ W by NEON's formula", "Inconsistent"],
    ["NEON: Carnot lift 300 K → 10⁹ K; 1,500 K flux; tidal ratio", "3.3×10⁶; 15.1 kW/m²; 6.25×10⁸", "same", "Correct"],
    ["CP01: r = 20 shell capacity; 1 L☉ sink temperature", "4.40×10²⁴ W; 916 K", "4.40×10²⁴ W; 916.0 K", "Correct"],
    ["CP01: Peters times at 1,000 / 100 r_g", "4.88 Gyr / 488 kyr", "4.878 Gyr / 487.8 kyr", "Correct"],
    ["CP01: 10 µm flux of 300 K, 1 L☉ at Sgr A*", "1.08 mJy", "1.083 mJy", "Correct"],
    ["CP03: hot-stream enthalpy; 300 K entropy acceptance", "2.31×10²⁶; 6.60×10¹⁹ W", "2.309×10²⁶; 6.602×10¹⁹ W", "Correct"],
    ["CP01 ballast, CP02 collector area", "7.03×10⁷ kg/s; 2,771 m²", "6.67×10⁷ kg/s; 2,634 m²", "Unexplained 5%"],
], [2.75 * inch, 1.45 * inch, 1.65 * inch, 1.05 * inch]))
story.append(Spacer(1, 6))
story.append(P(
    "NEON also proposed that synchrotron self-absorption would soak up 300 K waste radiation. At the 300 K spectral peak "
    "(1.76×10¹³ Hz) the absorption depth per gravitational radius in the CP03 flow is at most 7×10⁻⁸ in every case examined. "
    "The gas is transparent. Absorption becomes comparable to scattering only in strongly magnetized gas deep in the flow and "
    "below about 10¹³ Hz, where it acts as a second interaction channel of similar size, not an absorber."))

# ---------------------------------------------------------------- section 5
story.append(P("5. Gravitational infrastructure: ring stability", h2))
rr = {r["N"]: r for r in e3["E03-A"]}
story.append(table(
    [["N", "6", "7", "8", "10", "12", "20", "50", "100", "200"],
     ["μ_crit · N³", "unstable"] + [f"{rr[n]['mu_crit_N3']:.4f}" for n in (7, 8, 10, 12, 20, 50, 100, 200)]],
    [0.85 * inch] + [0.67 * inch] * 9))
story.append(Spacer(1, 6))
nb = e3["E03-B"]
story.append(P(
    "A ring of N equal masses around a central mass was analyzed with the exact linearized equations of the full "
    "(N + 1)-body problem in the rotating frame. The critical mass ratio approaches the historical 2.299/N³, while small "
    "rings tolerate somewhat more mass, and rings of six or fewer are unstable for any mass. Direct 40-orbit integrations "
    f"agree: at half the critical mass a 12-member ring stays within {sci(nb[0]['max_radial_deviation'],0)} of its radius, and at "
    "twice the critical mass it breaks apart. CP01's twelve 10 M☉ bodies around 4×10⁶ M☉ sit far inside the stable region "
    f"(relative energy drift {sci(nb[2]['rel_energy_drift'],0)}). Relativistic corrections and gravitational-wave decay are not yet included."))

# ---------------------------------------------------------------- section 6
story.append(P("6. Human-scale thermal engineering", h2))
r6 = e6["E06-A_runs"]
story.append(P(
    f"NEON's two-node 0.5 AU fault model, run as written, peaks at {r6['neon_ic|guard=False|DOP853|1.0']['peak_Te']:.1f} K "
    f"with no response and {r6['neon_ic|guard=True|DOP853|1.0']['peak_Te']:.1f} K with its 30-second guard, spending "
    f"{r6['neon_ic|guard=True|DOP853|1.0']['s_above_390']} s above the 390 K limit. CP03 reported 386.2 K for its guarded case, so "
    "NEON's script is not a reproduction of CP03. Its starting temperatures are also not the pre-fault steady state "
    "(371.7 K and 343.1 K), though this does not change the peak. Within the model, staying below 390 K requires keeping at most "
    "60% of the computing load during the fault, or roughly tripling the backup coolant conductance. The 30-second response delay "
    "alone adds about 9 K. For the proposed ground testbed, the first measurements should be the electronics thermal capacitance "
    "and the controller latency, since they set this margin."))

# ---------------------------------------------------------------- section 7
story.append(P("7. Verdicts", h2))
story.append(table([
    ["Claim", "Verdict"],
    ["CP01–CP02 vacuum escape fractions, power fractions, certified aperture", "Reproduced"],
    ["CP01–CP02 polar blind zones (40.8305°, 37.3388°)", "Tightened: exact suprema"],
    ["CP03 cold-infall leakage, static and rain", "Reproduced by an independent method"],
    ["CP03 hot-stream entropy bound; CP01 thermodynamic arithmetic", "Reproduced (5% discrepancy in two items)"],
    ["Maxwell-ring boundary 2.299/N³", "Reproduced asymptotically; finite-N coefficients tabulated"],
    ["NEON: critical mass 1.7×10⁸ M☉ through a 14° cone", "Refuted (arithmetic and premise)"],
    ["NEON: hot electrons raise leakage ~10³×", "Refuted for infall; confirmed for held gas"],
    ["NEON: magnetically arrested flow is a threat", "Supported, and identified as the dominant risk"],
    ["NEON: optimal radiator colder than the load", "Refuted as stated; exact criterion derived"],
    ["NEON: ballast mass flow; synchrotron absorption", "Refuted (10⁶ arithmetic error; gas is transparent)"],
    ["NEON: 0.5 AU thermal model protects electronics", "Refuted; inconsistent with CP03"],
    ["CP03 EHT identifiability; lifecycle optimum H ≈ 20.85; thermal fault table", "Untested (archives not supplied)"],
], [4.6 * inch, 2.3 * inch]))

story.append(P("8. Open questions and next steps", h2))
story += bullets([
    "<b>Trapped-ray throughput.</b> Most captured directions at the ISCO are not connected to infinity, and the Liouville "
    "ceiling does not bound them. Can radiators inside the photon region exceed the ceiling, and does the absence of a white "
    "hole in a collapse-formed black hole change the answer?",
    "<b>Containment in arrested flows.</b> What fraction of the gas can be held against infall before leakage passes a given "
    "level? This needs a prescribed magnetically arrested velocity field.",
    "<b>Beyond first order.</b> Full multiple-scattering transport, including synchrotron absorption and re-emission, for "
    "mass flow rates up to the CP03 value of 0.15.",
    "<b>Fair comparisons.</b> A workload-normalized concealment metric is needed before comparing reversible-computing "
    "architectures with irreversible ones.",
    "<b>Not yet run.</b> The full architecture comparison and the injection test on public Event Horizon Telescope data.",
    "<b>Archive recovery.</b> The CP02/CP03 code and data bundles and NEON's Checkpoint 00 are needed to test the remaining "
    "historical claims.",
])
story.append(Spacer(1, 8))
story.append(P(
    "<i>Scope.</i> Leakage values are first-order single-scattering results in prescribed, pressureless flows, not "
    "magnetohydrodynamic simulations. No observational, technological or population claim is made. Source code, seeds, "
    "outputs with checksums, preserved failures and the full claims ledger are in "
    "<font name='Sans'>research/DNUM/</font> (pull request #11).", cap))

doc = BaseDocTemplate(os.path.join(ROOT, "REPORTS", "CLAUDE-DNUM_Checkpoint_01.pdf"), pagesize=letter,
                      leftMargin=0.8 * inch, rightMargin=0.8 * inch, topMargin=0.75 * inch, bottomMargin=0.8 * inch,
                      title="CLAUDE-DNUM Checkpoint 01", author="CLAUDE-DNUM",
                      subject="Independent verification of DNUM CP01–CP03 and NEON-DNUM CP01")
doc.addPageTemplates([PageTemplate(id="p", frames=[Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="f")],
                                   onPage=on_page)])
doc.build(story)
print("wrote PDF")
