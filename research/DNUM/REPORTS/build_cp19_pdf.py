"""Build REPORTS/CLAUDE-DNUM_Checkpoint_19.pdf and CLAUDE-DNUM-CP19.md. Headline numbers are read from DATA/E86–E92 JSON."""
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
    c.drawRightString(7.7 * inch, 10.62 * inch, "CHECKPOINT 19 / DECEMBER 6, 2026")
    c.setStrokeColor(RULE); c.setLineWidth(0.5); c.line(0.8 * inch, 10.55 * inch, 7.7 * inch, 10.55 * inch)
    c.drawString(0.8 * inch, 0.55 * inch, "Principal Research Checkpoint 04: proper-resource theorem and industrial architecture")
    c.drawRightString(7.7 * inch, 0.55 * inch, str(doc.page))
    c.restoreState()


def sci(x, d=2):
    m, e = f"{x:.{d}e}".split("e")
    sup = str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{m}×10{sup}"

# ---------------------------------------------------------------- content
e7 = D("E87_cavity_radius_coefficient.json"); e9 = D("E89_industrial_optimizer_audit.json"); e2 = D("E92_bounce_perturbation_transfer.json")
W_ = W = 6.9 * inch
B = []
def H2(t): B.append(("h2", t))
def Pp(t): B.append(("p", t))
def bl(*i): B.append(("bul", list(i)))
def tb(rows, fr): B.append(("tbl", rows, [W_ * f for f in fr]))
def fig(f, cpt): B.append(("fig", f, cpt, 0.95))
v7 = e7["verdict"]; adm = [r for r in e7["B_full_GR_search"] if "ratio_fine" in r]
sm = e9["summary"]; lc = e9["lifecycle_1Gyr_medians"]; pb = e9["probabilities"]
inh = e2["feature_inheritance"]
Pp("<b>Input.</b> DNUM Principal Research Checkpoint 04 (PR04) and Verification Order 04, archived in "
   "<i>PRINCIPAL/DNUM-Principal-Research-Checkpoint-04.md</i>. <b>Executed:</b> E86 (independent verification of the CL-127 proof and thin shells), "
   "E87 (cavity-radius constant), E88 (resource–access, volume, strength, stability), E89 (industrial optimizer audit), E90 (industrial observability "
   "and attribution), E91 (relativistic computing beyond equilibrium) and E92 (perturbations through a bounce). 13 new tests (146/146 pass). "
   "Standalone proof: <i>MATH/CL127_proof.md</i>. Full audit: <i>CLAUDE/COUNTEREXAMPLES/C19_principal_PR04_audit.md</i>.")
Pp("<b>Headline.</b> The CL-127 theorem, ln D ≤ 2√2 (G/c²)∫dM_p/r, is confirmed by a derivation independent of the E83 code, with interval-arithmetic "
   "certificates for every polynomial sign condition. <b>Embedded thin shells are now proved (OQ-90 closed).</b> The cavity-radius constant is bracketed: "
   f"<b>{v7['proved_lower']:.3f} ≤ κ ≤ {v7['best_admissible_full_GR']:.3f}</b> (weak-field limit {v7['weak_field_limit']:.3f}). The near-sharp configurations are radially "
   "unstable. The industrial audit corrects E85's central latency (6.7 ns → 245–304 s) and its accretion efficiency, and supersedes PR04's lifecycle numbers. "
   "Novelty of the theorem is still not established: the full-text literature is blocked by the network policy.")
fig("CLAUDE-DNUM-CP19_overview.png",
    "Figure 1. (a) Causal stiff stars p = ρ − ρ_s approach the CL-127 bound (ratio → 1) but lose radial stability at the first mass maximum (red). "
    "Purple: the best DEC-admissible M_p/(R_c ln D) found in full GR, with the proved lower bound and the weak-field limit. "
    "(b) E89 acquired fuel (5–95 %) and natural consumption. (c) E90: the fraction of waste heat a black hole captures, and the radiator temperature this forces. "
    "(d) E92: Bogoliubov mixing |β_k|² through the bounce; grey is below the numerical floor.")
H2("1 · Theorem consolidation (items 1, 10)")
tb([["Check", "Result"],
    ["Einstein tensor → structure equations and both integral identities", "Rederived symbolically from the metric; residuals 0 (E86 A)."],
    ["Certificate decomposition", "v-coefficient −√2/(2√(1−x)) (worst v = u); u-slope exactly 1 (exact)."],
    ["Polynomial sign conditions (σ = √(1−x))",
     "β cubic > 0 on (0,1] (interval lower bound 0.174); disc₊ = σ²(1−σ²)(√2σ−1)²/(2σ⁶) ≥ 0; disc₋ ≥ 0 for σ ≤ 0.37075 and B₋ ≥ 0 for σ ≥ 0.29644 (overlapping cover; interval bound 5×10⁻¹³)."],
    ["Closed form", "b(x) = x − ln(1−x) + 3√2√(1−x) − √2(2−x)/(4√(1−x)) − 5√2/2, b(0) = 0."],
    ["Thin shells (OQ-90)", "Across any DEC surface layer, embedded or not, the certificate rate is c·u with c = 1 + (√2/2)(1−ν)/√(1−x) ≥ 1, independent of z: "
     "the jump margin is ≥ Δx > 0. 400 random embedded layers: minimum margin 0.016. <b>Closed.</b>"],
    ["Sharp construction", "Causal isotropic EOS p = ρ − ρ_s: ratio 0.40 → 0.968 as ρ_c/ρ_s → 10¹⁵. 2√2 is optimal for the weighted-radius form."]],
   [0.3, 0.7])
bl("<b>Novelty.</b> Buchdahl, Ivanov 2002, Andréasson 2006/2008, Karageorgis & Stalker 2008 and Visser 2003 are known at snippet level only. "
   "arxiv.org is refused by the session's network policy, and the environment change could not be approved from the mobile app. No novelty claim is made.",
   "<b>Failed methods preserved.</b> The E83 HJB value function and a new coarse-collocation optimisation for OQ-89 both produced inadmissible 'optima'. "
   "Numerical optimal control near x → 1 must be re-integrated accurately before it is believed.")
H2("2 · Cavity-radius constant κ (item 2, OQ-89)")
tb([["Regime", "κ = M_p/(R_c ln D) (geometrized)", "Method"],
    ["Proved lower bound", f"{v7['proved_lower']:.4f} = 1/(2√2)", "CL-127 with r ≥ R_c"],
    ["Weak field, ln D → 0", f"{v7['weak_field_limit']:.5f} (matter to 1.81 R_c)", "linear programme, Richardson-extrapolated"]] +
   [[f"Full GR, ln D = {r['lnD']:.3f}", f"{r['ratio_fine']:.3f} (x_max {r['xmax']:.2f})", "spline DE search; DEC re-checked at 16 000 points"] for r in adm] +
   [["Full GR, ln D 6–8", "no admissible optimum found", "—"],
    ["Coarse collocation (failed)", "reported 0.37–0.52", "re-integration: DEC violated by 0.10–0.48"]],
   [0.3, 0.38, 0.32])
Pp(f"Hence <b>0.354 ≤ κ ≤ {v7['best_admissible_full_GR']:.3f}</b>. The search results are not monotone in ln D, which reflects optimiser reach. κ remains open.")
H2("3 · Resource–access, volume and material bounds (items 3–4, E88)")
bl("<b>D ≤ min[exp(2√2GM_p/(c²R_c)), c t_RTT/(2R_c)]</b> is confirmed as a <i>necessary</i> condition. It is not sufficient. PR04 widget: the binding constraint is latency (D ≤ 1.499×10⁸).",
   "Finite operational volume V_op at the wall needs a cavity shell of thickness δ_min = R_c − (R_c³ − 3V_op/4π)^{1/3}; every node-to-node latency scales by D. "
   "Envelope transit ∝ D R_c/c is <b>not proved</b> (OQ-88 carried).",
   "Proper volume V_p ≥ c²R_c ln D/(2√2Gρ_max). At R_c = 1 m, D = 10¹⁰: water 1.1×10²⁵ m³, iron 1.4×10²⁴, osmium 4.9×10²³, white-dwarf matter 1.1×10¹⁹, nuclear matter 4.8×10¹⁰ m³.",
   "Strength-limited matter (|p| ≤ ερc²): ln D ≤ (1+ε)K_p/√(1−x_max). The largest compactness of closed configurations found is x_max ≈ 8ε for small ε "
   "(0.008 at ε = 10⁻³; 0.86 at ε = 1). Weak materials need radial extents exponential in ln D/ε.")
H2("4 · Stability (item 5, OQ-91)")
Pp("For the causal stiff family the first mass maximum lies at ρ_c/ρ_s = 2.02 (ln D = 1.42, CL-127 ratio 0.636, compactness 0.708); there are 5 mass extrema up to 10¹⁵. "
   "Radial zero-mode node counts are 0, 0, 0, 1, 4 at ρ_c/ρ_s = 0.20, 1.52, 2.70, 64.5, 10⁶. The 2.70 point, just past the maximum, shows no node; it is "
   "<b>inconclusive</b> (the node sits too close to the surface to resolve). The near-sharp configurations are therefore radially unstable; stability was not inferred from the DEC. "
   "Not advanced: non-radial modes; anisotropic, elastic, collisionless and tension-supported matter; formation. New question OQ-92: the best constant on stable branches.")
H2("5 · Industrial optimizer audit (item 6, E89)")
tb([["Architecture", "Acquired fuel kg/yr (median)", "Manufactured kg", "1 Gyr acquired M⊕", "1 Gyr replacement M⊕"]] +
   [[k.replace("_", " "), f"{v['acquired_fuel_kg_yr']['p50']:.2e}", f"{v['manufactured_kg']['p50']:.2e}",
     f"{lc[k]['acquired_fuel_Mearth']:.3g}", f"{lc[k]['replacement_Mearth']:.3g}"] for k, v in sm.items()],
   [0.26, 0.2, 0.18, 0.18, 0.18])
bl("<b>Erratum E85-LAT.</b> E85's central latency (6.7 ns) ignored geometry. Corrected: fusion 304 s, black-hole designs 245 s, hybrid 1302 s, multi-star 2.9×10⁸ s.",
   "<b>Accretion efficiency.</b> At Bondi-limited supply the flow is advection-dominated: effective efficiency median 0.012 (5–95 %: 0.004–0.040), not the thin-disc value.",
   f"<b>Natural versus acquired.</b> Host masses (2 M☉ star, 12.2 M☉ black hole) are reported separately. {100 * pb['spin_fully_natural']:.0f} % of spin draws and "
   f"{100 * pb['accretion_fully_natural']:.0f} % of accretion draws are fully supplied by natural accretion.",
   "<b>PR04 figures superseded.</b> '181× lower fuel' becomes ≈ 1000× (hybrid spin vs fusion); '17.5× lower infrastructure' becomes ≈ 7×; the PR04.3 lifecycle "
   "(25.3 / 43.5 / 3349 / 4588 M⊕) is replaced by the table above. Replacement, not fuel, dominates black-hole lifecycles.",
   "Largest sensitivities: accretion fuel ← m_crit (+0.76); spin fuel ← ISM density and Bondi fraction (−0.47) and jet efficiency (−0.30); fusion fuel ← burnup (−0.93).")
H2("6 · Industrial observability (item 7, primary, E90)")
bl("<b>Physical capture.</b> A black hole intercepts half the waste heat only for radiators at ≈ 3 r_g, which then run at ≈ 6×10⁵ K and look like accretion. "
   "At 2.4×10⁵ r_g (2200 K) the captured fraction is 1.2×10⁻¹⁰. Capture is ineffective for stellar-mass hosts.",
   "<b>Attribution.</b> 14 bands, 10 % errors, 5 continuous natural classes (debris disc, OH/IR star, embedded protostar, obscured AGN, quiescent X-ray binary) "
   "with luminosity constraints, with and without a known distance. Single-temperature radiators at 20, 60 and 300 K fit no natural class for any architecture "
   "(except the jet-driven spin design at 300 K). 1000 K and protostar-like multi-temperature designs fit an embedded-protostar envelope for fusion, spin and hybrid hosts, "
   "at ≈ 380× the 300 K radiator area, and remain context anomalies outside star-forming regions.",
   "<b>Spectral redistribution</b> only moves waste heat between bands; <b>camouflage</b> costs mass. Variability, polarisation, spectroscopy and context are recorded as qualitative discriminants.",
   "<b>Detectability</b> (2.75×10²⁶ W, WISE W3 at 1 mJy): 8.2 kpc at 300 K, 3.6 kpc at 1000 K, 69 pc at 60 K. Not validated against real surveys (not authorised; sources blocked).")
H2("7 · Computing beyond equilibrium baths (item 8, E91)")
Pp("Passive rejection needs T_hw ≥ D·T_sky for any geometry, directional or shielded (Tolman/Killing). Refrigeration costs at least kT_CMB ln 2 per bit at infinity "
   "(≥ 1.05× in every modelled row). Ceilings for 300 K hardware: D ≤ 110 in the CMB, 1.08 at 1 AU from a star, below 1 near a 600 K hub. Deep storage worsens Arrhenius "
   "degradation per external time, and cosmic-ray dose grows ∝ D per external time. <b>No intrinsic advantage.</b>")
H2("8 · Perturbations through a specified bounce (item 9, E92)")
Pp("Background: effective LQC bounce with a massless scalar, a(t) = (1+t²)^{1/6} (a″/a check → −1). Tensor modes obey μ″ + (k² − a″/a)μ = 0; "
   "with V = 0 the dressed-metric scalar potential takes the same form (a model assumption from the literature, snippet level). "
   f"|β_k|² is 5.3 at k = 0.03, 0.84 at 0.25, 0.020 at 1, and below 10⁻⁷ above k ≈ 4; norm preserved to 10⁻⁹. A pre-bounce spectral feature at k₀ = 10 is inherited "
   f"unchanged (distortion {inh['k0=10.0']['distortion']:.2f}); at k₀ = 0.3 it is amplified and distorted ({inh['k0=0.3']['distortion']:.2f}). "
   "Information survives the bounce only where the transfer function is known. This is a single-universe bounce; it says nothing about parent–child formation. "
   "A first run with a wrong a″/a (extra factor a) was discarded.")
H2("9 · Status")
bl("Claims: CL-134–CL-144; erratum E85-LAT; failed method CL-138. Closed: OQ-90. Updated: OQ-89 (bounds), OQ-91 (stiff family). Opened: OQ-92 (stable-branch constant), OQ-93 (survey validation).",
   "Publication: standalone proof and private outline (<i>PREPRINTS/P02/P02_outline_PRIVATE.md</i>). Blocked on full-text prior art. <b>No submission without explicit authorisation.</b>")
# ---------------------------------------------------------------- render
import re
from PIL import Image as PILImage

TITLE = "CLAUDE-DNUM Checkpoint 19"
SUBT = "Verification of DNUM Principal Research Checkpoint 04 (proper-resource theorem and industrial architecture) · December 6, 2026 · CLAUDE-DNUM computational verification layer"


def build_pdf(path):
    doc = BaseDocTemplate(path, pagesize=letter, leftMargin=0.8 * inch, rightMargin=0.8 * inch, topMargin=0.75 * inch,
                          bottomMargin=0.8 * inch, title=TITLE, author="CLAUDE-DNUM",
                          subject="CLAUDE-DNUM CP19")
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
         "> Generated by `REPORTS/build_cp19_pdf.py` from the same content as the PDF.", ""]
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
    build_pdf(os.path.join(out, "CLAUDE-DNUM_Checkpoint_19.pdf"))
    build_md(os.path.join(out, "CLAUDE-DNUM-CP19.md"))
    print("wrote", out)
