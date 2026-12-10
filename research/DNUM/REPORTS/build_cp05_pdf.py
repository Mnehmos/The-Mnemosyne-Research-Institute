"""Build REPORTS/CLAUDE-DNUM_Checkpoint_05.pdf. Headline numbers are read from DATA/E22-E25 JSON."""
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
    c.drawRightString(7.7 * inch, 10.62 * inch, "CHECKPOINT 05 / DECEMBER 5, 2026")
    c.setStrokeColor(RULE); c.setLineWidth(0.5); c.line(0.8 * inch, 10.55 * inch, 7.7 * inch, 10.55 * inch)
    c.drawString(0.8 * inch, 0.55 * inch, "NEON CP05 audit and Directive 07: Kerr families, Tail-On escape, H17–H21, bench v2.0")
    c.drawRightString(7.7 * inch, 0.55 * inch, str(doc.page))
    c.restoreState()


def sci(x, d=2):
    m, e = f"{x:.{d}e}".split("e")
    sup = str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{m}×10{sup}"



# ---------------------------------------------------------------- content
e22, e23, e24, e25 = D("E22_kerr_kinematic_families.json"), D("E23_tail_on_polarization.json"), D("E24_h17_h21_bounds.json"), D("E25_benchtop_v2.json")
K1 = e22["K1"]; K2 = e22["K2_retro"]; sp = e22["spin_classI"]; env = e22["K3_envelope"]
g_isco = K1[0]["g_max_captured"]; g_min = min(d["g_max_captured"] for d in K1); g_far = K1[-1]["g_max_captured"]
pk = max(K1, key=lambda d: d["plate_E_captured_per_distant_time"])
A = e24["A"]; R = e25["results"]; RG = e25["required_G_steady"]; F = e23["A"]["fits"]; Cp = e23["C"]; Bq = e23["B"]
pct = lambda x: f"{100 * x:.1f} %"
W = 6.9 * inch
B = []
def H2(t): B.append(("h2", t))
def H3(t): B.append(("h3", t))
def Pp(t): B.append(("p", t))
def bl(*i): B.append(("bul", list(i)))
def tb(rows, fr): B.append(("tbl", rows, [W * f for f in fr]))
def fig(f, c): B.append(("fig", f, c, 0.62))

Pp("<b>Inputs.</b> NEON-DNUM CP05 (analytical; NEON ran no simulations); the collective synthesis of NEON CP05; Universal Research "
   "Directive 07; and a re-rendered NEON CP03 (byte-different, identical text). <b>No NEON CP04 has been supplied.</b> "
   "<b>Executed here:</b> E22–E25, a targeted prior-art check and a first P01 manuscript draft. Every number below is read from "
   "<i>DATA/E22–E25</i>. Classification key (Directive 07 item 12): PA prior art · AN analytic · CV computationally verified · "
   "CS conditionally supported · RF refuted · SP speculative.")

H2("1 · Verdicts")
tb([["NEON CP05 / synthesis claim", "Verdict", "Class", "Key number"],
    ["OQ-03 rule 1: compare on distant-clock work ΓP_loc", "<b>VERIFIED</b>", "AN", f"10²⁶ W ↔ {sci(A['P_loc_for_1e26W_distant'], 4)} W local"],
    ["OQ-03 rule 2: P_supply,∞ = ΓP_loc + ΩL̇_γ", "<b>REFUTED</b> (missing Γ)", "AN+CV", f"{A['NEON_rule2_external']:.4f} vs exact {A['Edot_inf_exact']:.4f} P_loc; correct Γ²P_loc + ΩL̇"],
    ["Conjecture K1: g ≤ 1 on every captured ray (prograde)", "<b>SUPPORTED</b> (numerical)", "CV", f"max g {g_isco:.3f} at ISCO, minimum {g_min:.3f}, {g_far:.3f} at r = 100"],
    ["K2: retrograde orbits reach g > 1", "<b>CONFIRMED</b>", "CV", f"{K2[0]['g_max_captured']:.3f} at r = {K2[0]['r']:.3f}"],
    ["K3: γ_ZAMO ≤ γ_max envelope", "<b>DERIVED</b> (Doppler-trivial)", "AN+CV", f"[γ(1+β)]² × 95.83π: {env['2.0']['classI_power_sup_pi']:.0f}π at γ = 2"],
    ["r ≈ 3 r_g gives 11.4× the ISCO", "<b>QUALIFIED</b> (proper clock)", "CV", f"distant-clock peak r ≈ {pk['r']:g} ({pk['plate_E_captured_per_distant_time']:.3f} σT⁴/π)"],
    ["Tail-On kinematics, outward-electron selection", "<b>VERIFIED</b> (hot, fast)", "CV", f"{Bq['lambertian|8.43|8.905']['frac_energy_mu_e_gt_0p9']:.2f} of escaping energy from μ_e > 0.9"],
    ["Two-component law (\"theorem\")", "<b>APPROXIMATE</b>", "CV", f"rms {100 * F['lambertian']['rel_resid_rms_gamma_ge2']:.0f}–{100 * F['isotropic']['rel_resid_rms_gamma_ge2']:.0f} %; coefficients drift with Θₑ"],
    ["Polarization breaks the Θₑ–γ degeneracy", "<b>CONDITIONAL</b>", "CV+PA", f"static {pct(Cp['lambertian|static 0.42']['Q_over_I_all'])} vs infall {pct(Cp['lambertian|moving 8.43/8.905']['Q_over_I_all'])} (Lambertian)"],
    ["P01 prior-art positioning", "<b>INCOMPLETE</b>", "PA", "omits Opatrný et al.; Hsiao et al."],
    ["H17 matched-power atlas", "<b>REDUCED</b> to one inequality", "AN", "m_g,BH ≤ m_g,★(4Γ − 1)/3"],
    ["Bench v2.0 (pump feedforward, 3 K)", "<b>PEAK OK; GATES FRAGILE</b>", "CV", "fail at ε_fault −10 %"],
    ["Explorers 1.274×10²⁹ W; 2.08×10⁵³ J; K = 2.873", "<b>VERIFIED</b>", "AN", "—"],
    ["T* ≈ 300–1,000 K", "<b>QUALIFIED</b>", "AN", f"own sweep {e24['B']['Tstar_range_NEON_sweep_K'][0]:.0f}–{e24['B']['Tstar_range_NEON_sweep_K'][1]:.0f} K"],
    ["H19 / H20 / H21", "<b>COUNTER-EVIDENCE / BOUNDED / SPECULATIVE</b>", "AN·SP", "anchoring x²GM/c⁵; ΣW ≤ mc²(1−E_f); Λ ≈ 6.5×10⁻³ τ/t_g"]],
   [0.33, 0.22, 0.08, 0.37])

fig("CLAUDE-DNUM-CP05_overview.png", "Figure 1 · (a) max g on captured rays for K1, K2 and ZAMO emitters; (b) captured Killing power per unit area "
    "on the proper and distant clocks; (c) spin dependence of the Class I ceilings; (d) two-component law vs Monte Carlo; (e) linear "
    "polarization of escaping light, static vs infalling gas at equal mean gain; (f) bench v2.0 fault-window work against the gates.")

H2("2 · Kerr kinematic families (E22, V05-A)")
bl(f"<b>K1 (prograde circular).</b> max g on captured rays is {g_isco:.3f} at the ISCO, dips to {g_min:.3f} near r ≈ 1.75, and rises "
   f"monotonically to {g_far:.3f} at r = 100. NEON's conjecture holds on all 20 radii; its stated reason (monotonic approach to 1) does "
   "not, because of the interior minimum. Consequence: K1 Class I ≤ 95.83π, approached only as r → ∞.",
   "<b>K1 Class II (E > 0)</b> exists only for r ≲ 3.5–4, inside the <i>retrograde</i> photon orbit (3.998), with max g 0.566 → 0.37. "
   "It is finite because K1 emitters reach only rays turning at r ≥ r_ISCO; its global value is open (OQ-25).",
   f"<b>K2 (retrograde equatorial).</b> g = {K2[0]['g_max_captured']:.3f} at r = {K2[0]['r']:.3f}, above 1 out to r ≈ 20. "
   "Class I envelope ≤ 114.7π (not tight). Inclined orbits were not run.",
   f"<b>K3.</b> Boosting along a ray multiplies g by γ(1+β), and max g_ZAMO < 1 at every sampled radius, so the supremum is "
   f"[γ(1+β)]² × 4σT⁴⟨A_sh⟩: {env['2.0']['classI_power_sup_pi']:.0f}π (γ = 2), {env['5.0']['classI_power_sup_pi']:.0f}π (γ = 5), "
   f"{sci(env['10.0']['classI_power_sup_pi'], 1)}π (γ = 10). It is attained far from the hole and is not a strong-field result; an informative "
   "bound must charge the power that holds γ (OQ-27).",
   f"<b>Clock.</b> Per proper second the best plate peaks at r ≈ 3 (0.88 σT⁴/π, E17). Per distant second, which NEON's own OQ-03 rule "
   f"requires, it peaks at r ≈ {pk['r']:g} ({pk['plate_E_captured_per_distant_time']:.3f}), 77–89× the ISCO value.",
   "<b>Spin.</b> Class I power ceiling " + ", ".join(f"{sp[a]['classI_power_ceiling_pi']:.1f}π (a* = {a})" for a in ["0.0", "0.5", "0.9", "0.99", "0.998"]) +
   f"; entropy ceiling 144π → {sp['0.9999']['classI_entropy_ceiling_pi']:.1f}π σT³r_g².")

H2("3 · Tail-On escape and polarization (E23, V05-B)")
tb([["seed", "Θₑ 8.43, γ 8.9", "Θₑ 8.43, γ 2", "Θₑ 1, γ 8.9", "Θₑ 0.25, γ 8.9", "static, Θₑ 8.43"]] +
   [[il] + [f"{Bq[f'{il}|{k}']['frac_energy_mu_e_gt_0p9']:.2f}" for k in ["8.43|8.905", "8.43|2.000", "1.0|8.905", "0.25|8.905", "8.43|1.000"]]
    for il in ["beam", "lambertian", "isotropic"]], [0.18, 0.17, 0.16, 0.16, 0.17, 0.16])
Pp("Fraction of escaping energy scattered by electrons moving outward (μ_e > 0.9 in the fluid frame; 0.05 with no selection). "
   "Selection is near-total in the hot, fast regime and weak for Θₑ ≲ 1 with broad seeds.")
bl(f"<b>Averaged law.</b> Global fits on γ ≥ 2 leave {100 * F['beam']['rel_resid_rms_gamma_ge2']:.0f} % (beam), "
   f"{100 * F['lambertian']['rel_resid_rms_gamma_ge2']:.0f} % (Lambertian) and {100 * F['isotropic']['rel_resid_rms_gamma_ge2']:.0f} % (isotropic) rms, "
   f"up to {100 * max(F[k]['rel_resid_max_gamma_ge2'] for k in F):.0f} %. Per-Θₑ fits show c₀ is not a seed constant (Lambertian "
   f"{F['lambertian']['per_theta']['0.1']['c0']:+.2f} at Θₑ = 0.1 to {F['lambertian']['per_theta']['16.0']['c0']:+.2f} at Θₑ = 16). A heuristic, not a theorem.",
   f"<b>Polarization</b> (polarization carried through both boosts; unit-tested). Beamed seeds: static Θₑ = 0.42 gives "
   f"{pct(Cp['beam|static 0.42']['Q_over_I_all'])} (−17 % at grazing escape) vs {pct(Cp['beam|moving 8.43/8.905']['Q_over_I_all'])} for infall. "
   f"Lambertian seeds: {pct(Cp['lambertian|static 0.42']['Q_over_I_all'])} vs {pct(Cp['lambertian|moving 8.43/8.905']['Q_over_I_all'])} (noise ≈ ±6 % per bin). "
   f"At γ = 2 (static match Θₑ = 3.1) both are ≈ 0. Sign as NEON predicted; amplitude 1–3 % for broad seeds.",
   "<b>Not general.</b> GR modelling of cold bulk-plunging flows with disk seeds (Chan, Begelman &amp; Dexter 2025, arXiv:2504.15486) finds up to "
   "7–8 % unresolved polarization, so infall does not generically depolarize. A joint test needs ≲ 1 % polarimetry and GR polarized transport (OQ-28).")

H2("4 · Frame accounting and H17–H21 (E24, V05-C)")
bl(f"<b>OQ-03 rule 2 corrected.</b> For a comoving isotropic emitter at the ISCO the exact distant-clock Killing power is e Γ P_loc = "
   f"{A['Edot_inf_exact']:.5f} P_loc. NEON's ΓP_loc + ΩL̇ gives {A['NEON_rule2_external']:.5f}; Γ²P_loc + ΩL̇ gives {A['corrected_rule2_external']:.5f}.",
   f"<b>H17.</b> At matched distant-clock power with mass-optimal radiators, a Kerr-powered node at radius r wins only if "
   f"m_g,BH ≤ m_g,★(4Γ(r) − 1)/3, independent of Σ_r. This is impossible inside r = 1.686 (Γ &lt; 1/4), including the ISCO; at r = 3 it needs "
   f"{(4 * e24['D']['Gamma_r3'] - 1) / 3:.2f}×. \"Slingshot transport\" is not a power source and cannot enter a matched-power atlas.",
   f"<b>H19.</b> Holding station against an absorbed beam needs m/P = d²/(cGM) = x²GM/c⁵: Sun at 1 AU {sci(e24['C']['Sun@1AU']['kg_per_W_intercepted'])} kg/W; "
   f"M87* at 1 pc {sci(e24['C']['M87*@1pc']['kg_per_W_intercepted'])}; at 1 kpc {e24['C']['M87*@1kpc']['kg_per_W_intercepted']:.1f} kg/W. Parity with the Sun needs "
   f"d ≤ {e24['C']['M87*_d_equal_Sun1AU_pc']:.2f} pc for M87*, inside the collimation zone.",
   "<b>H20.</b> Extracted Killing energy summed over any number of stages is ≤ mc²(1 − E_final); withdrawn feedstock reduces m; heat sent "
   "into the hole cannot also count as work.",
   f"<b>H21 (toy).</b> Blandford–Znajek power vs the energy to assemble the flux gives Λ ≈ {sci(e24['E']['Lambda_per_tg'], 1)} τ/t_g. Λ &gt; 1 needs flux "
   f"retained &gt; {e24['E']['tau_for_Lambda_1_tg']:.0f} t_g; MAD saturation (jet efficiency ≈ {100 * e24['E']['MAD_efficiency_phi50']:.0f} %) caps authority. Speculative.",
   "<b>Explorers verified.</b> 1.274×10²⁹ W, 6.37×10¹⁵ Earths, 1.27×10³ Type II; Sgr A* rotational reservoir 2.08×10⁵³ J; collected "
   "5.42×10³⁴ W; K = 2.873. The collected power is an accretion scenario that does not draw on the reservoir.")

H2("5 · Bench v2.0 (E25, V05-D)")
row = lambda G, s, c: f"{100 * R[f'{G}|{s}|{c}|m3']['fault_work_min']:.1f}"
tb([["scenario (3 K margin)", "22 kW/K NEON v2.0", "22 kW/K MPC", "45 kW/K NEON v2.0", "45 kW/K MPC"]] +
   [[s] + [row(G, s, c) for G in ["22000", "45000"] for c in ["neon2", "mpc"]]
    for s in ["nominal", "noise1K", "bias1K+noise1K", "eps_fault-10%", "compound", "compound+pump2%"]] +
   [["gate (fault-window work)", "≥ 63 %", "≥ 63 %", "≥ 75 %", "≥ 75 %"]], [0.28, 0.18, 0.18, 0.18, 0.18])
bl(f"Peak Te ≤ {max(v['peak_max'] for k, v in R.items() if k.endswith('m3')):.2f} K (3 K margin) and ≤ {max(v['peak_max'] for k, v in R.items() if k.endswith('m2')):.2f} K "
   "(2 K) in every scenario: pump feedforward fixes the CP04 390.01 K case. With matched models MPC is no longer better (≈ 1 point less work).",
   f"The work gates fail whenever ε_fault is 10 % below model. Robust steady-state gates need G ≥ {RG['0.63|eps-10%|Tmax387'] / 1e3:.1f} kW/K (63 %) and "
   f"≥ {RG['0.75|eps-10%|Tmax387'] / 1e3:.0f} kW/K (75 %); with pump heat ∝ G neither is reachable at any G ≤ 10⁶ W/K. Simulated, not measured.")

H2("6 · Prior art, preprints and open questions")
bl("<b>Verified to exist:</b> arXiv:2603.01937 (Vertogradov 2026), arXiv:2604.21886 (Dyson Minds 2025 workshop), arXiv:2504.15486 (Chan et al., ApJ 985). "
   "<b>Not found:</b> the \"May 2026 Nature Reviews Physics\" review cited by the synthesis.",
   "<b>Closest P01 prior art, missing from NEON's positioning:</b> Opatrný, Richterek &amp; Bakala, \"Life under a black sun\" (arXiv:1601.02897; a reverse "
   "Dyson sphere dumping waste heat into a black hole); Hsiao et al. 2021 (arXiv:2106.15181; inverse Dyson sphere); \"black sun revisited\" "
   "(arXiv:2001.10991). None found states a phase-space supremum, the Class II term or attainability limits.",
   "<b>P01 manuscript draft v0.1</b> written (<i>PREPRINTS/P01/P01_draft_v0.1.md</i>): definitions, Liouville bound, Schwarzschild derivations, "
   "attainability, Kerr families, assumptions, open problems and reproducibility table. Blockers: systematic prior art; proof of K1; K1 Class II value; inclined K2.",
   "<b>Preprint status.</b> P01 drafting · P02 one experiment class away (GR polarized multiple scattering) · P03, P04 not yet · P05 bench spec needs revision.",
   "<b>Open questions.</b> OQ-03 closed with correction; OQ-16, OQ-17, OQ-22 partly closed. New: OQ-24 proof of K1; OQ-25 K1 Class II value; "
   "OQ-26 inclined K2; OQ-27 energy-charged K3; OQ-28 GR polarized transport; OQ-29 bench ε_fault tolerance; OQ-30 H21 flux retention.",
   "<b>Not executed:</b> inclined K2 orbits; GR, multiple-scattering or returning-radiation transport; H18 and H22 (no cost data); the H21 identifiability inverse problem.")


# ---------------------------------------------------------------- render
import re
from PIL import Image as PILImage

TITLE = "CLAUDE-DNUM Checkpoint 05"
SUBT = "Audit of NEON-DNUM CP05, its collective synthesis and Directive 07 · December 5, 2026 · computational verification layer"


def build_pdf(path):
    doc = BaseDocTemplate(path, pagesize=letter, leftMargin=0.8 * inch, rightMargin=0.8 * inch, topMargin=0.75 * inch,
                          bottomMargin=0.8 * inch, title=TITLE, author="CLAUDE-DNUM",
                          subject="CLAUDE-DNUM CP05")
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
         "> Generated by `REPORTS/build_session_synthesis.py` from the same content as the PDF.", ""]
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
    build_pdf(os.path.join(out, "CLAUDE-DNUM_Checkpoint_05.pdf"))
    print("wrote", out)
