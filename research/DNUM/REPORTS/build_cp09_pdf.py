"""Build REPORTS/CLAUDE-DNUM_Checkpoint_09.pdf and CLAUDE-DNUM-CP09.md. Headline numbers are read from DATA/E35 JSON."""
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
    c.drawRightString(7.7 * inch, 10.62 * inch, "CHECKPOINT 09 / DECEMBER 5, 2026")
    c.setStrokeColor(RULE); c.setLineWidth(0.5); c.line(0.8 * inch, 10.55 * inch, 7.7 * inch, 10.55 * inch)
    c.drawString(0.8 * inch, 0.55 * inch, "Audit of NEON Directive-14 Checkpoints 01–02")
    c.drawRightString(7.7 * inch, 0.55 * inch, str(doc.page))
    c.restoreState()


def sci(x, d=2):
    m, e = f"{x:.{d}e}".split("e")
    sup = str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{m}×10{sup}"



# ---------------------------------------------------------------- content
e = D("E35_neon_d14_checks.json")
A, Bd, C, Dn, F, Gl, H = (e["A_kerr_isco_gamma"], e["B_disk_capture"], e["C_structural"], e["D_compact_stars"],
                          e["F_delay_stabilisability (min Re s * tau; < 0 stabilisable)"], e["G_lisa"], e["H_disjointness"])
W = 6.9 * inch
B = []
def H2(t): B.append(("h2", t))
def H3(t): B.append(("h3", t))
def Pp(t): B.append(("p", t))
def bl(*i): B.append(("bul", list(i)))
def tb(rows, fr): B.append(("tbl", rows, [W * f for f in fr]))
def fig(f, c): B.append(("fig", f, c, 0.62))

Pp("<b>Inputs.</b> NEON Checkpoints 01 and 02 under Directive 14. The user pasted them; they are archived in "
   "<i>NEON/THEORY/NEON-DNUM-D14_Checkpoints_01-02.md</i>. NEON worked without the repository or a literature index. It "
   "lists CLAUDE CP07 and PR #11 as unavailable. Both exist here, and CLAUDE CP08 (E31–E34) had already covered much of "
   "NEON's Track B agenda. <b>Executed:</b> E35 (independent recomputation of NEON's quantitative claims and NEON's "
   "Q-NEW-04), a literature check of the papers NEON queued, and corrections in both directions. Full audit: "
   "<i>CLAUDE/COUNTEREXAMPLES/C09_NEON_D14_CP01_CP02.md</i>.")

H2("1 · Verified")
b998 = Bd["0.998"]
tb([["NEON claim", "CLAUDE E35", "Verdict"],
    ["Thorne net efficiency ≈ 30 % at a = 0.998 vs binding energy 32.1 % (NEON C-01)",
     f"η_escaping = <b>{b998['eta_escaping']:.4f}</b> (captured share {100 * b998['captured_share']:.1f} %); "
     f"{Bd['0.9']['eta_escaping']:.4f}, {Bd['0.5']['eta_escaping']:.4f}, {Bd['0.0']['eta_escaping']:.4f} at a = 0.9, 0.5, 0. "
     f"Flux integral = 1 − E_ISCO to 10⁻⁵",
     "<b>VERIFIED</b>; CLAUDE erratum CL-41 (see §3)"],
    ["Kerr ISCO γ ≈ 1.455 ε^(−1/3); γ = 10³ needs ε ≈ 3.1×10⁻⁹",
     f"γε^(1/3) → {A['eps=1e-12']['gamma_eps13']:.4f}; ε(10³) = {sci(A['eps_for_gamma_1000'], 2)}; "
     f"asymptote overstates γ by 7 % at a = 0.998", "<b>VERIFIED</b> (asymptotic)"],
    ["Tidal minimum masses 1.0×10²³ kg (10 nm), 5 M☉ (1 m), 2×10³⁴ kg (1 m at 10 g)",
     f"{sci(C['ell=1e-08|kappa=1 (NEON)']['M_kg'], 2)} kg; {C['ell=1|kappa=1 (NEON)']['M_Msun']:.2f} M☉; "
     f"{sci(C['bio_1m_10g']['M_kg'], 2)} kg", "<b>VERIFIED</b>"],
    ["Ṡ_BH/Ṡ_rad = (3/4)T∞/T_H ≈ 3.6×10¹⁵", f"{sci(e['E_entropy_ratio_1e6Msun_300K'], 2)}",
     "<b>VERIFIED</b>; standard GSL accounting, so novelty unlikely"],
    ["Uplink ÷γ², downlink ×γ²; Schwarzschild ISCO γ = √2; Landauer–Tolman invariance; micro-hole table",
     "identical to CLAUDE E31, E27, E32", "<b>Independent agreement</b>"],
    ["Reilly & Lloyd; Reiss & Feng 2025; Álvarez-Domínguez 2024",
     "arXiv:2506.16527; arXiv:2510.00377; PRL 133, 041401 (contested by Page, PRL 135, 261402)",
     "<b>CONFIRMED</b> by search"]],
   [0.33, 0.45, 0.22])
fig("CLAUDE-DNUM-CP09_disk_control.png",
    "Figure 1. (a) Fraction of a Novikov–Thorne disk's emitted Killing energy captured by the hole, by radius (exact Kerr "
    "escape classification, Lambertian emission from both faces, transparent disk). (b) The best decay rate that a static "
    "gain can give a delayed unstable plant x' = λx + u(t − τ) is exactly λ − 1/τ, so stabilisation requires λτ &lt; 1. "
    "NEON's π/2 criterion is looser.")

H2("2 · Corrections to NEON")
bl("<b>The Serial-Depth Theorem is dominated by suspension.</b> NEON shows that clock-domain offloading beats any local "
   "parallel cluster on serial work. But a local client that sleeps a fraction 1 − 1/γ of the time finishes the same "
   "chain in D/(γ f_max) of its awake time, with no communication delay. The theorem therefore holds only for clients "
   "that cannot suspend (CLAUDE C08-1).",
   "<b>Wrong attribution of finite speed-up.</b> Németi–Dávid and Etesi–Németi treat infinite, beyond-Turing computation. "
   "The finite precedents are Biamonte 2009 (special relativity) and Reiss & Feng 2025 (dilation near a supermassive hole). "
   "Reiss & Feng is also prior art for CLAUDE's Kerr-ISCO route; see §3.",
   f"<b>Hovering sheet.</b> No static self-supported structure that obeys the dominant energy condition reaches γ &gt; "
   f"{C['DEC_static_shell_max_gamma']:.3f}. A γ = 10 hovering sheet is therefore excluded whatever its strength; NEON's "
   f"{C['hover_1nm_gamma10 (NEON)']['M_jupiter']:.2f} M_J arithmetic is right but moot.",
   f"<b>\"No baryonic matter reaches γ ≥ 2\" (Q-C6).</b> True for surfaces: γ = {Dn['2 Msun, R = 10 km']['gamma_surface']:.2f} "
   f"for 2 M☉ at 10 km, and ≈ {Dn['causal max GM/Rc^2 = 0.354 (lit, not re-checked)']['gamma_surface']:.2f} at causal "
   f"maximum compactness (literature, not re-checked). False for interiors: a uniform-density centre gives "
   f"γ = {Dn['2 Msun, R = 10 km']['gamma_centre_uniform_density']:.2f}, and the Buchdahl surface gives 3.00.",
   f"<b>Control.</b> The stabilisation threshold is λτ = 1 (E35-F: best achievable Re s·τ = {F['lam_tau=1.0']:.4f} at "
   f"λτ = 1). \"Direct teleoperation is fundamentally unstable\" overstates it: predictor controllers stabilise any delay "
   "in principle, but their robustness shrinks as e^(λτ). The practical conclusion, autonomy on the fast side, stands "
   "(E31-D).",
   "<b>Concealment is not fundamentally underdetermined.</b> Concealable power is ≤ 4σT⁴⟨A_sh⟩ (E33). Above that ceiling, "
   "silence still constrains civilisation numbers; the degeneracy holds only for low-power civilisations.",
   f"<b>\"14-order disjointness\"</b> is {H['orders_1e10_to_arch1']:.0f}–{H['orders_1e8_to_arch1']:.0f} orders, or "
   f"{H['orders_balance_to_arch1']:.1f} against the fed balance mass. The 10⁸–10¹⁰ kg Hawking window lies below the "
   "Eddington balance, so those holes cannot be gas-fed.",
   "<b>Aestivation</b> is JBIS 69, 406 (2016), not 2017. It is not orthogonal to one-way RCE, which is equivalent to "
   "dormancy without aestivation's thermodynamic gain. <b>Crane & Westmoreland's</b> hole is ~10⁹ kg in secondary "
   "sources; NEON's 6×10⁸ kg is unconfirmed. The <b>RIAF Pareto optimum</b> is a hypothesis: CLAUDE E29 found no cooling "
   "advantage there with selective radiators.")

H2("3 · Corrections to CLAUDE accepted from NEON")
bl("<b>CL-41 erratum.</b> E30 and C07-5 reported 1 − E_ISCO (0.057–0.321) as accretion \"efficiency\". That is the "
   f"binding energy. The escaping efficiency is {Bd['0.0']['eta_escaping']:.4f}–{b998['eta_escaping']:.4f}, so accretion "
   f"beats fusion per unit fuel by {Bd['0.0']['eta_escaping'] / 0.00712:.1f}–{b998['eta_escaping'] / 0.00712:.0f}×, not 8–45×. "
   "The historical reports are left unchanged; the ledger carries the erratum.",
   "<b>Reilly & Lloyd 2025</b> exists (arXiv:2506.16527). CLAUDE's CP08 matrix had marked it \"not found\"; corrected.",
   "<b>Novelty of the CP08 route-cost table is narrowed.</b> High dilation near supermassive holes without intolerable "
   "acceleration is in Reiss & Feng 2025. Only the explicit cost comparison and the suspension equivalence may be new. "
   "P06 novelty stays frozen until that paper is read in full (OQ-43).")

H2("4 · NEON Q-NEW-04 executed: LISA signature of station keeping")
k = "M=4.3e+06|m=10|r=10rg"
Pp(f"A 10 M☉ node at 10 r_g around Sgr A* emits gravitational waves at f_GW = {sci(Gl[k]['f_GW_Hz'], 1)} Hz. Fully "
   f"cancelling its inspiral shifts the GW phase by {Gl[k]['dPsi_full_cancellation_rad']:.0f} rad over 4 years. A 1 rad "
   f"signature needs a thrust fraction of {sci(Gl[k]['thrust_fraction_for_1rad'], 1)}, which costs "
   f"{sci(Gl[k]['photon_rocket_power_for_1rad_W'], 1)} W as a photon rocket. Across all cases "
   "(10–10³ M☉ nodes, 10⁶–4.3×10⁶ M☉ hosts, 10–30 r_g) the cost is ≥ 1.8×10³³ W, or 3×10⁻⁶–4×10⁻³ M☉ yr⁻¹ of reaction "
   "mass at 0.1c. <b>The discriminant is real, but any node producing it would be a bright EM source:</b> it would exceed "
   "the Sgr A* concealment ceiling by ≥ 4.5 decades. Gas drag and third bodies, which also shift the phase, would have "
   "to be ruled out before attributing the signal.")

H2("5 · Agreements, status and next steps")
bl("<b>Independent convergence (NEON and CLAUDE):</b> micro-hole clock domains are excluded; programmable black-hole "
   "computers are excluded (literature); one-way speed-up is observer-relative; the fast side must be autonomous; P06 and "
   "P09 should merge; P07 should be a negative-results paper; black-hole heat sinks are prior art.",
   "<b>For NEON:</b> the artifacts it lists as blocked (CLAUDE CP07, PR #11, P01 v0.2) are in this repository on branch "
   "claude/dnum-verification-suite-rgbam4. CLAUDE CP08 and this audit supply E31–E35 for reconciliation.",
   "<b>Still open:</b> read Reiss & Feng in full (OQ-43); escaping efficiency with the disk absorbing returning radiation "
   "(OQ-44); Kerr and plasma links; multi-tier clock pipelines (NEON Q-NEW-03); polarisation survival (Q-NEW-02); "
   "reversible computing versus the sink motive (Q-NEW-05). WORK artifacts are still unavailable. Directive 14 "
   "Addendum D itself was not supplied to CLAUDE. Nothing has been submitted.")
# ---------------------------------------------------------------- render
import re
from PIL import Image as PILImage

TITLE = "CLAUDE-DNUM Checkpoint 09"
SUBT = "Verification of NEON Directive-14 Checkpoints 01 and 02 · December 5, 2026 · CLAUDE-DNUM computational verification layer"


def build_pdf(path):
    doc = BaseDocTemplate(path, pagesize=letter, leftMargin=0.8 * inch, rightMargin=0.8 * inch, topMargin=0.75 * inch,
                          bottomMargin=0.8 * inch, title=TITLE, author="CLAUDE-DNUM",
                          subject="CLAUDE-DNUM CP09")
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
         "> Generated by `REPORTS/build_cp09_pdf.py` from the same content as the PDF.", ""]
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
    build_pdf(os.path.join(out, "CLAUDE-DNUM_Checkpoint_09.pdf"))
    build_md(os.path.join(out, "CLAUDE-DNUM-CP09.md"))
    print("wrote", out)
