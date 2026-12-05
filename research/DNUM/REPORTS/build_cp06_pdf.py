"""Build REPORTS/CLAUDE-DNUM_Checkpoint_06.pdf and CLAUDE-DNUM-CP06.md. Headline numbers are read from DATA/E26, E26b, E26c, E27 JSON."""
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
    c.drawRightString(7.7 * inch, 10.62 * inch, "CHECKPOINT 06 / DECEMBER 5, 2026")
    c.setStrokeColor(RULE); c.setLineWidth(0.5); c.line(0.8 * inch, 10.55 * inch, 7.7 * inch, 10.55 * inch)
    c.drawString(0.8 * inch, 0.55 * inch, "P01 review verification · NEON CP06 · WORK CP05–CP08 · research-audit screens")
    c.drawRightString(7.7 * inch, 0.55 * inch, str(doc.page))
    c.restoreState()


def sci(x, d=2):
    m, e = f"{x:.{d}e}".split("e")
    sup = str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{m}×10{sup}"



# ---------------------------------------------------------------- content
e26, e26b, e26c, e27 = D("E26_p01_review_checks.json"), D("E26b_counterexample_refine.json"), D("E26c_neon_cp06_checks.json"), D("E27_audit_triage_bounds.json")
A6, C6 = e26["A"], e26["C"]; B6 = e26["B"]
bf_ok = all(v["g_bruteforce"] <= v["g_lamc"] + 1e-12 for v in B6.values())
ce = e26b["0.95|1e-5"]
I2, I3, I4, I5 = e27["I2_temporal_separation"], e27["I3_hawking"], e27["I4_rings"], e27["I5_rotational_stock"]
W = 6.9 * inch
B = []
def H2(t): B.append(("h2", t))
def H3(t): B.append(("h3", t))
def Pp(t): B.append(("p", t))
def bl(*i): B.append(("bul", list(i)))
def tb(rows, fr): B.append(("tbl", rows, [W * f for f in fr]))
def fig(f, c): B.append(("fig", f, c, 0.62))

Pp("<b>Inputs</b> (archived read-only, hashes in <i>WORK/PROVENANCE_CP06.md</i>):"
   "<br/>• NEON-DNUM CP06, which is analytical; NEON ran no code."
   "<br/>• Four reports from a second computational lineage, DNUM/WORK CP05–CP08."
   "<br/>• Four WORK drafts of P01."
   "<br/>• Pasted texts: an external review of the P01 CP08 draft, and a research audit of neglected directions."
   "<br/><b>Executed here:</b> E26 (independent check of P01 Theorem 2, the reviewer's numbers and a corrected transition "
   "figure), E26b (a strict counterexample below a*), E26c (NEON CP06 closed forms) and E27 (first falsification screens for "
   "the audit's top-priority directions). Every number below is read from <i>DATA/E26*, E27</i>. "
   "Class key: PA prior art · AN analytic · CV computationally verified · CS conditionally supported · RF refuted · "
   "SP speculative · ER erratum to CLAUDE's own earlier claim.")

H2("1 · Verdicts")
tb([["Claim", "Verdict", "Class", "Key number"],
    ["P01 Theorem 2: g ≤ 1 on captured rays for every stable prograde circular emitter iff a ≥ a*", "<b>VERIFIED</b>", "AN+CV",
     f"a* = {A6['a_star'][:22]}; brute force ≤ analytic in {len(B6)}/{len(B6)} cases" if bf_ok else "brute-force exceeded analytic"],
    ["Strict counterexamples below a*", "<b>CONFIRMED</b>", "CV", f"a = 0.95, r = 1.0005 r_ISCO: captured, g = {ce['g']:.5f}"],
    ["Reviewer: horizon step and λ_c/2 − y identities", "<b>VERIFIED</b>", "AN", "residuals ≤ 10⁻⁴⁸ (50 digits)"],
    ["Reviewer: DEC numbers (≈ π, 2.69π, 109π, 146.7π, 0.68π)", "<b>VERIFIED</b> (shell-model specific)", "AN",
     f"{C6['classII_power_coeff_dec_pi']:.3f}π, {C6['classII_entropy_coeff_dec_pi']:.4f}π, {C6['total_power_dec_pi']:.0f}π, "
     f"{C6['total_entropy_dec_pi']:.3f}π, {C6['single_shell_at_2.5_pi']:.2f}π"],
    ["Reviewer: the abstract overclaims (\"are\" 108π, 4π)", "<b>AGREED</b>", "AN", f"single shell ≤ {C6['single_shell_max_pi']:.3f}π ≪ 4π"],
    ["Reviewer: ref. 13 incomplete", "<b>FIXED</b>", "PA", "Eur. Phys. J. C 84, 733 (2024)"],
    ["CLAUDE CP05: K2 envelope ≤ 114.7π", "<b>ERRATUM</b>: g² used; screen weight is g⁴", "ER",
     "uniform 137.2π; WORK's ray-wise 96.45π"],
    ["CLAUDE CP05: K3 power supremum [γ(1+β)]² × 95.83π", "<b>ERRATUM</b>: power is [γ(1+β)]⁴ × 95.83π; entropy column stands", "ER", "1.86×10⁴π at γ = 2"],
    ["NEON CP06 delay law arccos(−1/K)/√(K²−1)", "<b>VERIFIED</b> (known result)", "AN+PA", f"{e26c['delay_crit_K4']:.5f} at K = 4"],
    ["NEON CP06 near-extremal scalings", "<b>VERIFIED</b>", "AN+CV", "2^(−1/3) ε^(1/3); √(2ε/3)"],
    ["NEON CP06 spin specialisation (+69 %)", "<b>ARITHMETIC OK; MECHANISMS SP</b>", "SP", f"ratio {e26c['spin_specialisation_ratio']:.3f}"],
    ["NEON CP06 \"no prior publications\"", "<b>UNVERIFIABLE</b>", "—", "NEON ran no code"],
    ["WORK CP05–CP08 shared numbers", "<b>AGREE</b> with CLAUDE E22–E25", "CV", "4.45 r_g, 0.548, 77×, 95.83047π, 0.837"],
    ["WORK: \"E22–E25, C05 unavailable\"", "<b>BRANCHING ARTEFACT</b>", "—", "on PR #11 since 2da7a41"],
    ["Audit factual statements (H12, H13, CP08 figures)", "<b>CORRECT</b>", "—", "+8.5 % = 0.2785/0.2567"]],
   [0.36, 0.25, 0.08, 0.31])

H2("2 · P01: the theorem holds; the manuscript needs the reviewer's edits")
Pp("E26 re-derives Theorem 2 at 50-digit precision rather than trusting its algebra, then tests it by a route that never uses "
   "the critical-ray argument. That route is a direct scan over photon constants (λ, q), testing capture by the sign of the "
   "Kerr radial potential between the horizon and the emitter. Across 6 spins and 3 radii the scanned supremum approaches "
   "g(λ_c) from below and never exceeds it. Just below the threshold, at a = 0.95, a strictly stable emitter sends a strictly "
   f"captured photon with g = {ce['g']:.5f} > 1. The analytic ISCO value at a = 0.998 is {float(A6['g_isco_a0.998']):.5f}, "
   "matching CLAUDE's E22 sky-sampled 0.837, so K1 at that spin is now a theorem. <i>Incident:</i> the first scan reported a false counterexample at a = 0.998, r = 10 (0.905447 > 0.905431). A 600-point radial grid missed a potential dip of −4.6×10⁻⁵ near the photon orbit. The capture test now also evaluates R at the exact roots of R′.")
fig("CLAUDE-DNUM-CP06_P01_transition.png",
    "Figure 1 · Supremum of g over captured positive-energy photons, g(λ_c) at the prograde ISCO. (a) 581 spins, dense near "
    "a* = 0.95097918, with brute-force (λ, q) scan points (open circles). (b) Log(1 − a) axis to 10⁻¹⁴ showing the 1/√3 "
    "limit. This addresses the reviewer's plot comments: unclipped label, dense sampling, asymptote marked.")
bl("<b>Dominant energy condition.</b> A self-supported static shell needs r ≥ 2.5. Class II channels are then limited to "
   "turning points in [2.5, 3], so the coefficients fall to π (power) and 2.691π (entropy), with totals 109π and 146.69π. "
   "The restriction depends on the support model; the text should say so.",
   "<b>Ergosphere.</b> For a > 2√2/3 ≈ 0.943 the prograde ISCO lies inside the ergosphere, which covers all of a ≥ a*. "
   "Negative-energy captured photons are present there and should be mentioned next to the positive-energy statement.",
   "<b>Replacement text</b> for the abstract, leakage, citation, DEC paragraph, the 75.625 sentence and the caption is in "
   "<i>PREPRINTS/P01/P01_CP08_revision_notes.md</i>. The 75.625 control is 23.5 % above the local 61.240, so it rejects the "
   "g² weight. CLAUDE's own P01 v0.1 is superseded by the WORK draft and kept as a record.",
   "<b>Readiness.</b> After these edits CLAUDE-DNUM has no remaining mathematical objection. Novelty still rests on external "
   "review: no lineage has done a systematic literature search.")

H2("3 · Erratum to CLAUDE CP05, and reconciliation with WORK")
Pp("CP05 bounded the retrograde Class I capture by 1.094² × 95.83π = 114.7π, carrying over CP01's g² weight. That weight is "
   "right for <i>local</i> power from <i>static</i> emitters. On the fixed screen at infinity the bolometric weight is g⁴, "
   "which follows from I_ν/ν³ invariance alone. For g > 1, g² is therefore not an upper bound. The uniform envelope is 137.2π, "
   "and WORK's ray-wise 96.45π is the number to quote. The same correction raises CP05's K3 power supremum to [γ(1+β)]⁴ × 95.83π. "
   "Its conclusion (Doppler-trivial, attained far away) stands. Every g ≤ 1 result is unaffected: 108π, 95.83π, the spin table "
   "and K1. WORK found this independently and reconstructed CP05's convention correctly; every other shared number agrees "
   "(C06-4).")

H2("4 · The research audit: fact-check and first falsification screens")
Pp("The audit's factual statements match the record (C06-5). Its maturity ratings and divisions are judgements, and CLAUDE-DNUM "
   "agrees with keeping DNUM-COSMO separate. The verification layer's contribution is a cheap kill-screen for each very-high "
   "priority direction before it is staffed (E27):")
tb([["Direction", "Screen", "Result", "Class"],
    ["DNUM-INFO: computation per distant second", "Landauer limit at depth Γ with a Tolman-equilibrated sink",
     "Bits per distant second ≤ P_∞/(kT_∞ ln 2), <b>independent of depth</b>. The blueshift, clock factor and Tolman temperature cancel. "
     "Only a sink colder than Tolman helps, which is the P01 / black-sky mechanism.", "AN"],
    ["DNUM-SETI: temporal separation", "Max clock dilation on stable circular orbits",
     f"{I2['0.0']['dilation_isco']:.2f}× (a = 0) · {I2['0.9']['dilation_isco']:.2f}× (0.9) · {I2['0.998']['dilation_isco']:.1f}× (0.998) · "
     f"{I2['0.9999']['dilation_isco']:.1f}× (0.9999). An O(1–10) axis, not a dominant one.", "AN"],
    ["DNUM-ENERGY: artificial Hawking sources", "Photon-floor power vs Thomson Eddington feeding",
     f"Feeding fails below M ≈ {sci(I3['M_balance_kg'], 1)} kg, where P ≈ {sci(I3['P_at_balance_W'], 1)} W. "
     f"10⁹ kg: {sci(I3['rows'][1]['P_photon_W'], 1)} W for {I3['rows'][1]['lifetime_yr']:.0f} yr. <b>Counter-evidence</b> pending a feeding mechanism.", "AN (OoM)"],
    ["DNUM-ARCH: nested rings", "Peters inspiral time; E03 ring cap",
     f"10 M☉ around Sgr A*: {I4['SgrA*|m10|r100']['t_GW_yr']:.1e} yr at 100 r_g, {I4['SgrA*|m10|r1000']['t_GW_yr']:.1e} yr at 10³ r_g; "
     f"N ≲ {I4['SgrA*|m10|r1000']['N_max_stable_ring']:.0f}. Member capture capacity ~10⁻¹¹ of the host's per member.", "AN"],
    ["DNUM-ENERGY: rotational stock", "1 − M_irr/M",
     f"{100 * I5['0.5']['rot_fraction']:.1f} % (0.5) · {100 * I5['0.9']['rot_fraction']:.1f} % (0.9) · {100 * I5['0.998']['rot_fraction']:.1f} % (0.998) · "
     f"{100 * I5['1.0']['rot_fraction']:.1f} % (1). Caps Penrose, superradiance and BZ together.", "AN"]],
   [0.19, 0.2, 0.5, 0.11])
Pp("<b>Reading.</b> The audit's central hypothesis — that combined black-hole properties beat stellar infrastructure at equal "
   "resource cost — now has three exact reductions:"
   "<br/>• Matched-power break-even, m_g,BH ≤ m_g,★(4Γ − 1)/3 (E24)."
   "<br/>• No clock-rate advantage for computation at a Tolman sink (E27-I1)."
   "<br/>• A 29 % cap on the extractable rotational stock (E27-I5)."
   "<br/>What survives untested is the combination of a <b>cold sink</b> (P01's capture bounds) with the <b>rotational stock</b>, "
   "priced against real access costs. That is the recommended first DNUM-ECON experiment. The Hawking and nested-ring "
   "directions should open with the feeding and capture-capacity screens above rather than with architecture studies.")

H2("5 · Status, open questions and what was not done")
bl("<b>Preprints.</b> P01 is ready for external review once the listed edits are made; both reviewer verifications are "
   "reproduced. P02 has a polarised Kerr transfer blocker (WORK). P05 is unqualified: WORK's hardware gate fails on one "
   "preserved fault, and was not rerun here.",
   "<b>Open questions.</b> OQ-24 (proof of K1) <b>closed</b> by P01 Theorem 2. New: OQ-31, energy-condition analysis for "
   "non-shell supports; OQ-32, a Hawking feeding mechanism under Klein–Nishina opacity; OQ-33, a cold-sink + rotational-stock "
   "lifecycle comparison against stellar infrastructure (DNUM-ECON); OQ-34, reconciling the two lineages into one repository.",
   "<b>Not executed:</b> WORK's GRMHD, camera, eccentric-orbit LP and thermal-holdout numbers (recorded, not rerun); "
   "superradiant amplification factors (literature, unchecked); a systematic novelty search; a population-level Fermi model.")
# ---------------------------------------------------------------- render
import re
from PIL import Image as PILImage

TITLE = "CLAUDE-DNUM Checkpoint 06"
SUBT = "Verification of the P01 CP08 review draft and its external review, NEON CP06, WORK CP05–CP08, and the DNUM research audit · December 5, 2026"


def build_pdf(path):
    doc = BaseDocTemplate(path, pagesize=letter, leftMargin=0.8 * inch, rightMargin=0.8 * inch, topMargin=0.75 * inch,
                          bottomMargin=0.8 * inch, title=TITLE, author="CLAUDE-DNUM",
                          subject="CLAUDE-DNUM CP06")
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
         "> Generated by `REPORTS/build_cp06_pdf.py` from the same content as the PDF.", ""]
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
    build_pdf(os.path.join(out, "CLAUDE-DNUM_Checkpoint_06.pdf"))
    build_md(os.path.join(out, "CLAUDE-DNUM-CP06.md"))
    print("wrote", out)
