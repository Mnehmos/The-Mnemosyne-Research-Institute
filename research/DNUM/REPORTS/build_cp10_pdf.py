"""Build REPORTS/CLAUDE-DNUM_Checkpoint_10.pdf and CLAUDE-DNUM-CP10.md. Headline numbers are read from DATA/E36–E44 JSON."""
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
    c.drawRightString(7.7 * inch, 10.62 * inch, "CHECKPOINT 10 / DECEMBER 5, 2026")
    c.setStrokeColor(RULE); c.setLineWidth(0.5); c.line(0.8 * inch, 10.55 * inch, 7.7 * inch, 10.55 * inch)
    c.drawString(0.8 * inch, 0.55 * inch, "Directive 15: consolidation, counterexamples, expansion")
    c.drawRightString(7.7 * inch, 0.55 * inch, str(doc.page))
    c.restoreState()


def sci(x, d=2):
    m, e = f"{x:.{d}e}".split("e")
    sup = str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{m}×10{sup}"



# ---------------------------------------------------------------- content
e36, e37, e38, e39 = D("E36_active_client.json"), D("E37_multitier_clocks.json"), D("E38_concealment_environments.json"), D("E39_energy_ledger.json")
e40, e41, e42, e43, e44 = (D("E40_kerr_radiators_returning.json"), D("E41_gw_technosignatures.json"),
                           D("E42_hardware_boundaries.json"), D("E43_fermi_multidim.json"), D("E44_parent_child_cosmology.json"))
W = 6.9 * inch
B = []
def H2(t): B.append(("h2", t))
def H3(t): B.append(("h3", t))
def Pp(t): B.append(("p", t))
def bl(*i): B.append(("bul", list(i)))
def tb(rows, fr): B.append(("tbl", rows, [W * f for f in fr]))
def fig(f, c): B.append(("fig", f, c, 0.95))

fd = e36["E_free_dilation_beyond_isco"]
env = e38["A_environments"]; ek = list(env.keys())
idf = e38["B_identifiability"]
def xm(k):
    v = idf[k]["x_min"]
    return "never (≥ 0.6)" if v is None else (v if isinstance(v, str) else f"{100 * float(v):.1f} %")
cav = e42["A_cavity"]["cavities"]; tov = e42["C_tov_causal"]["max_mass"]; ring = e42["D_photon_ring"]
lis = e41["A"]["M=1e+06|m=10|r=10rg"]; lisA = e41["A"]["M=1e+06|m=1000|r=30rg"]
base = e43["baseline"]; near = e43["power near threshold (1e25-1e31 W)"]
cos = e44

Pp("<b>Inputs.</b> Directive 15, archived in <i>NEON/DIRECTIVES/DNUM-Directive-15.md</i>. Recovered for this checkpoint: "
   "CLAUDE CP08–CP09, NEON D14 CP01–CP02, WORK CP05–CP08 (reports only; no data or code), P01 v0.2 and Directive 14 "
   "with Addenda A–B. <b>Executed:</b> nine new experiments (E36–E44), an audit of every negative result (C10) and two "
   "self-errata. The literature audit relied on search results: a proposed network change for arXiv access could not be "
   "approved from the mobile app, and nothing was changed. Full audit: <i>CLAUDE/COUNTEREXAMPLES/C10_negative_results_audit.md</i>.")

H2("1 · Negative results: universal or conditional?")
Pp("Each negative result is classed as <b>U</b> (a universal theorem within a stated theory), <b>C</b> (a conditional "
   "engineering exclusion) or <b>M</b> (model-dependent). No result is promoted to a universal prohibition unless it is class U, "
   "and every U entry names the hypothesis whose failure defeats it.")
tb([["Result", "Class", "Fails if …"],
    ["One-way speed-up ≤ D; never beats suspension", "U (suspendable clients)", "Client can neither suspend nor underclock (biology): dilation then becomes the unique uniform slow-down (§2)"],
    ["No static clock faster than infinity", "U", "Spacetime non-static, strong energy condition violated, or no flat asymptotic reference"],
    ["Route costs: shell D ≤ 2.236; Kerr ISCO 10.8 the only energy-releasing route", "C, <b>partly wrong</b>", "Bound-unstable orbits release energy up to D = 43; self-gravitating cavities give D ≤ 5"],
    ["Feedback unstable; autonomy ≥ D", "C", "Predictor controllers (robustness ∝ e^(−λτ))"],
    ["Micro holes cannot host hardware", "C (tidal); U at fm scale", "No hole needed: cavities avoid tides. At fm scale, Hawking irradiation of 10³³–10³⁶ W m⁻² excludes hardware outright"],
    ["Concealable power ≤ 4σT⁴⟨A_sh⟩", "U for capture only", "Camouflage is a separate channel, 10⁷–10¹³ times larger in hostile nuclei"],
    ["Concealment loosens N bounds ≤ 1.09×", "M, <b>narrowed</b>", "Camouflage; flexible natural SEDs"],
    ["Orbiting radiators capture less heat", "C (holds in Kerr)", "Ergoregion emitters capture negative-energy photons"],
    ["LISA signature costs ≥ 1.8×10³³ W", "C", "Floor is δ·L_GW for any mechanism; non-dissipative gravitational exchange emits no light"],
    ["P01 capture theorems", "U (geodesic optics)", "Plasma, diffraction at λ ≳ r_g, stimulated scattering"]],
   [0.34, 0.17, 0.49])

H2("2 · Active clients and multilevel clocks (items 2–3)")
bl(f"<b>Time-scaling equivalence (E36-A, B).</b> For a client that thinks for t_k between dependent jobs, dilation by D, "
   f"uniform underclocking by D and fine-grained suspension all give the same experienced cycle time, t_k + (t_job + t_rt)/D. "
   f"Example: t_job = 1 h, a 12 h round trip and D = 10.8 give a {e36['A_cycle_times_s']['tk=60|tjob=3600|trt=43200|D=10.8']['speedup_dilation_vs_conventional']:.1f}× experienced speed-up. "
   "The strategies differ only in gap structure and in external throughput, which falls by D in every case. Dilation is "
   "the unique uniform, gap-free slow-down for clients that can neither suspend nor underclock (biological observers). "
   "It is never selective: the whole external universe speeds up, not just the computer. "
   "Continuous industrial systems, spacecraft and digital minds have cheaper flat-space substitutes.",
   f"<b>Bound-unstable dilation (E36-E; Figure 1a).</b> Prograde circular orbits between the marginally bound radius and "
   f"the ISCO release energy on placement (E &lt; 1) and reach D = {fd['a=0.9']['D_at_r_mb']:.1f}, "
   f"{fd['a=0.998']['D_at_r_mb']:.0f} and {fd['a=0.9999']['D_at_r_mb']:.0f} at a = 0.9, 0.998 and 0.9999, against 2.7, "
   f"{fd['a=0.998']['D_isco']:.1f} and {fd['a=0.9999']['D_isco']:.1f} at the ISCO. The price is control, not energy: "
   "around Sgr A* the instability grows by a factor e no faster than every 12 min (a = 0.998) to 51 min (a = 0.9999). "
   "The Schwarzschild limits (r_mb = 4, D = 2) and an analytic Lyapunov exponent derived here are reproduced exactly.",
   f"<b>Ratio emulation (E37).</b> Two nodes plus local underclocking emulate any set of clock ratios, with two "
   f"exceptions. (i) <b>Latency.</b> All clock ratios lie within a few r_g, so an intermediate tier cuts the client's round "
   f"trip by {min(v['latency_gain'] for v in e37['B_emulation_latency'].values()):.0f}–{max(v['latency_gain'] for v in e37['B_emulation_latency'].values()):.0f}× "
   "against a far node (aligned orbits; orbital phase adds up to ~π r). (ii) <b>Non-scalable members.</b> A biological "
   "habitat and an archive need physically distinct D bands at the same time, and a two-node system serves at most two. "
   "Mid-tier human supervisors reduce the far node's autonomy demand by only 1–4 %, because light travel time dominates.")

H2("3 · Environmental concealment (item 4)")
fig("CLAUDE-DNUM-CP10_overview.png",
    "Figure 1. (a) Bound but unstable Kerr orbits extend energy-releasing dilation beyond the ISCO (dotted). (b) Capture "
    "ceilings (hole shadow, E33) against camouflage ceilings (3σ of the natural band luminosity; environment inputs "
    "assumed). (c) Kerr radiators: capturing more waste heat always comes with stronger blue-shifted background heating. "
    "(d) Prior and posterior ranges given silence (E43): only local power moves; concealment parameters do not.")
bl("<b>Capture, camouflage and attribution are separated.</b> The capture ceiling at 300 K ranges from "
   f"{sci(env[ek[4]]['capture_ceiling_W_T300'], 1)} W (super-Eddington, 10⁶ M☉) to {sci(env[ek[5]]['capture_ceiling_W_T300'], 1)} W "
   f"(jet, 10⁹ M☉). Camouflage ceilings are {sci(env[ek[0]]['camouflage_ceiling_W'], 0)} W (quiet nucleus) to "
   f"{sci(env[ek[3]]['camouflage_ceiling_W'], 1)} W (dusty nucleus), i.e. 10⁷–10¹³ times larger. "
   f"Radiators survive the host's irradiation beyond R_min = {env[ek[2]]['R_min_pc_T300']:.2f}–{env[ek[3]]['R_min_pc_T300']:.1f} pc "
   "(300 K, AGN-class hosts) and remain unresolved at 0.3″ for hosts beyond 0.5–1.5 Mpc.",
   "<b>Spectral identifiability (E38-B).</b> Can a 300 K waste-heat blackbody be told apart from a torus continuum? "
   f"The smallest detectable band fraction at a 2 % systematic floor is {xm('Tw=300|s=0.02|fixed template, amplitude only (1 param)')} "
   f"if the natural SED is a known template, and {xm('Tw=300|s=0.02|torus, fixed 100-1500 K range, free q (2 params)')} with a "
   f"fixed temperature range. It is <b>{xm('Tw=300|s=0.02|torus only (4 params)')}</b> once the natural model is flexible. "
   "Hostile environments therefore <b>do</b> reduce technological identifiability even as they raise escaping radiation. "
   "The thermal capture ceiling alone no longer rejects environmental concealment (C10-3).")

H2("4 · Gravitational thermodynamics and energy (items 5–6)")
k0 = "a=0.998|r=1.237|prograde"; rad = e40["A_radiators"]
bl(f"<b>Kerr radiators (E40-A; Figure 1c).</b> At every spin tested (a = 0–0.998), orbiting radiators capture less waste "
   f"heat than static or ZAMO radiators, and higher capture always brings stronger background heating; check against "
   f"E34: {e40['A_check_r6_static_a0_vs_E34']['this']:.4f} vs 0.146. "
   f"At the a = 0.998 ISCO, {100 * rad[k0]['negative_energy_photon_fraction']:.0f} % of a radiator's photons carry negative "
   "Killing energy and are all captured: dumping waste heat there draws on the hole's spin (a radiative Penrose effect; "
   "novelty unchecked).",
   f"<b>Returning radiation (E40-B; OQ-44).</b> {100 * e40['B_returning_schwarzschild']['luminosity_weighted']['returned_to_disk']:.2f} % "
   "of a Schwarzschild thin disk's Killing output returns to the disk. Direct capture (0.30 %) plus crossings inside the "
   "ISCO (0.36 %) bracket E35's 0.42 %.",
   f"<b>Energy ledger (E39).</b> Per kg of fuel at a = 0.998: binding 0.321, escaping 0.304, collected 0.152 (50 % sky "
   f"coverage), useful 0.076 (half-Carnot), with {e39['A_thin_disk']['a=0.998|f_cov=0.5']['radiator_m2_per_useful_W'] * 1e3:.1f}×10⁻³ m² "
   f"of 300 K radiator per useful watt. Spin-up reproduces Bardeen (M/M₀ = {e39['B_spin_up']['a=0.998']['M_over_M0']:.3f} at "
   f"a = 0.998). The rotational reservoir is {100 * e39['C_rotational']['a=0.998']['rotational_fraction']:.0f} % of M; "
   "MAD jets (literature, ≈140 % per accreted mass) deplete it in 8×10⁸–8×10¹⁰ yr. Penrose (20.7 %) and superradiance "
   "(4.4 % EM, 138 % GW) are per-interaction gains drawn from the same reservoir. Fusion yields 0.0071. A fed micro hole "
   "converts 100 % but is capped at 6.3 W kg⁻¹ (E32). Delivery energy is at most 10⁻⁵ of yield, so supply "
   "<i>rate</i> binds. Applied to H34, WORK's H24 break-even rule gives natural supply budgets from 5×10²⁴ W (quiet "
   "Bondi) to 3×10³⁷ W (Seyfert).")

H2("5 · Gravitational-wave technosignatures (item 7)")
Pp(f"Any mechanism that changes a node's inspiral rate by a fraction δ must exchange δ·L_GW with the orbit. For a 1 rad, "
   f"4-year signature that floor is ≥ {sci(lis['energy_exchange_floor_W'], 1)} W, against ≥ {sci(lis['photon_rocket_W'], 1)} W for a "
   f"photon rocket. Changing the node's mass by gas collection needs {sci(lis['mass_change_Msun_for_1rad'], 1)}–0.8 M☉ in 4 yr, "
   "10¹¹–10¹⁸ times its natural Bondi growth in a RIAF: anomalous, but the infalling mass must dissipate its energy and "
   "would shine. Only non-dissipative gravitational exchange with a partner mass is dark, and it resembles a natural "
   f"resonance. In quiet nuclei the attribution threshold equals the detection threshold. In AGN disks, Type-I migration "
   f"(order-of-magnitude torque; Σ assumed) dephases natural EMRIs by up to {lisA['natural_dPsi_rad']['type-I migration, Sigma=1e+07 kg m^-2, h=0.01 (assumption)']:.0f} rad, "
   f"raising the cost of an attributable signature to {sci(lisA['attribution']['type-I migration, Sigma=1e+07 kg m^-2, h=0.01 (assumption)']['photon_rocket_W'], 0)} W.")

H2("6 · Hardware boundaries (item 8)")
bl(f"<b>Gravitational cavity (E42-A, derived).</b> Inside a static massive shell, spacetime is flat and every clock runs at "
   "D = 1/√(1 − 2M/R), with no tidal stress and no acceleration. The Israel junction gives p/σ = (1 − s)/(4s), so D ≤ 5 "
   "under the dominant energy condition (the known 25M/12 bound), D &lt; 3 for collisionless shells, and only "
   f"D − 1 = {sci(e42['A_cavity']['real_material']['D_minus_1'], 1)} for real materials. A 1 m cavity at D = 2 needs "
   f"{cav['D=2.0|R=1m']['shell_mass_MJ']:.2f} M_J of shell, against 2×10³⁴ kg for tidal-limited biology beside a hole. "
   "The obstacle moves from tides to the shell's equation of state (OQ-45).",
   f"<b>Tidal and Hawking edges (E42-B).</b> Hardware of 10 nm needs ≥ {sci(e42['B_tidal_hawking']['10 nm, sigma/rho 5e7|x=1.24']['M_min_kg'], 1)} kg "
   "at the Kerr ISCO. At femtometre scale the required 10¹²–10¹³ kg hole is the size of the hardware and irradiates it at "
   "10³³–10³⁶ W m⁻²: excluded outright.",
   f"<b>Compact stars and delay lines.</b> The causal-EOS TOV maximum (compactness {tov['compactness']:.3f}; literature "
   f"0.354) has surface D = {tov['D_surface']:.2f} and centre D = {tov['D_centre']:.1f}. Light on prograde photon orbits "
   f"loses a factor e^(λT) per orbit, with λT = 2π (Schwarzschild), {ring['a=0.998']['lambda_T_per_orbit']:.2f} (a = 0.998) "
   f"and {ring['a=0.9999']['lambda_T_per_orbit']:.3f} (a = 0.9999). Near-extremal photon rings could therefore act as "
   "delay-line memory: computation that exploits a gravitational process with no hardware near the horizon.")

H2("7 · Fermi population model (item 9)")
Pp(f"Nine dimensions: emergence × longevity, power, adoption of gravitational infrastructure, clock ratio, capture, "
   f"waste-heat temperature, camouflage, survey threshold and attribution. Silence removes "
   f"{100 * base['fraction_prior_excluded']:.0f} % of the baseline prior, and 98 % of the corner with N &gt; 100 per galaxy and "
   f"P &gt; 10³⁰ W. Across seven prior sets, the only parameters silence identifies are local power (first-order "
   f"sensitivity {near['params']['logP']['S1_log10Nexp']:.2f}–{base['params']['logP']['S1_log10Nexp']:.2f}) and, near the "
   f"threshold, waste-heat temperature ({near['params']['logTw']['S1_log10Nexp']:.2f}). Capture, camouflage, attribution "
   "and clock ratio are unidentifiable (KL ≈ 0). The high-power survivors (1.5–7 %) survive mainly through cold (~35 K) waste "
   "heat, i.e. spectral transformation rather than gravitational concealment. A far-IR survey would test that channel "
   "(OQ-47). <b>Conclusions that survive every prior set:</b> silence constrains power, not concealment; and gravitational "
   "concealment is not the dominant survival route.")

H2("8 · Parent–child cosmology (item 10)")
bl(f"<b>Model.</b> Oppenheimer–Snyder collapse from rest (a closed dust FRW interior, Darmois–Israel matched to "
   f"Schwarzschild) plus an Einstein–Cartan spin–torsion bounce. The bounce density follows from α = κ(ħc)²/32: "
   f"{sci(cos['A_cartan_density']['neutron']['rho_C_kg_m3'], 1)} kg m⁻³ for neutrons, about 10⁻³⁸ of the Planck density "
   "(derived here; check against the full texts).",
   f"<b>Conservation.</b> Without particle production, the child inherits the parent's baryon number. A child with 10⁸⁰ "
   f"baryons needs a {sci(cos['B_inheritance']['parent_mass_Msun'], 1)} M☉ parent, "
   f"{cos['B_inheritance']['shortfall_orders']:.0f} orders beyond known holes. That the observable universe's Schwarzschild "
   "radius equals its Hubble radius is an identity of the critical density, not evidence.",
   f"<b>Falsification criteria.</b> (i) Rotation inherited from a Kerr parent grows as ω/H ∝ a through the radiation era. "
   f"Meeting (σ_V/H)₀ &lt; 4.7×10⁻¹¹ needs initial ω/H &lt; {sci(cos['C_spin_inheritance']['neutron']['required_initial_omega_over_H'], 0)}, "
   f"i.e. ~{cos['C_spin_inheritance']['electron']['efolds_of_inflation_to_suppress_O1']:.0f}–{cos['C_spin_inheritance']['neutron']['efolds_of_inflation_to_suppress_O1']:.0f} "
   "e-folds of dilution, the same scale standard inflation needs. (ii) Collapse from rest implies k = +1; for a pure-dust "
   "child, Planck+BAO requires a/a_max &lt; 0.005 today. (iii) In classical GR no signal passes from child to parent after "
   "the horizon forms, so inheritance is one-way and fixed at formation.")

H2("9 · Literature, errata and status")
bl("<b>Literature (search results only).</b> Reiss & Feng is now published in <i>Acta Astronautica</i> (2026). It uses "
   "photon-radius orbits and a Type II network at dilation 10⁴. An OSF preprint, \"Falling Forward\" (author and year "
   "unconfirmed), may be earlier prior art for the same motive. Other items checked: Opatrný, Richterek & Bakala (AJP "
   "2017, three authors); Hsiao et al. (MNRAS 2021); Tchekhovskoy, Narayan & McKinney 2011 (MAD ≈ 140 %); Teukolsky & "
   "Press; Wald 20.7 %; GW technosignatures (Sellers et al. 2022; Jackson & Benford; Abramowicz et al.); Popławski; "
   "Saadeh et al. 2016; Planck 2018. Full-text reproduction is still blocked (OQ-50).",
   "<b>Self-errata.</b> (1) CL-45: \"Kerr ISCO is the only energy-releasing route\" is false (CL-61). (2) C09-2 item 3 "
   "and the CP09 report: \"no static self-supported DEC structure exceeds γ = 2.236\" holds only for light structures "
   "around a hole; a cavity reaches 5. (3) CL-52 is narrowed to capture-based concealment. The historical reports are "
   "left unchanged; the ledger carries the errata.",
   "<b>Reciprocal audit.</b> WORK's H24 rule is applied here, but WORK's data and code are absent. Of NEON's questions, "
   "Q-NEW-03 and Q-NEW-04 are executed and Q-NEW-01 partly. Still pending: Directive 14 Addendum D text, the WORK "
   "archives, and arXiv access. Nothing has been submitted.")
# ---------------------------------------------------------------- render
import re
from PIL import Image as PILImage

TITLE = "CLAUDE-DNUM Checkpoint 10"
SUBT = "Directive 15: negative-results audit and exploratory expansion · December 5, 2026 · CLAUDE-DNUM computational verification layer"


def build_pdf(path):
    doc = BaseDocTemplate(path, pagesize=letter, leftMargin=0.8 * inch, rightMargin=0.8 * inch, topMargin=0.75 * inch,
                          bottomMargin=0.8 * inch, title=TITLE, author="CLAUDE-DNUM",
                          subject="CLAUDE-DNUM CP10")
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
         "> Generated by `REPORTS/build_cp10_pdf.py` from the same content as the PDF.", ""]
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
    build_pdf(os.path.join(out, "CLAUDE-DNUM_Checkpoint_10.pdf"))
    build_md(os.path.join(out, "CLAUDE-DNUM-CP10.md"))
    print("wrote", out)
