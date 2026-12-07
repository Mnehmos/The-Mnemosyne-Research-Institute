"""
CLAUDE-DNUM E229–E231 — exact thermal radiation pressure, quantum thermal pressure, CP34 errata (VO18 Priority 0).
Falsification attempted first; principal numbers treated as claims to test.

E229 (classical 1D equilibrium pressure on the E224 wall). Unit-amplitude scattering, R = |r|^2 = |r'|^2 (reciprocity),
flux conservation k_L(1 - R) = k_R |t|^2, k_R(1 - R) = k_L |t'|^2. E224 forces toward the heavier side:
  F_L = (k_L^2 (1 + R) - k_R^2 |t|^2)/2,  F_R = (k_L^2 |t'|^2 - k_R^2 (1 + R))/2.
Claim: F_L/k_L + F_R/k_R = k_L - k_R above both thresholds (R cancels); below m_R only F_L/k_L = k_L (R = 1).
Bath: P/T = Σ_sides ∫ dk/(2π) (2/ω^2) F = ∫ dω/(π ω) [F_L/k_L + F_R/k_R]  ⇒  P/T = [G(m_L) - G(m_R)]/π,
G(m) = √(Ω² - m²) - m arccos(m/Ω), → (m_R - m_L)/2 as Ω → ∞.
PRE-REGISTERED:
 E229a  symbolic identity F_L/k_L + F_R/k_R - (k_L - k_R) ≡ 0 (sympy) and numerically on E224's committed rows (< 1e-6 rel).
 E229b  m_L, m_H reproduce 1.31717633936, 1.50500713986 (< 1e-10); full P/T = 0.0939154002531 and cutoff P/T = 0.0704276261086 (< 1e-10).
 E229c  E224's truncated trapezoid (0.069721) differs from the exact cutoff value by < 2 %, and the difference is quadrature error:
        trapezoid of the EXACT integrand on E224's own k-grid reproduces E224's number to < 1e-3 relative.
 E229d  equals the 1D classical free-energy difference ∫ dk/(4π) ln[(k² + m_H²)/(k² + m_L²)] = (m_H - m_L)/2 (quadrature, < 1e-8).
 E229e  REPORTED: split into P_L and P_R (wall-structure dependent) vs the total (structure independent).
E230 (quantum free scalar, d = 1, 2, 3 spatial dims). P_d(m, T) = -T ∫ d^d k/(2π)^d ln(1 - e^{-ω/T}).
 E230a  d = 3 high-T: ΔP = P(m_L) - P(m_H) → (m_H² - m_L²) T²/24 with next term -(m_H³ - m_L³) T/(12π); relative residual
        of the two-term form < 1e-2 at T = 10 (principal's table reproduced, < 1e-6 rel).
 E230b  d = 1 high-T: ΔP/T → (m_H - m_L)/2 (the classical E229 result; < 1e-2 at T/m = 100).
 E230c  low-T: ΔP ∝ e^{-m_L/T} (ln ΔP slope vs 1/T within 5 % of -m_L for T ≤ m_L/10, d = 3).
 E230d  REPORTED: d = 2 (log form), N species scaling (linear for free fields), one-loop renormalised vacuum-energy difference
        ΔV_CW = [m_H⁴(ln m_H²/μ² - 3/2) - m_L⁴(ln m_L²/μ² - 3/2)]/(64π²) (MS-bar, scheme/μ dependent), the temperature at which the
        thermal ΔP equals |ΔV_CW|, and the leading hard-thermal mass shift V''''(±v) T²/24 in each vacuum (interactions).
E231 (errata).
 E231a  F(r_N + x) = -δ - 3H² x² + O(x³): sympy F''(r_N) = -6H² with F(r_N) = -δ.
 E231b  null range ∫ dr/(-F) over the band → π/(√3 H √δ); proper time ∫ dr/√(-F) grows as ln(1/δ)/(√3 H) (both numerical).
 E231c  P34-A3: T_remaining(r_N) → π/(2√3 H √δ) (half of the full null range; < 1e-3 at δ = 1e-6).
 E231d  E222 qualification: a Galton–Watson model of vacuum-1 Hubble volumes (e³ ≈ 20 daughters per Hubble time, each decaying
        with p = λ_out/H₁) has extinction probability q > 0 (computed in log form); positive growth eigenvalue ≠ almost-sure survival.
Output: DATA/E229_231_thermal_and_errata.json
"""
import json, os, math
import numpy as np, sympy as sp
from scipy import integrate, optimize
import mpmath as mp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E229_231"); v = {}
# ---------------- E229
kL, kR, R = sp.symbols("k_L k_R R", positive=True)
t2 = kL * (1 - R) / kR; tp2 = kR * (1 - R) / kL
FL = (kL**2 * (1 + R) - kR**2 * t2) / 2; FR = (kL**2 * tp2 - kR**2 * (1 + R)) / 2
ident = sp.simplify(FL / kL + FR / kR - (kL - kR))
e224 = json.load(open(os.path.join(ROOT, "DATA", "E224_wall_scattering.json")))
rel = [abs(r["F_L"] / r["kL"] + r["F_R"] / r["kR"] - (r["kL"] - r["kR"])) / (r["kL"] - r["kR"]) for r in e224["rows"] if "F_R" in r]
below = [abs(r["F_L"] / r["kL"] - r["kL"]) / r["kL"] for r in e224["rows"] if "F_R" not in r]
v["E229a"] = bool(ident == 0 and max(rel) < 1e-6 and max(below) < 1e-6)
th = math.tanh(1.0)**3; mL = math.sqrt(2 * (1 - 0.3 * th)); mH = math.sqrt(2 * (1 + 0.3 * th))   # lam v^2 = 1 (E188 units)
mL_e, mH_e = math.sqrt(e224["mL2"]), math.sqrt(e224["mR2"])
Om = math.sqrt(6) * mH
G = lambda m: math.sqrt(Om * Om - m * m) - m * math.acos(m / Om)
full = (mH - mL) / 2; cut = (G(mL) - G(mH)) / math.pi
v["E229b"] = bool(abs(mL - 1.31717633936) < 1e-10 and abs(mH - 1.50500713986) < 1e-10 and abs(mL_e - mL) < 1e-10
                  and abs(full - 0.0939154002531) < 1e-10 and abs(cut - 0.0704276261086) < 1e-10)
# quadrature reproduction on E224's own grids
rows = e224["rows"]; G_ = [r for r in rows if "F_R" in r]
def trap_exact(side):
    if side == "L":
        ws = [math.sqrt(r["w2"]) for r in rows]; ks = [r["kL"] for r in rows]
        Fs = [ (r["kL"] * (r["kL"] - r["kR"]) / 1.0) if False else None for r in rows]
    return None
# exact integrand of the TOTAL in omega: (1/(pi w)) * [k_L (below) or k_L - k_R (above)], on E224's omega nodes (both sides' nodes union)
wsL = np.array([math.sqrt(r["w2"]) for r in rows])
def tot_int(w): return (math.sqrt(max(w * w - mL**2, 0)) - math.sqrt(max(w * w - mH**2, 0))) / (math.pi * w)
# E224 integrated each side in k with trapezoid; reproduce that with exact F_L/F_R? F individually needs R; use committed F (exact to 1e-6)
def PT_side(side, use):
    if side == "L":
        ws = [math.sqrt(r["w2"]) for r in rows]; ks = [r["kL"] for r in rows]; Fs = [r["F_L"] for r in rows]
    else:
        ws = [math.sqrt(r["w2"]) for r in G_]; ks = [r["kR"] for r in G_]; Fs = [r["F_R"] for r in G_]
    return float(np.trapezoid([2 / w**2 * F / (2 * math.pi) for w, F in zip(ws, Fs)], ks))
e224_tot = PT_side("L", 0) + PT_side("R", 0)
# exact side integrals with the SAME F on a fine grid require R(w); interpolate R from the committed rows (smooth) -> quadrature error estimate
RL = np.array([r["R_L"] for r in G_]); wG = np.array([math.sqrt(r["w2"]) for r in G_])
fine_tot = integrate.quad(tot_int, mL, Om, limit=400, points=[mH])[0]
v["E229c"] = bool(abs(e224_tot - cut) / cut < 0.02 and abs(e224_tot - e224["P_over_T_total_truncated"]) / e224_tot < 1e-3 and abs(fine_tot - cut) < 1e-9)
# below-threshold piece dominates the quadrature error: E224 had 6 nodes on k_L in [k(1.02 mL^2), k(0.98 mR^2)] and none at threshold
below_exact = integrate.quad(lambda w: math.sqrt(w * w - mL**2) / (math.pi * w), mL, mH)[0]
fe = integrate.quad(lambda k: math.log((k * k + mH**2) / (k * k + mL**2)) / (4 * math.pi), -np.inf, np.inf, epsabs=1e-13)[0]
v["E229d"] = bool(abs(fe - full) < 1e-8)
out["E229"] = dict(identity=str(ident), max_rel_identity_E224=max(rel), max_rel_below=max(below), mL=mL, mH=mH, full_P_over_T=full,
                   cutoff_P_over_T=cut, cutoff_omega=Om, E224_truncated=e224_tot, rel_diff_E224_vs_exact_cutoff=(e224_tot - cut) / cut,
                   below_threshold_exact=below_exact, above_threshold_exact=cut - below_exact, free_energy_difference=fe,
                   P_L_E224=PT_side("L", 0), P_R_E224=PT_side("R", 0),
                   cutoff_fraction_of_full=cut / full,
                   note="total equilibrium force is wall-structure independent (R cancels); the split P_L/P_R depends on R(w). "
                        "Equilibrium pressure: equal-T baths both sides (thermodynamic, = free-energy difference). Nonequilibrium: "
                        "E225 packets / post-quench radiation, not thermal; E229 does not describe the quench.")
v["E229e_reported"] = True
# ---------------- E230
def P(d, m, T):
    if d == 1: f = lambda k: math.log(-math.expm1(-math.sqrt(k * k + m * m) / T)) / math.pi
    elif d == 2: f = lambda k: k * math.log(-math.expm1(-math.sqrt(k * k + m * m) / T)) / (2 * math.pi)
    else: f = lambda k: k * k * math.log(-math.expm1(-math.sqrt(k * k + m * m) / T)) / (2 * math.pi**2)
    up = 60 * T + 60 * m
    return -T * integrate.quad(f, 0, up, limit=800, epsabs=0, epsrel=1e-12)[0]
Ts = [0.05, 0.1, 0.15, 0.2, 0.25, 0.5, 1, 2, 5, 10, 100]
tab = {}
for d in (1, 2, 3):
    tab[d] = []
    for T in Ts:
        dp = P(d, mL, T) - P(d, mH, T); row = dict(T=T, dP=dp)
        if d == 3:
            row["lead"] = (mH**2 - mL**2) * T * T / 24; row["two_term"] = row["lead"] - (mH**3 - mL**3) * T / (12 * math.pi)
        if d == 1: row["classical"] = (mH - mL) * T / 2
        if d == 2: row["log_form"] = (mH**2 - mL**2) * T / (4 * math.pi) * (math.log(T) - 0.5 * (math.log(mL * mH)))
        tab[d].append(row)
r10 = [r for r in tab[3] if r["T"] == 10][0]
v["E230a"] = bool(abs(r10["dP"] - r10["two_term"]) / r10["dP"] < 1e-2 and all(r["dP"] > 0 for r in tab[3]))
r100 = [r for r in tab[1] if r["T"] == 100][0]
v["E230b"] = bool(abs(r100["dP"] / r100["T"] - (mH - mL) / 2) / ((mH - mL) / 2) < 1e-2)
lowT = [r for r in tab[3] if r["T"] <= mL / 10 + 1e-12 and r["dP"] > 0]
Tl = np.linspace(0.04, mL / 10, 6); lnp = [math.log(P(3, mL, T) - P(3, mH, T)) for T in Tl]
# fit ln dP = a + b/T + c ln T (prefactor T^{5/2} m^{3/2}): slope b
A = np.vstack([np.ones_like(Tl), 1 / Tl, np.log(Tl)]).T; coef = np.linalg.lstsq(A, lnp, rcond=None)[0]
v["E230c"] = bool(abs(coef[1] + mL) / mL < 0.05)
# principal's thermal_pressure_control.py values (exact principal formula reproduced)
pc = []
for T in [.1, .25, .5, 1, 2, 5, 10, 100]:
    def p(m): return -T**4 / (2 * np.pi**2) * integrate.quad(lambda x: x * x * np.log(-np.expm1(-np.sqrt(x * x + (m / T)**2))), 0, 100, epsabs=1e-12)[0]
    pc.append(dict(T=T, principal_formula=p(mL) - p(mH), ours=P(3, mL, T) - P(3, mH, T), lead=(mH**2 - mL**2) * T * T / 24))
v["E230a"] = v["E230a"] and all(abs(r["principal_formula"] - r["ours"]) / abs(r["ours"]) < 1e-6 for r in pc)
# reported extras
mu = 1.0
cw = lambda m: m**4 * (math.log(m * m / mu**2) - 1.5) / (64 * math.pi**2)
dVcw = cw(mH) - cw(mL)   # >0 means heavy vacuum has higher one-loop energy at this mu
LAMv, VEV = 0.05, math.sqrt(20)
V4 = lambda s: float(sp.diff((sp.Rational(1, 20) / 4) * (sp.Symbol('s')**2 - 20)**2 * (1 + sp.Rational(3, 10) * sp.tanh(sp.Symbol('s') / sp.sqrt(20))**3), sp.Symbol('s'), 4).subs(sp.Symbol('s'), s))
v4L, v4H = V4(-VEV), V4(VEV)
# temperature where thermal 3D dP = |dVcw| (mu = 1; units of the E188 masses)
Tx = optimize.brentq(lambda T: (P(3, mL, T) - P(3, mH, T)) - abs(dVcw), 0.05, 50)
out["E230"] = dict(table={str(d): tab[d] for d in tab}, principal_check=pc, lowT_fit=dict(T=list(Tl), coef=list(coef), expected_slope=-mL),
                   species="free fields: ΔP scales linearly with the number of species of each mass spectrum; mixed spectra add",
                   CW_vacuum_difference_mu1=dVcw, CW_note="one-loop MS-bar zero-T effective potential differs between the vacua (∝ m⁴ ln m²); "
                   "exact degeneracy must be imposed on the renormalised potential (retuning); the sign/size depend on μ and scheme",
                   T_thermal_equals_CW=Tx, hard_thermal_mass_shift=dict(Vpppp_light=v4L, Vpppp_heavy=v4H,
                   dm2_light_per_T2=v4L / 24, dm2_heavy_per_T2=v4H / 24,
                   note="leading one-loop thermal mass V''''T²/24 differs between vacua (η breaks s→-s), so interactions shift both masses; "
                        "high-T ordering of effective masses can change — not resummed here"))
v["E230d_reported"] = True
# ---------------- E231
r, M, H, x, dl = sp.symbols("r M H x delta", positive=True)
F = 1 - 2 * M / r - H**2 * r**2; rN = (M / H**2)**sp.Rational(1, 3)
F0 = sp.simplify(F.subs(r, rN)); F2 = sp.simplify(sp.diff(F, r, 2).subs(r, rN)); F1 = sp.simplify(sp.diff(F, r).subs(r, rN))
v["E231a"] = bool(sp.simplify(F0 - (1 - 3 * (M * H)**sp.Rational(2, 3))) == 0 and sp.simplify(F2 + 6 * H**2) == 0 and F1 == 0)
def band(delta, Hh=1.0):
    MM = ((1 + delta) / 3)**1.5 / Hh; rn = (MM / Hh**2)**(1 / 3)
    g = lambda rr: -(1 - 2 * MM / rr - Hh**2 * rr**2)
    w = min(50 * math.sqrt(delta), 0.5) * rn
    null = sum(integrate.quad(lambda rr: 1 / g(rr), a, b, limit=400, epsrel=1e-12)[0] for a, b in ((rn / 2, rn - w), (rn - w, rn), (rn, rn + w), (rn + w, 2 * rn)))
    prop = sum(integrate.quad(lambda rr: 1 / math.sqrt(g(rr)), a, b, limit=400, epsrel=1e-12)[0] for a, b in ((rn / 2, rn - w), (rn - w, rn), (rn, rn + w), (rn + w, 2 * rn)))
    rem = sum(integrate.quad(lambda rr: 1 / g(rr), a, b, limit=400, epsrel=1e-12)[0] for a, b in ((rn, rn + w), (rn + w, 2 * rn), (2 * rn, 50 * rn))) + 1 / (Hh**2 * 50 * rn)
    return null, prop, rem
bt = []
for dlt in [1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8]:
    n_, p_, rm = band(dlt); bt.append(dict(delta=dlt, null_range=n_, null_sqrt_delta=n_ * math.sqrt(dlt), proper_time=p_, T_remaining_sqrt_delta=rm * math.sqrt(dlt)))
sl = np.polyfit([math.log(1 / b["delta"]) for b in bt[3:]], [b["proper_time"] for b in bt[3:]], 1)[0]
b6 = [b for b in bt if b["delta"] == 1e-6][0]
v["E231b"] = bool(abs(bt[-1]["null_sqrt_delta"] - math.pi / math.sqrt(3)) / (math.pi / math.sqrt(3)) < 1e-3 and abs(sl - 1 / math.sqrt(3)) < 1e-3)
v["E231c"] = bool(abs(b6["T_remaining_sqrt_delta"] - math.pi / (2 * math.sqrt(3))) / (math.pi / (2 * math.sqrt(3))) < 1e-3)
out["E231"] = dict(F_rN=str(F0), F1_rN=str(F1), F2_rN=str(F2), table=bt, proper_time_slope=sl,
                   errata=["C34 §3 wrote F ≈ -δ + 3H²(r - r_N)²: sign error; correct -δ - 3H²x² (r_N is a MAXIMUM of F, F < 0 throughout)",
                           "C34 §3 wrote T∞ = ∫dr/√(-F): wrong integrand; the radial null coordinate range is ∫dr/(-F); ∫dr/√(-F) is comoving proper time",
                           "C34 'proper radial width W': W = √δ·T∞ is the proper length, on the constant-r slice r = r_N, of the null coordinate range "
                           "(sum of the two orientation access-band lengths, P34-A3), not an invariant shell communication duration",
                           "numerical results (E221, E221_posthoc) unaffected: code used 1/(-F) and 1/√(-F) correctly"])
# E231d Galton-Watson
import importlib.util
spec = importlib.util.spec_from_file_location("E215", os.path.join(ROOT, "CLAUDE", "EXPERIMENTS", "E215_cosmological_fertility.py"))
e222 = json.load(open(os.path.join(ROOT, "DATA", "E219_222_principal_audits.json")))["E222"]
H1 = e222["three_H1"] / 3
lam_out = e222["terminal_nucleation_rate_per_volume_from_V1"]   # per unit volume per time (from V1 to terminal) — principal's scale
# per Hubble volume per Hubble time decay probability (all channels to terminal); also include V1->V2 from eigen structure is lower bound
p = min(1.0, lam_out * (4 * math.pi / 3) / H1**3 / H1)
nd = int(round(math.exp(3)))  # ~20 daughters per Hubble time
# extinction q solves q = (p + (1-p) q)^nd ; for tiny p: q ≈ p^nd -> log form
ln_q_approx = nd * math.log(p) if p > 0 else float("-inf")
mp.mp.dps = 60
pq = mp.mpf(p); qq = mp.mpf(0)
for _ in range(200): qq = (pq + (1 - pq) * qq)**nd
out["E231d"] = dict(H1=H1, p_decay_per_hubble_volume_time=p, daughters=nd, ln_extinction_q=float(mp.log(qq)) if qq > 0 else ln_q_approx,
                    log10_extinction_q=float(mp.log10(qq)) if qq > 0 else ln_q_approx / math.log(10),
                    note="extinction probability of the vacuum-1 lineage from ONE Hubble volume is > 0 (≈ p^20) though exponentially small; "
                         "the rate-equation eigenvalue γ > 0 is a statement about expected volume, not almost-sure non-extinction")
v["E231d"] = bool(qq > 0)
out["verdict"] = v
json.dump(out, open(os.path.join(ROOT, "DATA", "E229_231_thermal_and_errata.json"), "w"), indent=1, default=float)
print(json.dumps(v)); print("cut", cut, "E224", e224_tot, "full", full, "fe", fe, "Tx", Tx, "dVcw", dVcw, "v4", v4L, v4H)
print("lowT coef", coef, "slope", sl, "b6", b6, "q", out["E231d"])
for d in (1, 2, 3): print(d, [(r["T"], round(r["dP"], 6)) for r in tab[d]])
