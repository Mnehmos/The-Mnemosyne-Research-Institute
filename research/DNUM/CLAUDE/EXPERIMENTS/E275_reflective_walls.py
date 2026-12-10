"""
CLAUDE-DNUM E275 — reflection-dominated wall challenge (CP38; registered in CLAUDE/VALIDATION/CP38_preregistration.md, commit 587b012,
before this run).
Admissible three-vacuum potential (bounded below, smooth, degenerate vacua): V(φ) = ½ W'(φ)², W'(φ) = φ(1 − φ²) h(φ),
h(φ) = a + bφ + cφ² > 0 on [−1, 1].  Vacuum masses: m(−1) = 2h(−1) = m_L, m(+1) = 2h(1) = m_H, m(0) = h(0) = a = m_M.
DNUM masses m_L = 1.31717633936, m_H = 1.50500713986 (η = 0.3); m_M = 2.5 ⇒ a = 2.5, b = (m_H − m_L)/4, c = (m_L + m_H)/4 − a.
The L→H wall is composite: sub-wall L|M (φ' = −W') at x = −w/2 and M|H (φ' = +W') at x = +w/2, plateau of the middle vacuum,
inter-wall force O(e^{−m_M w}) (quasi-static). For m_H < ω < m_M heavy-side waves are evanescent on the plateau ⇒ R → 1.
 E275a linear scattering R(ω) (ODE integration of −ψ'' + V''(K(x))ψ = ω²ψ, outgoing e^{ik_L x}... see code) on the static
       composite profile: some ω band with R > R* = (k_L − k_H)/(k_L + k_H).
 E275b nonlinear packets (A ∈ {0.05, 0.1, 0.2}, Gaussian w = 20) from the heavy side: arm ABOVE (R > R*) and arm BELOW (R < R*),
       4 frequencies x 3 amplitudes each.  T iff ≥ 10/12 reversed (wall momentum toward light) above and ≥ 10/12 ordinary below.
 E275c REPORTED: zero-recoil frequencies (R = R*), resonant-transmission peaks.
RUN 1 (preserved: DATA/E275_reflective_walls_run1_INVALID_light_wall.json, DATA/E275_run1_INVALID.log) used field scale 1, giving a
composite wall of tension 0.95 — 20x lighter than the DNUM wall (σ = 18.85). Packets of energy 0.1–9 then kicked the sub-walls to
u ~ 0.1–0.8, they left the |x| < 40 momentum window, and the final-window momentum was not the transferred momentum: INVALID
(apparatus), not a physics result. RUN 2 (this version, change made after run 1 and recorded here): field scale VS = VEV = 4.472,
V(φ) = VS² ½ W'(φ/VS)², which leaves every mass (and R(ω)) unchanged and gives tension VS² x 0.948 = 18.95 ≈ DNUM 18.85.
Arms, amplitudes and criteria unchanged.
Output: DATA/E275_reflective_walls.json
"""
import json, os, math, sys, time
import numpy as np
from multiprocessing import Pool
from scipy.integrate import solve_ivp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
mL, mH, mM = 1.31717633936, 1.50500713986, 2.5
A_, B_, C_ = mM, (mH - mL) / 4, (mL + mH) / 4 - mM
DX, DT, LH, WPL = 0.1, 0.025, 700.0, 12.0


def h(p): return A_ + B_ * p + C_ * p * p
def hp(p): return B_ + 2 * C_ * p
def Wp(p): return p * (1 - p * p) * h(p)
def Wpp(p): return (1 - 3 * p * p) * h(p) + p * (1 - p * p) * hp(p)
def Wppp(p): return -6 * p * h(p) + 2 * (1 - 3 * p * p) * hp(p) + p * (1 - p * p) * 2 * C_
VS = 4.47213595499958                      # = DNUM VEV (E188); field scale


def V(s): p = s / VS; return VS * VS * 0.5 * Wp(p)**2
def dV(s): p = s / VS; return VS * Wp(p) * Wpp(p)
def d2V_unit(p): return Wpp(p)**2 + Wp(p) * Wppp(p)        # V'' as a function of the unit field ψ = φ/VS (scale independent)


def subwall(sign):
    """profile x(φ) for φ in (−1,0) (sign=−1, φ' = −W') or (0,1) (sign=+1, φ' = +W'), centred at φ = ∓1/2"""
    if sign < 0: ph = np.linspace(-1 + 1e-12, -1e-12, 400001); dxdp = 1 / (-Wp(ph))
    else: ph = np.linspace(1e-12, 1 - 1e-12, 400001); dxdp = 1 / Wp(ph)
    xs = np.concatenate([[0], np.cumsum(0.5 * (dxdp[1:] + dxdp[:-1]) * np.diff(ph))]); xs -= np.interp(sign * 0.5, ph, xs)
    return xs, ph


XS1, PH1 = subwall(-1); XS2, PH2 = subwall(+1)


def profile_unit(x, w=WPL):
    p1 = np.interp(x + w / 2, XS1, PH1, left=-1.0, right=0.0); p2 = np.interp(x - w / 2, XS2, PH2, left=0.0, right=1.0)
    return p1 + p2


def profile(x, w=WPL): return VS * profile_unit(x, w)


def reflection(om, w=WPL, Lx=60.0):
    """heavy-side incidence: solution ~ t e^{−i k_L x} for x → −∞ (transmitted to the light side), integrate to x = +Lx and decompose
    into incident e^{−i k_H x} + reflected e^{+i k_H x}; flux R = |r/i|²."""
    kL, kH = math.sqrt(om * om - mL * mL), math.sqrt(om * om - mH * mH)
    U = lambda x: d2V_unit(profile_unit(np.array([x]), w)[0])
    def rhs(x, y): return [y[1], (U(x) - om * om) * y[0]]
    x0 = -Lx; y0 = [np.exp(-1j * kL * x0), -1j * kL * np.exp(-1j * kL * x0)]
    sol = solve_ivp(lambda x, y: rhs(x, y), (x0, Lx), np.array(y0, complex), rtol=1e-10, atol=1e-12, max_step=0.05)
    psi, dpsi = sol.y[0, -1], sol.y[1, -1]
    # psi = I e^{-ikH x} + Rr e^{ikH x}
    I = 0.5 * (psi - dpsi / (1j * kH)) * np.exp(1j * kH * Lx); Rr = 0.5 * (psi + dpsi / (1j * kH)) * np.exp(-1j * kH * Lx)
    R = abs(Rr / I)**2; T = (kL / kH) * abs(1 / I)**2
    return float(R), float(T), (kL - kH) / (kL + kH)


def lap(s):
    out = np.empty_like(s); out[1:-1] = (s[2:] - 2 * s[1:-1] + s[:-2]) / (DX * DX); out[0] = out[1]; out[-1] = out[-2]; return out


def packet(args):
    om, A, w = args
    x = np.arange(-LH, LH + DX / 2, DX); damp = np.where(np.abs(x) > 600, 0.05 * ((np.abs(x) - 600) / 100)**2, 0.0)
    kH = math.sqrt(om * om - mH * mH); vg = kH / om; x0 = 150.0; wenv = 20.0
    env = A * np.exp(-(x - x0)**2 / (2 * wenv * wenv)); xi = kH * (x - x0)
    s = profile(x, w) + env * np.cos(xi); v = -om * env * np.sin(xi)      # moving toward −x: cos(kx + ωt) → v = −ω sin
    reg = np.abs(x) < 40
    P0 = float(-np.sum(v[reg] * np.gradient(s, DX)[reg]) * DX)
    tmax = min((150 - 40 + 4 * wenv) / vg + 200.0, 1400.0); t = 0.0; a = lap(s) - dV(s)
    def walls(s):
        h_ = 0.5 * VS; i = np.nonzero((s[1:] - h_) * (s[:-1] - h_) < 0)[0]; j = np.nonzero((s[1:] + h_) * (s[:-1] + h_) < 0)[0]
        xr = x[i] - (s[i] - h_) * DX / (s[i + 1] - s[i]); xl = x[j] - (s[j] + h_) * DX / (s[j + 1] - s[j])
        xr = xr[np.abs(xr) < 100]; xl = xl[np.abs(xl) < 100]
        return (float(xl.mean()) if xl.size else np.nan, float(xr.mean()) if xr.size else np.nan)
    w0 = walls(s)
    while t < tmax:
        v += 0.5 * DT * a; s += DT * v; t += DT; a = lap(s) - dV(s); v += 0.5 * DT * a; v *= (1 - damp * DT)
    P1 = float(-np.sum(v[reg] * np.gradient(s, DX)[reg]) * DX); w1 = walls(s)
    sx0 = np.gradient(profile(x, w) + env * np.cos(xi), DX)
    Ein = float(np.sum((0.5 * (om * env * np.sin(xi))**2 + 0.5 * sx0**2 + V(profile(x, w) + env * np.cos(xi)))[x > 60]) * DX)
    R, T, Rs = reflection(om, w)
    return dict(omega=om, A=A, w=w, R_lin=R, T_lin=T, R_star=Rs, dP_wall=P1 - P0, E_in=Ein,
                pred_dP_over_E=((1 - R) * math.sqrt(om * om - mL * mL) - (1 + R) * kH) / om,
                sub_L_shift=w1[0] - w0[0], sub_H_shift=w1[1] - w0[1], reversed=bool(P1 - P0 < 0), tmax=tmax)


if __name__ == "__main__":
    t0 = time.time(); out = dict(experiment="E275", potential=dict(a=A_, b=B_, c=C_, mL=mL, mH=mH, mM=mM, plateau=WPL))
    out["mass_check"] = dict(mL=float(math.sqrt(d2V_unit(-1.0))), mH=float(math.sqrt(d2V_unit(1.0))), mM=float(math.sqrt(d2V_unit(0.0))), tension=float(np.sum(np.gradient(profile(np.arange(-60, 60, 0.01)), 0.01)**2) * 0.01),
                             h_min_on_interval=float(min(h(p) for p in np.linspace(-1, 1, 2001))))
    oms = np.round(np.concatenate([np.linspace(mH + 0.02, 3.6, 80)]), 4)
    scan = []
    for om in oms:
        R, T, Rs = reflection(float(om)); scan.append(dict(omega=float(om), R=R, T=T, R_star=Rs, unitarity=R + T))
    out["scan"] = scan
    above = [r for r in scan if r["R"] > r["R_star"]]; below = [r for r in scan if r["R"] < r["R_star"]]
    out["E275a"] = bool(len(above) > 0)
    out["max_unitarity_err"] = float(max(abs(r["unitarity"] - 1) for r in scan))
    zr = []
    for i in range(len(scan) - 1):
        d0, d1 = scan[i]["R"] - scan[i]["R_star"], scan[i + 1]["R"] - scan[i + 1]["R_star"]
        if d0 * d1 < 0: zr.append(float(scan[i]["omega"] + (scan[i + 1]["omega"] - scan[i]["omega"]) * d0 / (d0 - d1)))
    out["zero_recoil_omegas"] = zr
    peaks = [scan[i]["omega"] for i in range(1, len(scan) - 1) if scan[i]["T"] > scan[i - 1]["T"] and scan[i]["T"] > scan[i + 1]["T"]]
    out["transmission_peaks"] = peaks
    print("mass", out["mass_check"], "unit", out["max_unitarity_err"], "zero-recoil", zr, "peaks", peaks, flush=True)
    for r in scan[::8]: print(r, flush=True)
    # choose arms: 4 ω with largest margin in each class (spread over the class)
    def pick(lst, key):
        lst = sorted(lst, key=lambda r: r["omega"]); idx = np.linspace(0, len(lst) - 1, 4).round().astype(int); return [lst[i]["omega"] for i in idx]
    om_above = pick([r for r in above if r["R"] - r["R_star"] > 0.05], None); om_below = pick([r for r in below if r["R"] < 0.5 * r["R_star"]], None)   # margin set after the scan (R* < 0.02 there); recorded
    out["arms"] = dict(above=om_above, below=om_below); print("arms", out["arms"], flush=True)
    jobs = [(om, A, WPL) for om in om_above + om_below for A in (0.05, 0.1, 0.2)]
    with Pool(int(os.environ.get("NPROC", "2"))) as p:
        runs = p.map(packet, jobs, chunksize=1)
    for r in runs: print({k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items()}, flush=True)
    ra = [r for r in runs if r["omega"] in om_above]; rb = [r for r in runs if r["omega"] in om_below]
    out["runs"] = runs; out["n_reversed_above"] = sum(r["reversed"] for r in ra); out["n_ordinary_below"] = sum(not r["reversed"] for r in rb)
    out["E275b"] = bool(out["n_reversed_above"] >= 10 and out["n_ordinary_below"] >= 10)
    out["wall_s"] = time.time() - t0
    print(out["E275a"], out["E275b"], out["n_reversed_above"], out["n_ordinary_below"], flush=True)
    json.dump(out, open(os.path.join(ROOT, "DATA", "E275_reflective_walls.json"), "w"), indent=1)
