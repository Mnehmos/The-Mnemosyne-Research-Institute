"""
CLAUDE-DNUM E309 — compact-object energy-extraction engines: accretion (ISCO), Kerr rotational energy, Penrose split, Geroch lowering.
Registered in CLAUDE/VALIDATION/CP41_preregistration.md (commit 7612cb2); constraints C5. Exact Kerr geodesics (test particles), G = c = M = 1.
E309a ISCO specific energy from the geodesic radial function R(r) (R = R' = 0 solved numerically, then E minimised over r) vs the
       Bardeen–Press–Teukolsky closed form, |Δ| < 1e-8.  E309b η = 1 − E_ISCO from 0.0572 to 0.423 (a → 1).
E309c 1 − M_irr/M at a = 1 equals 1 − 1/√2.  E309d Penrose split max gain (√2 − 1)/2 ± 0.003 at a = 1 − 1e-6.  E309e Geroch lowering.
Output: DATA/E309_compact_extraction.json
"""
import json, os, math, time
import numpy as np
import mpmath as mp
from scipy.optimize import minimize_scalar, brentq
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
mp.mp.dps = 40


def Rfun(r, E, L, a, mu2=1):
    D = r * r - 2 * r + a * a
    return (E * (r * r + a * a) - a * L)**2 - D * (mu2 * r * r + (L - a * E)**2)


def circ_EL(r, a):
    """prograde circular equatorial timelike orbit: solve R = 0, dR/dr = 0 for (E, L) with mpmath (no closed form used)."""
    r = mp.mpf(r); a = mp.mpf(a)
    f = lambda E, L: [Rfun(r, E, L, a), mp.diff(lambda rr: Rfun(rr, E, L, a), r)]
    # initial guess from Schwarzschild values
    E0 = (1 - 2 / r) / mp.sqrt(1 - 3 / r) if r > 3 else mp.mpf("0.95"); L0 = mp.sqrt(r) / mp.sqrt(1 - 3 / r) if r > 3 else 2 * mp.sqrt(r)
    sol = mp.findroot(f, (E0, L0))
    return float(sol[0]), float(sol[1])


def bpt(a):
    Z1 = 1 + (1 - a * a)**(1 / 3) * ((1 + a)**(1 / 3) + (1 - a)**(1 / 3)); Z2 = math.sqrt(3 * a * a + Z1 * Z1)
    r = 3 + Z2 - math.sqrt((3 - Z1) * (3 + Z1 + 2 * Z2))
    E = (r**1.5 - 2 * r**0.5 + a) / (r**0.75 * math.sqrt(r**1.5 - 3 * r**0.5 + 2 * a))
    return r, E


def isco_numeric(a):
    r_b, _ = bpt(a); lo = max(1 + math.sqrt(1 - a * a) + 1e-6, r_b * 0.7); hi = r_b * 1.6 + 1
    # E(r) along the circular-orbit family; ISCO = its minimum. Continuation in r for root robustness.
    def E_of_r(r):
        rr = mp.mpf(r); a_ = mp.mpf(a)
        Ec = (rr**1.5 - 2 * rr**0.5 + a_) / (rr**0.75 * mp.sqrt(rr**1.5 - 3 * rr**0.5 + 2 * a_))   # starting guess only
        Lc = (rr * rr - 2 * a_ * rr**0.5 + a_ * a_) / (rr**0.75 * mp.sqrt(rr**1.5 - 3 * rr**0.5 + 2 * a_))
        f = lambda E, L: [Rfun(rr, E, L, a_), mp.diff(lambda q: Rfun(q, E, L, a_), rr)]
        s = mp.findroot(f, (Ec * (1 + mp.mpf("1e-6")), Lc * (1 - mp.mpf("1e-6"))))
        assert abs(f(s[0], s[1])[0]) < mp.mpf("1e-25")
        return float(s[0])
    res = minimize_scalar(E_of_r, bounds=(lo, hi), method="bounded", options=dict(xatol=1e-12))
    return res.x, res.fun


def penrose_max(a, r, escape=True):
    """parent: massive particle from rest at infinity (E0 = 1), angular momentum L0, splits at radius r into two photons.
    Conservation: E0 = E1 + E2, L0 = L1 + L2, p^r_0 = p^r_1 + p^r_2 (p^r ∝ ±√R/r² in Boyer–Lindquist, common factor).
    Photon 1 (captured) chosen; photon 2 fixed by conservation; require photon 2 null with consistent radial momentum and both
    future directed (P = E(r²+a²) − aL ≥ 0). Maximise E2 over (L0, E1, b1 = L1/E1, signs)."""
    best = (0.0, None)
    D = r * r - 2 * r + a * a
    def gain(L0, E1, b1, s0, s1):
        R0 = Rfun(r, 1.0, L0, a)
        if R0 < 0: return None
        L1 = b1 * E1; R1 = Rfun(r, E1, L1, a, mu2=0)
        if R1 < 0: return None
        E2 = 1 - E1; L2 = L0 - L1
        pr2 = s0 * math.sqrt(R0) - s1 * math.sqrt(R1)
        null2 = Rfun(r, E2, L2, a, mu2=0) - pr2 * pr2
        P1 = E1 * (r * r + a * a) - a * L1; P2 = E2 * (r * r + a * a) - a * L2
        if P1 < 0 or P2 < 0: return None
        if escape and abs(null2) < 1e-8:
            # photon 2 must reach infinity: outgoing (p^r > 0) and no radial turning point outside r (R2 > 0 on (r, ∞))
            if pr2 <= 0: return None
            rr = r * np.exp(np.linspace(1e-6, math.log(1e4 / r), 4000))
            if np.min(Rfun(rr, E2, L2, a, mu2=0)) <= 0: return None
        return E2, null2
    # parametrise: for given (L0, E1, s0, s1) solve null2(b1) = 0 by bracketing over b1; coarse grid then two refinements
    def scan(L0s, E1s, signs, best):
        for (s0, s1) in signs:
            for L0 in L0s:
                for E1 in E1s:
                    bs = np.linspace(-12, 12, 121); vals = []
                    for b in bs:
                        g = gain(L0, E1, b, s0, s1); vals.append(np.nan if g is None else g[1])
                    vals = np.array(vals)
                    for i in range(len(bs) - 1):
                        if np.isfinite(vals[i]) and np.isfinite(vals[i + 1]) and vals[i] * vals[i + 1] < 0:
                            try:
                                b = brentq(lambda q: gain(L0, E1, q, s0, s1)[1], bs[i], bs[i + 1], xtol=1e-13)
                            except Exception:
                                continue
                            g = gain(L0, E1, b, s0, s1)
                            if g is not None and abs(g[1]) < 1e-8 and g[0] - 1 > best[0]:
                                best = (g[0] - 1, dict(L0=float(L0), E1=float(E1), b1=float(b), s0=s0, s1=s1))
        return best
    signs = [(s0, s1) for s0 in (+1, -1) for s1 in (+1, -1)]
    best = scan(np.linspace(-1, 6, 36), np.linspace(-1.5, -0.01, 36), signs, best)
    for h in (0.2, 0.02, 0.002):
        if best[1] is None: break
        L0c, E1c = best[1]["L0"], best[1]["E1"]; sg = [(best[1]["s0"], best[1]["s1"])]
        best = scan(np.linspace(L0c - h, L0c + h, 21), np.minimum(np.linspace(E1c - h, E1c + h, 21), -1e-6), sg, best)
    return best


if __name__ == "__main__":
    t0 = time.time(); out = dict(experiment="E309", units="G = c = M = 1")
    rows = []
    for a in (0.0, 0.5, 0.9, 0.99, 0.998):
        rn, En = isco_numeric(a); rb, Eb = bpt(a); rows.append(dict(a=a, r_num=rn, E_num=En, r_bpt=rb, E_bpt=Eb, dE=abs(En - Eb), eta=1 - En))
        print("isco", rows[-1], flush=True)
    out["E309a_rows"] = rows; out["E309a"] = bool(max(r["dE"] for r in rows) < 1e-8)
    eta_lim = [dict(a=1 - 10.0**-k, eta=1 - bpt(1 - 10.0**-k)[1]) for k in (2, 4, 6, 8, 10)]
    out["eta_approach"] = eta_lim; out["eta_a0"] = rows[0]["eta"]
    out["E309b"] = bool(abs(rows[0]["eta"] - (1 - math.sqrt(8 / 9))) < 1e-8 and abs(eta_lim[-1]["eta"] - (1 - 1 / math.sqrt(3))) < 2e-3)
    Mirr = lambda a: math.sqrt((1 + math.sqrt(1 - a * a)) / 2)
    out["rot_fraction"] = [dict(a=a, frac=1 - Mirr(a)) for a in (0.5, 0.9, 0.998, 1.0)]
    out["E309c"] = bool(abs((1 - Mirr(1.0)) - (1 - 1 / math.sqrt(2))) < 1e-12)
    # Penrose
    a = 1 - 1e-6; rp = 1 + math.sqrt(1 - a * a); pen = []
    for r in (rp * 1.0005, rp * 1.002, rp * 1.01, 1.1, 1.5, 1.9):
        g, arg = penrose_max(a, r); pen.append(dict(r=r, max_gain=g, arg=arg)); print("penrose", r, g, arg, flush=True)
    out["E309d_rows"] = pen; out["E309d_max"] = max(p["max_gain"] for p in pen)
    out["E309d"] = bool(abs(out["E309d_max"] - (math.sqrt(2) - 1) / 2) < 3e-3)
    # Geroch lowering (Schwarzschild, M = 1): work fraction delivered at infinity when energy E (local) is lowered to r and dropped
    ger = []
    for ell in (10.0, 1.0, 0.1, 0.01, 1e-3):
        # proper radial distance ℓ above r_h = 2: ℓ = ∫_2^r dr/√(1−2/r); invert numerically
        f = lambda r: (math.sqrt(r * (r - 2)) + 2 * math.log((math.sqrt(r) + math.sqrt(r - 2)) / math.sqrt(2))) - ell
        r = brentq(f, 2 + 1e-14, 100); ger.append(dict(proper_distance=ell, r=r, work_fraction=1 - math.sqrt(1 - 2 / r)))
    out["E309e_geroch"] = ger
    # accounting (SI) for a 4.5e22 kg hole (E300: coldest viable vs CMB) and a 10 M_sun hole
    Gsi, csi, Ms = 6.6743e-11, 299792458.0, 1.98847e30
    acc = {}
    for name, M in (("M_min_cold_4.5e22kg", 4.5e22), ("10_Msun", 10 * Ms)):
        Erot_max = (1 - 1 / math.sqrt(2)) * M * csi**2
        acc[name] = dict(M_kg=M, r_s_m=2 * Gsi * M / csi**2, E_rot_max_J=Erot_max, feed_kg_per_s_per_TW_a0=1e12 / (rows[0]["eta"] * csi**2),
                         feed_kg_per_s_per_TW_a0998=1e12 / (rows[-1]["eta"] * csi**2), spin_down_time_at_1TW_s=Erot_max / 1e12)
    out["E309f_accounting"] = acc
    out["H41_5"] = bool(out["E309a"] and out["E309b"] and out["E309c"] and out["E309d"])
    out["wall_s"] = time.time() - t0
    json.dump(out, open(os.path.join(ROOT, "DATA", "E309_compact_extraction.json"), "w"), indent=1, default=str)
    print(json.dumps({k: v for k, v in out.items() if not isinstance(v, (dict, list))}, indent=1))
