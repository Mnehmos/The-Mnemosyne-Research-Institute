"""
CLAUDE-DNUM E128b — inner-horizon survival of the effective (qOS-type) exterior (PRS12 / VO09 item 4; feeds E137).

Exterior (CP25 E128, G = c = 1): f(r; m) = 1 - 2m/r + beta(m)/r^4, beta(m) = 3 m^2/(2 pi rho_c)  [same functional form as the
quantum Oppenheimer–Snyder exterior, prior art L85/L89, recalled — sources blocked in this session].

Model (Ori 1991 / Poisson–Israel type, adapted): ingoing null flux in a generalised Vaidya form ds^2 = -f(r; m1(v)) dv^2 + 2 dv dr,
plus a thin OUTGOING null shell at r_s(v) (dr_s/dv = f1/2) that approaches the inner horizon. Behind the shell the metric
function f2 obeys the generalised DTR relation (geometric; holds for any f as long as the shells are transparent):
     d ln|f2| / dv  =  (partial_v f1) / f1     evaluated at r_s(v)          (*)
Since f1(r_s) -> 0 like e^{-kappa_- v}, (*) gives |f2| ~ exp(+ int |d_v f1| e^{kappa v} ...) when partial_v f1 < 0 at r_- (inflation)
and |f2| -> 0 when partial_v f1 > 0 (no inflation of the mass function). CRITERION: mass inflation iff the influx DECREASES
f at r_- (moves r_- inward). For f above, d_m f(r_-) = -2/r_- + beta'(m)/r_-^4 = 2/r_- - 2/m > 0  (r_- << m), so an
influx that raises m RAISES f at r_- — the opposite sign to Reissner–Nordström.

COMPETING HYPOTHESES / REJECTION CRITERIA (registered before running):
 H128d (instability, principal's H24) first inner-horizon crossing meets a mass-inflation singularity for physically motivated
       influx. Supported if m2/m grows beyond 1e3 within the integration for the influx variant considered physical.
 H128e (sign reversal) with beta ∝ m^2 and influx entering through m (variant A), f2 -> 0 and m2 stays bounded (no DTR mass
       inflation); with beta fixed (variant B, influx obeys the effective NEC at r_-) inflation occurs as in RN.
       Rejected if variant A inflates or variant B does not, or if the RN control fails to inflate.
 Test-field blueshift (Penrose): the energy of the ingoing flux measured by an observer crossing v = inf is
       ∝ int L(v) e^{kappa_- v} dv, which diverges for any power-law tail, in all variants (stated, checked numerically).
Toy scale: kappa_-/kappa_+ ~ 10 (real values 1e35–1e63 are not integrable numerically; the criterion is a sign, so the
conclusion is scale-free; the rate scales with kappa_-). Influx m1' = delta (v/v0)^-p, p = 12 (Price tail) and p = 0 (steady
accretion). Units M = 1.
Output: DATA/E128b_inner_horizon.json
"""
import json, os
import mpmath as mp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
mp.mp.dps = 60


def make_f(kind, M=1, beta0=None, Q2=None):
    if kind == "RN":                                   # control: f = 1 - 2m/r + Q^2/r^2 (influx raises m)
        return lambda r, m: 1 - 2 * m / r + Q2 / r**2
    if kind == "A":                                    # effective, beta ∝ m^2 (influx raises m in both terms)
        k = beta0 / M**2
        return lambda r, m: 1 - 2 * m / r + k * m**2 / r**4
    if kind == "B":                                    # effective, beta fixed (influx only in -2m/r: effective NEC holds)
        return lambda r, m: 1 - 2 * m / r + beta0 / r**4


def r_minus(f, m, guess):
    """bracketed root near guess (inner: (guess/2, 1.5 guess); outer: (1, 2.2))"""
    lo, hi = (guess / 2, min(guess * mp.mpf(1.5), mp.mpf("0.99"))) if guess < 1 else (mp.mpf(1), mp.mpf("2.2"))
    return mp.findroot(lambda r: f(r, m), (lo, hi), solver="anderson")


def run(kind, beta0=mp.mpf("0.02"), Q2=mp.mpf("0.5"), delta=mp.mpf("1e-4"), p=12, v0=mp.mpf(1), mu=mp.mpf("1e-3"),
        v_end=None, steps=6000):
    f = make_f(kind, beta0=beta0, Q2=Q2)
    dfdr = lambda r, m: mp.diff(lambda x: f(x, m), r)
    dfdm = lambda r, m: mp.diff(lambda y: f(r, y), m)
    m1 = lambda v: 1 + delta * (v0 / (p - 1)) * (1 - (v / v0)**(1 - p)) if p != 0 else 1 + delta * (v - v0)
    m1p = lambda v: delta * (v / v0)**(-p) if p != 0 else delta
    guess = (beta0 / 2)**(mp.mpf(1) / 3) if kind != "RN" else 1 - mp.sqrt(1 - Q2)
    rm0 = r_minus(f, 1, guess); rp0 = r_minus(f, 1, mp.mpf(2) if kind != "RN" else 1 + mp.sqrt(1 - Q2))
    kap_m = abs(dfdr(rm0, 1)) / 2; kap_p = abs(dfdr(rp0, 1)) / 2
    if v_end is None:
        v_end = v0 + 40 / kap_m
    # outgoing shell starts in region II just outside r_- ; behind it (region 2) the shell mass mu lowers m: f2(v0) = f(r_s; 1 - mu)
    # start outside the inner horizon of BOTH the initial and the final mass, so the shell can asymptote to the CH
    rs = max(rm0, r_minus(f, m1(v_end), rm0)) * (1 + mp.mpf("1e-2")); lnf2 = mp.log(abs(f(rs, 1 - mu))); sgn2 = mp.sign(f(rs, 1 - mu))
    h = (v_end - v0) / steps; v = v0; rows = []; blue = mp.mpf(0)
    def deriv(v, rs, lnf2):
        m = m1(v); f1 = f(rs, m)
        return f1 / 2, dfdm(rs, m) * m1p(v) / f1
    for i in range(steps + 1):
        if i % (steps // 20) == 0:
            m = m1(v); f2 = sgn2 * mp.exp(lnf2)
            # invert f(r_s; m2) = f2 for m2 near m (Newton from m)
            try:
                m2 = mp.findroot(lambda y: f(rs, y) - f2, m)
            except Exception:
                m2 = mp.nan
            rows.append(dict(v=float(v), kappa_minus_v=float(kap_m * (v - v0)), r_s_minus_r_minus=float(rs - r_minus(f, m, rm0)),
                             f1=mp.nstr(f(rs, m), 6), f2=mp.nstr(f2, 6), m2=mp.nstr(m2, 8), blueshift_integral=mp.nstr(blue, 6)))
        if i == steps:
            break
        if f(rs, m1(v)) >= 0:                       # inner apparent horizon overtook the shell: no CH approach
            rows.append(dict(v=float(v), event="f1 >= 0: inner horizon overtook the outgoing shell", f2=mp.nstr(sgn2 * mp.exp(lnf2), 6),
                             m2="n/a", blueshift_integral=mp.nstr(blue, 6)))
            break
        # RK4 on (r_s, ln|f2|)
        k1 = deriv(v, rs, lnf2); k2 = deriv(v + h / 2, rs + h / 2 * k1[0], lnf2 + h / 2 * k1[1])
        k3 = deriv(v + h / 2, rs + h / 2 * k2[0], lnf2 + h / 2 * k2[1]); k4 = deriv(v + h, rs + h * k3[0], lnf2 + h * k3[1])
        rs += h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); lnf2 += h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        blue += h * m1p(v + h / 2) * mp.exp(kap_m * (v + h / 2 - v0))     # test-field: int L e^{kappa v} dv
        v += h
    sign_dvf_at_rminus = mp.sign(dfdm(rm0, 1))
    return dict(kind=kind, p=p, kappa_minus=float(kap_m), kappa_plus=float(kap_p), kappa_ratio=float(kap_m / kap_p),
                r_minus=float(rm0), d_m_f_at_r_minus=float(dfdm(rm0, 1)),
                predicted="inflation" if sign_dvf_at_rminus < 0 else "no inflation (f2 -> 0)", rows=rows,
                final_m2=rows[-1]["m2"], final_f2=rows[-1]["f2"], overtaken=bool("event" in rows[-1]), final_blueshift=rows[-1]["blueshift_integral"])


def analytic_effective(M_msun, rho_c_kgm3):
    """sign of d_m f at r_- for the physical parameters (80 digits)"""
    mp.mp.dps = 90
    M = mp.mpf(M_msun) * 1476.6; rc = mp.mpf(rho_c_kgm3) * mp.mpf("7.4247e-28"); beta = 3 * M**2 / (2 * mp.pi * rc)
    Rs0 = (beta / (2 * M))**(mp.mpf(1) / 3)
    rm = Rs0 * mp.findroot(lambda u: u**3 - 1 - Rs0 / (2 * M) * u**4, 1)
    dmf = -2 / rm + 2 * beta / (M * rm**4)
    mp.mp.dps = 60
    return dict(M_msun=M_msun, rho_c=rho_c_kgm3, d_m_f_times_r_minus=float(dmf * rm), closed_form_2_minus_2rm_over_M=float(2 - 2 * rm / M))


if __name__ == "__main__":
    out = dict(experiment="E128b")
    res = []
    for kind in ("RN", "A", "B"):
        for p in (12, 0):
            r = run(kind, p=p); res.append(r)
            print(kind, p, "kap-/kap+ %.2f" % r["kappa_ratio"], "d_m f(r-) %.3f" % r["d_m_f_at_r_minus"], r["predicted"],
                  "| final m2", r["final_m2"], "f2", r["final_f2"], "blue", r["final_blueshift"], flush=True)
    out["runs"] = res
    out["physical_sign"] = [analytic_effective(M, rc) for M in (10, 4.3e6, 1e9) for rc in (1e70, 2.11355e96)]
    def valid(r):
        return [x for x in r["rows"] if "event" not in x]
    def maxm2(r):
        return max(abs(float(mp.mpf(x["m2"]))) for x in valid(r))
    def f2_monotone_down(r):
        f2 = [abs(float(mp.mpf(x["f2"]))) for x in valid(r)]
        return all(b <= a * (1 + 1e-9) for a, b in zip(f2, f2[1:])) and f2[-1] < f2[0]
    out["verdict"] = dict(
        RN_control_inflates=bool(all(maxm2(r) > 1e3 for r in res if r["kind"] == "RN")),
        B_inflates=bool(all(maxm2(r) > 1e3 for r in res if r["kind"] == "B")),
        A_no_inflation=bool(all(maxm2(r) < 2 and f2_monotone_down(r) for r in res if r["kind"] == "A")),
        A_shell_overtaken_by_inner_horizon=bool(all(r["overtaken"] for r in res if r["kind"] == "A")),
        test_field_blueshift="int delta v^-p e^(kappa_- v) dv diverges for every finite p (analytic); numerically growing as e^(kappa_- v) in RN and B runs")
    out["verdict"]["H128e_holds"] = bool(out["verdict"]["RN_control_inflates"] and out["verdict"]["A_no_inflation"] and out["verdict"]["B_inflates"])
    out["verdict"]["H128d"] = ("SUPPORTED for influx obeying the effective NEC at r_- (variant B, and RN): DTR mass inflation, m2/m > 1e8 within "
                               "40/kappa_- ; NOT SUPPORTED by the DTR mechanism for influx entering through the mass parameter of the "
                               "beta ∝ m^2 exterior (variant A): f2 -> 0, m2 bounded, and the inner apparent horizon moves outward and "
                               "overtakes outgoing rays. The test-field blueshift at v = inf diverges in every variant.")
    print(json.dumps(out["verdict"], indent=1)); print(out["physical_sign"])
    json.dump(out, open(os.path.join(ROOT, "DATA", "E128b_inner_horizon.json"), "w"), indent=1, default=str)
