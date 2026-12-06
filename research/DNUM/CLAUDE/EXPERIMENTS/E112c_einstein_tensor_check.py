"""
CLAUDE-DNUM E112c — third, formalism-independent check of an E104 candidate: rebuild the METRIC
  ds^2 = -N(r)^2 dt^2 + dr^2/(1 - 2m(r)/r) + r^2 dOmega^2
from the candidate's solved profiles (m, N), then recover the matter content from the Einstein tensor by finite differences
(NOT from the TOV variables used by E104/E112b), and the shell surface stresses from the jump of the extrinsic curvature of
r = R computed directly from the metric functions on each side:
  G^t_t = -2 m'/r^2                                                   = -8 pi rho
  G^r_r = -2 m/r^3 + 2 (1 - 2m/r) Phi'/r                              =  8 pi p_r          (Phi = ln N)
  G^th_th = (1-2m/r)[Phi'' + Phi'^2 + Phi'/r] - (m' r - m)/r^2 (Phi' + 1/r) / r ... (full form below)   = 8 pi p_t
  shell: 4 pi sigma = -[sqrt(1-2m/r)]/R,   8 pi P = [sqrt(1-2m/r) (Phi' + 1/R)].
Checks: model rho, p_r, p_t (u, z, v) agree with the Einstein-tensor values; DEC on the Einstein-tensor values; shells' DEC;
proper mass and redshift recomputed from the metric. Output: DATA/E112c_einstein_tensor_check.json
"""
import json, os, sys, platform
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
K = 6
K0 = 4 / (5 * np.log(5))


def profiles(p, family):
    x1, zf, S = p[0], p[1], p[2]
    lw, th, t_out = np.array(p[3:3 + K]), np.array(p[3 + K:3 + 2 * K]), p[3 + 2 * K]
    q1 = np.sqrt(1 - x1)
    zlo, zhi = (3 * q1 + 1) * (q1 - 1), 6 * q1 - 5 * q1**2 - 1
    if family == "pressure": zlo = max(zlo, 0.0)
    z1 = zlo + zf * (zhi - zlo)
    ss = np.linspace(0, S, K); Wf = CubicSpline(ss, lw); Vf = CubicSpline(ss, th)
    assert family in ("free", "pressure")

    def mats(s, z):
        u = abs(z) + np.exp(np.clip(Wf(s), -30, 5)); v = u * np.tanh(Vf(s))
        if family == "pressure" and z < 0: v = max(v, 0.0)
        return u, v

    def rhs(s, y):
        x, z, lnN = y; u, v = mats(s, z); one = 1 - x
        return [u - x, 2 * v - (u + z) * (x + z) / (2 * one), (x + z) / (2 * one)]
    sol = solve_ivp(rhs, (0, S), [x1, z1, 0.0], method="DOP853", rtol=1e-13, atol=1e-15, dense_output=True)
    return sol, mats, S, t_out, x1, z1


def check(p, family="free", x_plus=None):
    sol, mats, S, t_out, x1, z1 = profiles(p, family)
    R2 = np.exp(S)
    # metric functions on the envelope, as functions of r: m(r) = x r / 2, Phi(r) = lnN (cavity value 0 at r = 1)
    r = np.exp(np.linspace(0, S, 20001))[1:-1]
    h = 1e-5
    def mfun(rr): return sol.sol(np.log(rr))[0] * rr / 2
    def Phi(rr): return sol.sol(np.log(rr))[2]
    m = mfun(r); dm = (mfun(r + h) - mfun(r - h)) / (2 * h)
    dP = (Phi(r + h) - Phi(r - h)) / (2 * h); d2P = (Phi(r + h) - 2 * Phi(r) + Phi(r - h)) / h**2
    f = 1 - 2 * m / r; df = -2 * dm / r + 2 * m / r**2
    rho = 2 * dm / r**2 / (8 * np.pi)
    pr = (-2 * m / r**3 + 2 * f * dP / r) / (8 * np.pi)
    pt = (f * (d2P + dP**2 + dP / r) + df / 2 * (dP + 1 / r)) / (8 * np.pi)     # G^th_th for this metric
    # model values
    s = np.log(r); X, Z, _ = sol.sol(s)
    U, V = np.array([mats(si, zi) for si, zi in zip(s, Z)]).T
    model = dict(rho=U / (8 * np.pi * r**2), pr=Z / (8 * np.pi * r**2), pt=V / (8 * np.pi * r**2))
    scale = np.max(np.abs(model["rho"]))
    agree = {k: float(np.max(np.abs(g - model[k])) / scale) for k, g in (("rho", rho), ("pr", pr), ("pt", pt))}
    dec_env = dict(min_rho=float(rho.min()), min_rho_minus_abs_pr=float((rho - np.abs(pr)).min() / scale),
                   min_rho_minus_abs_pt=float((rho - np.abs(pt)).min() / scale))
    # shells from extrinsic-curvature jumps, metric side by side
    # inner shell r = 1: inside flat (sqrt f = 1, Phi' = 0); outside envelope values at s = 0+
    def dPhi_env(rr, side):
        e = 1e-6 * rr; return (Phi(rr + e) - Phi(rr)) / e if side > 0 else (Phi(rr) - Phi(rr - e)) / e
    q1 = np.sqrt(1 - x1)
    sig1 = -(q1 - 1.0) / (4 * np.pi * 1.0)
    P1 = (q1 * (dPhi_env(1.0, +1) + 1) - 1.0 * (0 + 1)) / (8 * np.pi)
    xe = sol.y[0, -1]; qe = np.sqrt(1 - xe)
    ze = sol.y[1, -1]
    qs = np.linspace(qe, 1e-4, 4000)
    Pq = (1 + qs**2) / (2 * qs) - (1 + qe**2 + ze) / (2 * qe); sg = 2 * (qe - qs)
    idx = np.flatnonzero(np.abs(Pq) <= sg + 1e-13); qp = qs[idx[min(int(t_out * len(idx)), len(idx) - 1)]]
    if x_plus is not None: qp = np.sqrt(1 - x_plus)                                 # claimed q+ (see E112b amendment)
    mplus = (1 - qp**2) * R2 / 2
    dPhi_vac = mplus / (R2 * (R2 - 2 * mplus))                                       # outside: N = c sqrt(1 - 2M/r)
    sig2 = -(qp - qe) / (4 * np.pi * R2)
    P2 = (qp * (dPhi_vac + 1 / R2) - qe * (dPhi_env(R2, -1) + 1 / R2)) / (8 * np.pi)
    shells = dict(inner=dict(sigma=float(sig1), P=float(P1), dec_margin_rel=float((sig1 - abs(P1)) / sig1)),
                  outer=dict(sigma=float(sig2), P=float(P2), dec_margin_rel=float((sig2 - abs(P2)) / sig2)))
    # proper mass and redshift from the metric
    rr = np.exp(np.linspace(0, S, 200001)); rh = 2 * mfun(rr) / rr
    mp_env = np.trapezoid(4 * np.pi * rr**2 * (2 * np.gradient(mfun(rr), rr) / rr**2 / (8 * np.pi)) / np.sqrt(1 - rh), rr)
    Mp = 4 * np.pi * 1.0**2 * sig1 + mp_env + 4 * np.pi * R2**2 * sig2
    lnD = Phi(R2 * (1 - 1e-12)) - np.log(qp)                                     # N_inf / N_cavity
    return dict(agreement_rel=agree, dec_envelope=dec_env, shells=shells, Mp=float(Mp), lnD=float(lnD),
                kappa=float(Mp / lnD), kappa_minus_kappa0=float(Mp / lnD - K0), D=float(np.exp(lnD)))


if __name__ == "__main__":
    rows = []
    for l in open(os.path.join(ROOT, "DATA", "E104_partial_run3.jsonl")):
        c = json.loads(l)
        if c["family"] in ("free", "pressure") and c["kappa_fine"] < K0 - 1e-6:
            r = dict(seed=c["seed"], family=c["family"], kappa_E104=c["kappa_fine"], params=c["params"],
                     **check(c["params"], c["family"], c["detail"]["x_plus"]))
            rows.append(r); print(json.dumps(r, indent=1, default=float))
    # strict-interior certificate: seed-3 configuration backed off every saturation (zf <= 0.999, tanh knots <= 3.5,
    # t_out <= 0.99), so all DEC margins are >= ~5e-4 and the claim does not rest on round-off at saturated constraints.
    base = [r for r in rows if r["seed"] == 3 and r["family"] == "free"][0]["params"]
    cert = list(base); cert[1] = min(cert[1], 0.999); cert[3 + K:3 + 2 * K] = [min(t, 3.5) for t in cert[3 + K:3 + 2 * K]]
    cert[-1] = min(cert[-1], 0.99)
    rc = dict(seed="3-certificate (backed off)", family="free", params=cert, **check(cert))
    rows.append(rc); print(json.dumps({k: v for k, v in rc.items() if k != "params"}, indent=1, default=float))
    json.dump(dict(experiment="E112c", python=platform.python_version(), kappa0=K0, rows=rows),
              open(os.path.join(ROOT, "DATA", "E112c_einstein_tensor_check.json"), "w"), indent=1, default=float)
