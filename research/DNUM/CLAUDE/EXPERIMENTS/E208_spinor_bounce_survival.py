"""
CLAUDE-DNUM E208 — explicit time-dependent perturbations of the 1+1 spinor proxy through one bounce (VO16 E208).

E197 estimated ln A = max_q ∫ Gamma(k(t), x(t)) dt (adiabatic/WKB, instantaneous eigenvalues). Here the full linear
(Bogoliubov) system dv/dt = -i A(k(t), x(t)) v (4 complex components, the matrix of E197.growth) is integrated through the
bounce with the background in time:
    dx/dt = -3 x H,  dH/dt = -(3 gamma/2) x (1 - x)   (from H^2 = gamma (x - x^2/2), m = 1),
starting contracting (H < 0) at x0 = 1e-3 and ending when x returns to x0 (H > 0); k(t) = q (x/x0)^{1/3}. The amplification is
the largest singular value sigma_max of the 4x4 propagator (worst-case initial perturbation; includes non-normal transient growth).
Perturbations are measured relative to the homogeneous amplitude (the 3+1 dilution a^{-3/2} cancels in the ratio).
PROXY LIMITS (unchanged from E197): 1+1 rates in 3+1 FLRW; Fermi pressure and Jeans growth omitted; chiral channel is the 1+1
analogue of the axial term. QGC microscopic fermion correlations: unavailable (MISSING_SOURCES 74).
PRE-REGISTERED:
 E208a  |ln sigma_max - lnA_WKB| <= max(1.0, 0.25 lnA_WKB) for both channels at gamma in {8/9, 16/3}, at the E197 q_at_max and
        maximised over a q grid around it.
 E208b  integration converged: halving rtol/atol changes ln sigma_max by < 1e-5.
 E208c  REPORTED: survival threshold delta0_crit = delta_sat/sigma_max with delta_sat = 0.73 (E197e nonlinear saturation rms of
        delta s/s0), against a shot-noise seed delta0 ~ N_c^{-1/2}, N_c = particles per Compton volume at the bounce
        = 3 gamma x_b m_P^2/(8 pi m^2) (3+1 reading g = 8 pi G/(3 gamma)), for m = neutron mass. A candidate 'survives one bounce
        in the proxy' iff delta0 < delta0_crit. This is NOT a stability claim.
 E208d  REPORTED: anisotropy admissibility s < gamma/2 (E197f): the initial shear-to-spin ratio is conserved (both ∝ a^-6), so
        survival is a condition on initial data, not a dynamical outcome.
Output: DATA/E208_spinor_bounce_survival.json
"""
import json, os, math, sys
import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, os.path.dirname(__file__))
from E197_spinor_amplification import s1, s2, s3

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
e197 = json.load(open(os.path.join(ROOT, "DATA", "E197_spinor_amplification.json")))


def Amat(x, k, channel, m=1.0, g=1.0):
    a = math.sqrt(max(x, 1e-300) * m / abs(g)); p0 = np.array([a, 0.0], complex)
    sig0 = float(np.real(p0.conj() @ s3 @ p0)); om0 = float(np.real(-(p0.conj() @ s2 @ p0)))
    w = m - g * sig0
    ch = 1.0 if channel == "chiral" else 0.0
    J1 = -g * sig0 * s3 - g * np.outer(s3 @ p0, p0.conj() @ s3) + ch * (g * om0 * s2 - g * np.outer(s2 @ p0, p0.conj() @ s2))
    J2 = -g * np.outer(s3 @ p0, (s3 @ p0)) + ch * (-g * np.outer(s2 @ p0, (s2 @ p0)))
    hk = s1 * k + s3 * m; hmk_c = (-s1 * k + s3 * m).conj()
    return np.block([[hk - w * np.eye(2) + J1, J2], [-J2.conj(), -(hmk_c - w * np.eye(2) + J1.conj())]])


def propagate(q, gam, channel, x0=1e-3, rtol=1e-9, atol=1e-11):
    """Integrate the eigen-sense evolution: growth rate = Im(eig A), so v' = -i A v grows as e^{Im(lambda) t} for eig
    lambda of A (A v = lambda v => v(t) = e^{-i lambda t} v, |v| ∝ e^{Im lambda t})."""
    def rhs(t, y):
        x, H = y[0], y[1]
        U = (y[2:34:2] + 1j * y[3:34:2]).reshape(4, 4)
        k = q * (max(x, 1e-300) / x0)**(1 / 3)
        dU = -1j * Amat(x, k, channel) @ U
        out = np.empty(34); out[0] = -3 * x * H; out[1] = -1.5 * gam * x * (1 - x)
        out[2:34:2] = dU.real.ravel(); out[3:34:2] = dU.imag.ravel()
        return out
    H0 = -math.sqrt(gam * (x0 - x0**2 / 2))
    y0 = np.zeros(34); y0[0] = x0; y0[1] = H0
    I = np.eye(4, dtype=complex).ravel(); y0[2:34:2] = I.real; y0[3:34:2] = I.imag
    ev = lambda t, y: y[0] - x0 * (1 - 1e-9) if y[1] > 0 else 1.0
    ev.terminal = True; ev.direction = -1
    sol = solve_ivp(rhs, (0, 1e7), y0, method="DOP853", rtol=rtol, atol=atol, events=ev, max_step=0.05)
    U = (sol.y[2:34:2, -1] + 1j * sol.y[3:34:2, -1]).reshape(4, 4)
    sv = np.linalg.svd(U, compute_uv=False)
    return dict(q=q, ln_sigma_max=float(np.log(sv[0])), t_end=float(sol.t[-1]), x_end=float(sol.y[0, -1]),
                x_max=float(sol.y[0].max()), nfev=int(sol.nfev))


if __name__ == "__main__":
    out = dict(experiment="E208")
    W = {(a["channel"], round(a["gamma"], 4)): a for a in e197["E197d_amplification"]}
    rows = []
    for ch in ("scalar", "chiral"):
        for gam in (8 / 9, 16 / 3):
            w = W[(ch, round(gam, 4))]
            best = None
            for f in (0.5, 0.75, 1.0, 1.33, 2.0):
                r = propagate(w["q_at_max"] * f, gam, ch)
                if best is None or r["ln_sigma_max"] > best["ln_sigma_max"]:
                    best = r
            chk = propagate(best["q"], gam, ch, rtol=1e-11, atol=1e-13)
            row = dict(channel=ch, gamma=gam, lnA_WKB=w["lnA_max"], q_WKB=w["q_at_max"], **best,
                       ln_sigma_tight=chk["ln_sigma_max"], A_WKB=math.exp(w["lnA_max"]), sigma_max=math.exp(best["ln_sigma_max"]))
            rows.append(row); print({k: (round(v, 5) if isinstance(v, float) else v) for k, v in row.items()}, flush=True)
    out["E208a_rows"] = rows
    # E208c survival thresholds
    mP_over_mn = 2.176434e-8 / 1.67492750e-27
    surv = []
    for r in rows:
        Nc = 3 * r["gamma"] * 2.0 * mP_over_mn**2 / (8 * math.pi)
        d0 = Nc**-0.5; crit = 0.73 / r["sigma_max"]
        surv.append(dict(channel=r["channel"], gamma=r["gamma"], sigma_max=r["sigma_max"], delta0_crit=crit, N_c=Nc,
                         shot_noise_delta0=d0, survives_in_proxy=bool(d0 < crit), margin_orders=math.log10(crit / d0)))
    out["E208c_survival"] = surv
    out["E208c_caveat"] = ("At EC bounce densities n ~ m m_P^2 the neutron Fermi momentum far exceeds m, so the dust (tied) energy form "
                           "used by the proxy does not hold for ordinary fermions (E197 caveat); 'survives in proxy' therefore "
                           "applies to the proxy only. Coherent (non-shot-noise) seeds of relative size >= delta0_crit "
                           "(e.g. 10 % with sigma_max ~ 15) reach the nonlinear regime.")
    out["E208d_anisotropy"] = [dict(gamma=g, s_max=g / 2) for g in (8 / 9, 16 / 3)]
    v = dict(E208a=bool(all(abs(r["ln_sigma_max"] - r["lnA_WKB"]) <= max(1.0, 0.25 * r["lnA_WKB"]) for r in rows)),
             E208b=bool(all(abs(r["ln_sigma_max"] - r["ln_sigma_tight"]) < 1e-5 for r in rows)),
             E208c_reported=True, E208d_reported=True)
    out["verdict"] = v; print(json.dumps(v)); print(surv)
    json.dump(out, open(os.path.join(ROOT, "DATA", "E208_spinor_bounce_survival.json"), "w"), indent=1, default=float)
