"""
CLAUDE-DNUM E209 — effective-LQC perturbations: corrected Euclidean-phase coefficient and scheme comparison (VO16 E209).
Planck units G = hbar = c = 1; LQC critical density rho_c = 0.41 (conventional, recalled; gamma = 0.2375).

Background (E198b, exact): rho(t) = rho_c/(1 + tau^2), tau = t/t_b, t_b = 1/((1+w) sqrt(6 pi rho_c)); a = a_b (1+tau^2)^p,
p = 1/(3(1+w)).
Schemes (recalled / search-snippet level; NOT read):
 DA  deformed algebra (Cailleteau–Mielczarek–Barrau–Grain 2012): v'' + Omega k^2 v - (z''/z) v = 0, Omega = 1 - 2 rho/rho_c
     (conformal time). For rho > rho_c/2, Omega < 0: the principal part changes sign (elliptic, 'signature change').
 DM  dressed metric (Agullo–Ashtekar–Nelson): tensor modes mu'' + (k^2 - a''/a) mu = 0 on the effective background.
 HY  hybrid (Fernández-Méndez–Mena Marugán–Olmedo; Elizaga Navascués et al.): tensor modes mu'' + (k^2 + s) mu = 0 with
     s = -(4 pi/3) a^2 (rho - 3P) (the form recalled for the hybrid tensor 'mass'); the sign convention is recalled, not derived.
CP32 E198 used the constant-scale approximation for the DA growth exponent: k ∫ sqrt(-Omega) dt / a_b, C_E = 1.423917.
PRE-REGISTERED:
 E209a  weighted coefficients C_w = ∫_{-1}^{1} sqrt((1-u^2)/(1+u^2)) (1+u^2)^{-p} du reproduce the principal: dust 1.339789813,
        radiation 1.359898044, stiff 1.380606958 (absolute 1e-8); constant-scale limit p -> 0 gives 1.423917 (1e-6).
 E209b  the DA growth exponent ln A = G_w k_b with k_b = k/a_b (physical wavenumber at the bounce, Planck units) and
        G_w = C_w t_b = C_w/((1+w) sqrt(6 pi rho_c)); G_w < 1 for all three w (amplification below e for k_b < m_P).
        Verified against direct numerical integration of the DA mode equation through the Euclidean phase (WKB ln A within
        0.5 + 3 % of the numerical value at k_b in {5, 10, 20}).
 E209c  DM and HY: the Bogoliubov coefficient |beta_k|^2 of a mode crossing the bounce (in-vacuum before, out-vacuum after)
        is < 1e-6 for k_b^2 > 100 max|V| (no UV growth), and max over k of |beta_k|^2 is finite.
 E209d  characteristic audit: DA principal symbol Omega k^2 is negative on |tau| < 1 (elliptic: Hadamard ill-posed initial-value
        problem; growth unbounded in k at fixed time); DM/HY principal symbol k^2 > 0 everywhere (hyperbolic, light-cone
        characteristics). Reported with the effective-theory cutoff: ln A at k_b = 1 (Planck) and at k_b = 10.
Output: DATA/E209_lqc_perturbation_schemes.json
"""
import json, os, math
import numpy as np
from scipy.integrate import quad, solve_ivp

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
RHOC = 0.41
W = {"dust": 0.0, "radiation": 1 / 3, "stiff": 1.0}


def C(p):
    return quad(lambda u: math.sqrt((1 - u * u) / (1 + u * u)) * (1 + u * u)**(-p), -1, 1, epsabs=1e-14, epsrel=1e-14, limit=200)[0]


def bg(w):
    p = 1 / (3 * (1 + w)); tb = 1 / ((1 + w) * math.sqrt(6 * math.pi * RHOC))
    a = lambda tau: (1 + tau * tau)**p
    rho = lambda tau: RHOC / (1 + tau * tau)
    return p, tb, a, rho


def da_numeric(w, kb, T=6.0):
    """DA mode eq in cosmic time tau-units: with eta' = 1/a: v_tt + (a_t/a) v_t + Omega k^2/a^2 v = 0 (z''/z neglected
    — subleading for k^2 >> |z''/z|; reported). Returns ln of the max amplitude growth over the Euclidean phase."""
    p, tb, a, rho = bg(w)
    def rhs(tau, y):
        A = a(tau); Ad = 2 * p * tau / (1 + tau * tau) * A / tb
        Om = 1 - 2 * rho(tau) / RHOC
        return [y[1], -(Ad / A) * y[1] - Om * kb**2 / A**2 * y[0] * tb**0]
    # integrate in physical time t = tau*tb
    def rhs_t(t, y):
        tau = t / tb; A = a(tau); Ad = 2 * p * tau / (1 + tau * tau) * A / tb
        Om = 1 - 2 * rho(tau) / RHOC
        return [y[1], -(Ad / A) * y[1] - Om * kb**2 / A**2 * y[0]]
    sol = solve_ivp(rhs_t, (-1.0 * tb, 1.0 * tb), [1.0, 0.0], rtol=1e-10, atol=1e-12, dense_output=True)
    sol2 = solve_ivp(rhs_t, (-1.0 * tb, 1.0 * tb), [0.0, 1.0], rtol=1e-10, atol=1e-12)
    # propagator norm across the Euclidean phase (max over initial data)
    U = np.array([[sol.y[0, -1], sol2.y[0, -1]], [sol.y[1, -1] / kb, sol2.y[1, -1] / kb]])
    U[:, 1] *= kb
    return float(np.log(np.linalg.svd(U, compute_uv=False)[0]))


def bogoliubov(Vfun, k, eta0=60.0):
    """mu'' + (k^2 - V(eta)) mu = 0, positive-frequency in-state at -eta0; |beta|^2 at +eta0 (V -> 0 at large |eta|)."""
    f = lambda e, y: [y[1], -(k * k - Vfun(e)) * y[0]]
    y0r = [1 / math.sqrt(2 * k), 0.0]; y0i = [0.0, -k / math.sqrt(2 * k)]   # mu = e^{-ik eta}/sqrt(2k) (phase at -eta0 absorbed)
    sr = solve_ivp(f, (-eta0, eta0), y0r, rtol=1e-10, atol=1e-13, max_step=0.05)
    si = solve_ivp(f, (-eta0, eta0), y0i, rtol=1e-10, atol=1e-13, max_step=0.05)
    mu = sr.y[0, -1] + 1j * si.y[0, -1]; mup = sr.y[1, -1] + 1j * si.y[1, -1]
    # decompose mu = alpha e^{-ik eta}/sqrt(2k) + beta e^{ik eta}/sqrt(2k)
    beta = math.sqrt(2 * k) * (mu * 1j * k + mup) / (2j * k) * np.exp(-1j * k * eta0)
    return float(abs(beta)**2)


def conformal_potentials(w, n=40001, tau_max=400.0):
    """eta(tau) with d eta = dt/a; returns interpolants of a''/a (DM) and -(4 pi/3) a^2 (rho - 3P) (HY) in eta (a_b = 1)."""
    p, tb, a, rho = bg(w)
    tau = np.linspace(-tau_max, tau_max, n)
    A = a(tau); R = rho(tau); Pp = w * R
    H2 = (8 * math.pi / 3) * R * (1 - R / RHOC); H = np.sign(tau) * np.sqrt(np.maximum(H2, 0))
    Hd = -4 * math.pi * (1 + w) * R * (1 - 2 * R / RHOC)
    Vdm = A**2 * (2 * H2 + Hd)
    Vhy = (4 * math.pi / 3) * A**2 * (R - 3 * Pp)          # mu'' + (k^2 - Vhy) mu = 0 with s = -Vhy (recalled sign)
    eta = np.concatenate([[0], np.cumsum(0.5 * (1 / A[1:] + 1 / A[:-1]) * np.diff(tau) * tb)]); eta -= np.interp(0, tau, eta)
    return eta, Vdm, Vhy


if __name__ == "__main__":
    out = dict(experiment="E209")
    co = {name: dict(w=w, p=1 / (3 * (1 + w)), C=C(1 / (3 * (1 + w)))) for name, w in W.items()}
    co["constant_scale"] = dict(p=0.0, C=C(0.0))
    print(co, flush=True)
    out["E209a"] = co
    G = {}
    for name, w in W.items():
        p, tb, a, rho = bg(w)
        Gw = co[name]["C"] * tb
        nums = [(kb, da_numeric(w, kb), Gw * kb) for kb in (5.0, 10.0, 20.0)]
        G[name] = dict(G_w=Gw, t_b=tb, lnA_at_kb_1=Gw, lnA_at_kb_10=10 * Gw, numeric=nums)
        print(name, G[name], flush=True)
    out["E209b"] = G
    pot = {}
    for name, w in W.items():
        eta, Vdm, Vhy = conformal_potentials(w)
        res = {}
        for lab, V in (("DM", Vdm), ("HY", Vhy)):
            Vf = lambda e, V=V: float(np.interp(e, eta, V))
            Vmax = float(np.max(np.abs(V)))
            ks = [0.3 * math.sqrt(Vmax), math.sqrt(Vmax), 3 * math.sqrt(Vmax), 10 * math.sqrt(Vmax), 20 * math.sqrt(Vmax)]
            res[lab] = dict(V_max=Vmax, V_at_bounce=float(np.interp(0, eta, V)),
                            beta2=[(k, bogoliubov(Vf, k)) for k in ks])
        pot[name] = res
        print(name, res, flush=True)
    out["E209c"] = pot
    out["E209d"] = {"DA": "principal symbol Omega k^2 < 0 for |tau| < 1 (rho > rho_c/2): elliptic; the Cauchy problem is ill-posed "
                          "(Hadamard): growth e^{G_w k_b} unbounded in k at fixed time; a mixed (Tricomi-type) boundary problem "
                          "is the recalled alternative (Bojowald–Mielczarek) — not solved here",
                    "DM/HY": "principal symbol k^2 > 0: hyperbolic with light-cone characteristics; only k_b^2 <~ max|V| ~ O(rho_c) "
                             "modes are affected, with bounded |beta|^2",
                    "cutoff": "effective equations are not trusted for physical wavenumbers approaching m_P; within k_b < 1 the DA "
                              "growth is below e^{G_w} (G_w < 0.5), so the DA 'instability' is significant only for trans-Planckian "
                              "modes, where no perturbation scheme is controlled"}
    pr = {"dust": 1.339789813, "radiation": 1.359898044, "stiff": 1.380606958}
    v = dict(E209a=bool(all(abs(co[n]["C"] - pr[n]) < 1e-8 for n in pr) and abs(co["constant_scale"]["C"] - 1.423917) < 1e-6),
             E209b=bool(all(G[n]["G_w"] < 1 for n in G) and all(abs(num - wkb) <= 0.5 + 0.03 * abs(wkb) for n in G for _, num, wkb in G[n]["numeric"])),
             E209c=bool(all(pot[n][s]["beta2"][-1][1] < 1e-6 and all(math.isfinite(b) for _, b in pot[n][s]["beta2"]) for n in pot for s in ("DM", "HY"))),
             E209d_reported=True)
    out["verdict"] = v; print(json.dumps(v))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E209_lqc_perturbation_schemes.json"), "w"), indent=1, default=float)
