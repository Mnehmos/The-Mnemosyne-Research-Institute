"""
CLAUDE-DNUM E197 — integrated amplification of the finite-rate spinor instability through a bounce (VO15 E197).

E182 found: in the 1+1 scalar-channel Soler toy whose homogeneous energy is the tied-dust form eps = m n - (g/2) n^2
(x = g n/m), the bounce sign g > 0 has a FINITE maximal growth rate (0.18–0.35 m for x = 0.2–0.5) and no UV growth.
VO15: do not equate finite-rate instability with destruction of the bounce; compute A_k = exp ∫ Gamma_k dt.

MODEL (each element labelled):
 (1) Linear rates Gamma(k, x): Bogoliubov linearisation about the homogeneous state, general nonlinearity (code below),
     validated against E182's toy_growth for the scalar channel. 'Chiral' channel: L_int = (g/2)(sigma^2 + omega^2),
     sigma = psibar psi, omega = psibar i g5 psi — the 1+1 ANALOGUE of the 3+1 axial–axial ECD term, motivated by the 3+1
     Fierz identity J_A^2 = -(sigma^2 + omega^2) (E182b). It is NOT the 3+1 axial interaction.
 (2) Background: flat FLRW, H^2 = (8 pi G/3) eps(n), n ∝ a^-3, with gamma = 8 pi G/(3 g) (dimensionless):
     H^2 = gamma m^2 (x - x^2/2); bounce at x = 2 (eps = 0, H-dot = (3 gamma/2) m^2 x (x - 1) > 0 there).
     EC estimates (recalled, convention-dependent): g ≈ 3 pi G (Hehl–Datta 3 kappa/16 with J_A^2 ~ n^2) => gamma ≈ 8/9;
     g ≈ pi G/2 (spin-fluid -kappa s^2/4, s^2 = n^2/8) => gamma ≈ 16/3. Scanned gamma in {0.1, 8/9, 16/3, 30}.
 (3) Local (WKB) use of the flat 1+1 rates in a 3+1 FLRW background, physical k = q/a: a PROXY, valid only where
     Gamma >> H or k >> H; Jeans gravity on the perturbations neglected; Fermi pressure neglected (the dust form needs
     p_F << m, which fails at EC bounce densities n ~ m/G for ordinary fermions — recorded, not modelled).
PRE-REGISTERED:
 E197a  general linearisation reproduces E182 toy_growth (scalar channel) to 1e-10 at x = 0.2, 0.5, k in {1e-3, 0.3, 0.6, 3}.
 E197b  both channels: Gamma(k, x) -> 0 for k > 50 m at x in {0.2, 0.5, 1.5} (UV bounded).
 E197c  exact scaling: ln A(q) sqrt(gamma) is independent of gamma (to 1e-6) because every time interval scales as
        gamma^{-1/2} at fixed x(a).
 E197d  REPORTED (no threshold): ln A_max = max_q ∫ Gamma dt from x0 = 1e-3 through the bounce back to x0, per channel and
        gamma; and the ratio of the e-folding time 1/Gamma_max to the bounce duration (time spent at x > 1).
 E197e  nonlinear check (scalar channel, flat, x = 0.5, periodic L = 400/m, N = 4096, split-step): the early growth rate of
        the density perturbation agrees with max_k Gamma within 10 %, and the instability saturates (the rms of delta s/s0
        stops growing) with total charge conserved to 1e-8.
 E197f  anisotropy (sympy): Bianchi I shear sigma^2 = Sigma0 a^-6 scales like the spin term; with H^2 = gamma m^2(x - x^2/2)
        + s m^2 x^2 the bounce (H = 0 at finite x > 0) exists iff s < gamma/2, at x_b = gamma/(gamma/2 - s).
Output: DATA/E197_spinor_amplification.json
"""
import json, os, math, sys
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

sys.path.insert(0, os.path.dirname(__file__))
from E182_183_einstein_cartan_dirac import toy_growth

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.array([[1, 0], [0, -1]], complex)


def growth(x, ks, channel="scalar", m=1.0, g=1.0):
    """i psi_t = h(k) psi + N(psi); h = s1 k + s3 m; scalar: N = -g sigma s3 psi; chiral adds + g omega s2 psi,
    sigma = psi^dag s3 psi, omega = -psi^dag s2 psi (gamma0 = s3, gamma1 = i s2, gamma5 = gamma0 gamma1 = s1)."""
    a = math.sqrt(x * m / abs(g)); p0 = np.array([a, 0.0], complex)
    sig0 = float(np.real(p0.conj() @ s3 @ p0)); om0 = float(np.real(-(p0.conj() @ s2 @ p0)))
    w = m - g * sig0                                    # homogeneous frequency (omega0 = 0 for this state)
    ch = 1.0 if channel == "chiral" else 0.0
    J1 = -g * sig0 * s3 - g * np.outer(s3 @ p0, p0.conj() @ s3) + ch * (g * om0 * s2 - g * np.outer(s2 @ p0, p0.conj() @ s2))
    J2 = -g * np.outer(s3 @ p0, (s3 @ p0)) + ch * (-g * np.outer(s2 @ p0, (s2 @ p0)))
    rates = []
    for k in ks:
        hk = s1 * k + s3 * m; hmk_c = (-s1 * k + s3 * m).conj()
        A = np.block([[hk - w * np.eye(2) + J1, J2], [-J2.conj(), -(hmk_c - w * np.eye(2) + J1.conj())]])
        rates.append(float(np.max(np.linalg.eigvals(A).imag)))
    return np.array(rates)


KS = np.concatenate([np.geomspace(1e-3, 1, 120), np.linspace(1.01, 60, 400)])


def gamma_table(channel, xs):
    T = np.array([growth(x, KS, channel) for x in xs])
    return np.maximum(T, 0.0)


def amplification(channel, gam, xs_grid, T, x0=1e-3, qs=None):
    """x(t) during collapse: dx/dt = 3 x |H|, H = sqrt(gam (x - x^2/2)); k_phys = q (x/x0)^{1/3} (a ∝ x^{-1/3}).
    ∫ Gamma dt = ∫ Gamma(k(x), x) dx / (3 x |H|); bounce symmetric => double it."""
    xs = np.concatenate([np.geomspace(x0, 1.9, 3000), 2 - np.geomspace(0.1, 1e-12, 3000)[1:]])
    # change variable near x = 2: integrable 1/sqrt(2 - x)
    Hx = np.sqrt(gam * (xs - xs**2 / 2))
    best = (-1, None)
    qs = np.geomspace(1e-3, 30, 120) if qs is None else qs
    lx = np.log(xs_grid)
    from scipy.interpolate import RegularGridInterpolator
    I = RegularGridInterpolator((lx, np.log(KS)), T, bounds_error=False, fill_value=0.0)
    res = []
    for q in qs:
        k = q * (xs / x0)**(1 / 3)
        G = I(np.column_stack([np.log(xs), np.log(np.clip(k, KS[0], KS[-1]))]))
        # (fix before reading E197d, disclosed: modes blue-shifted beyond k = 60 keep the k = 60 rate, which equals the
        #  UV asymptote; the first draft set them to 0, which under-counts the x > 1 scalar-channel UV-flat growth)
        integrand = G / (3 * xs * Hx)
        val = 2 * np.trapezoid(integrand, xs)
        res.append(val)
    res = np.array(res)
    j = int(np.argmax(res))
    t_bounce = 2 * np.trapezoid(1 / (3 * xs * Hx) * (xs > 1), xs)          # time spent at x > 1
    t_total = 2 * np.trapezoid(1 / (3 * xs * Hx), xs)
    return dict(channel=channel, gamma=gam, lnA_max=float(res[j]), q_at_max=float(qs[j]), t_x_gt_1=float(t_bounce),
                t_total=float(t_total))


def nonlinear(x=0.5, L=400.0, N=4096, dt=0.005, T=120.0, g=1.0, m=1.0, seed=197):
    rng = np.random.default_rng(seed)
    xg = np.arange(N) * L / N; k = 2 * np.pi * np.fft.fftfreq(N, L / N)
    a = math.sqrt(x * m / g)
    psi = np.zeros((2, N), complex); psi[0] = a
    psi += 1e-6 * (rng.normal(size=(2, N)) + 1j * rng.normal(size=(2, N)))
    Q0 = float(np.sum(np.abs(psi)**2) * L / N)
    # linear step: exp(-i (s1 k + s3 m) dt) per Fourier mode (exact 2x2): E = sqrt(k^2 + m^2)
    E = np.sqrt(k**2 + m**2)
    cs, sn = np.cos(E * dt / 2), np.sin(E * dt / 2) / E
    def lin(psi):
        P = np.fft.fft(psi, axis=1)
        p0 = cs * P[0] - 1j * sn * (m * P[0] + k * P[1]); p1 = cs * P[1] - 1j * sn * (k * P[0] - m * P[1])
        return np.fft.ifft(np.array([p0, p1]), axis=1)
    def nl(psi):
        sg = np.abs(psi[0])**2 - np.abs(psi[1])**2          # N = -g sigma s3 psi (sigma unchanged by this step)
        ph = np.exp(1j * g * sg * dt)
        return np.array([psi[0] * ph, psi[1] / ph])
    rec = []
    steps = int(T / dt)
    s0 = a * a
    for i in range(steps):
        psi = lin(psi); psi = nl(psi); psi = lin(psi)
        if i % 100 == 0:
            sg = np.abs(psi[0])**2 - np.abs(psi[1])**2
            rec.append((i * dt, float(np.sqrt(np.mean((sg - sg.mean())**2)) / s0)))
    Q1 = float(np.sum(np.abs(psi)**2) * L / N)
    rec = np.array(rec)
    lr = np.log(rec[:, 1])
    # early exponential window: between 1e-4 and 1e-2 of s0
    w = (rec[:, 1] > 1e-4) & (rec[:, 1] < 1e-2)
    rate = float(np.polyfit(rec[w, 0], lr[w], 1)[0]) if w.sum() > 3 else float("nan")
    late = rec[rec[:, 0] > 0.75 * T, 1]
    return dict(x=x, measured_rate=rate, charge_rel_change=abs(Q1 / Q0 - 1),
                max_rms=float(rec[:, 1].max()), late_rms_mean=float(late.mean()), late_rms_std=float(late.std()),
                t_rms=[(float(t), float(r)) for t, r in rec[::10]])


def anisotropy():
    x, gam, s = sp.symbols("x gamma s", positive=True)
    H2 = gam * (x - x**2 / 2) + s * x**2
    sol = sp.solve(sp.Eq(H2 / x, 0), x)
    ok = any(sp.simplify(r - gam / (gam / 2 - s)) == 0 for r in sol)
    return dict(roots=[str(r) for r in sol], ok=bool(ok), condition="bounce iff s < gamma/2 (shear below spin coefficient)")


if __name__ == "__main__":
    out = dict(experiment="E197")
    # E197a
    errs = []
    for x in (0.2, 0.5):
        kk = [1e-3, 0.3, 0.6, 3.0]
        errs.append(float(np.max(np.abs(growth(x, kk, "scalar") - toy_growth(1.0, 1.0, math.sqrt(x), kk)))))
    out["E197a_max_abs_diff"] = max(errs)
    # E197b + tables
    xs = np.concatenate([np.geomspace(1e-3, 0.9, 40), np.linspace(0.92, 1.98, 30)])
    tabs = {ch: gamma_table(ch, xs) for ch in ("scalar", "chiral")}
    out["Gamma_max_vs_x"] = {ch: [dict(x=float(x), Gmax=float(tabs[ch][i].max()), k_at_max=float(KS[int(np.argmax(tabs[ch][i]))]))
                                  for i, x in enumerate(xs)] for ch in tabs}
    uv = {ch: float(max(growth(x, [60.0, 100.0], ch).max() for x in (0.2, 0.5, 1.5))) for ch in ("scalar", "chiral")}
    out["E197b_uv_rates"] = uv
    for ch in tabs:
        print(ch, [(round(r["x"], 3), round(r["Gmax"], 3)) for r in out["Gamma_max_vs_x"][ch][::7]], flush=True)
    # E197c/d
    amps = []
    for ch in ("scalar", "chiral"):
        for gam in (0.1, 8 / 9, 16 / 3, 30.0):
            amps.append(amplification(ch, gam, xs, tabs[ch])); print(amps[-1], flush=True)
    out["E197d_amplification"] = amps
    sc = {}
    for ch in ("scalar", "chiral"):
        vals = [a_["lnA_max"] * math.sqrt(a_["gamma"]) for a_ in amps if a_["channel"] == ch]
        sc[ch] = vals
    out["E197c_scaled"] = sc
    for a_ in amps:
        gm = max(r["Gmax"] for r in out["Gamma_max_vs_x"][a_["channel"]])
        a_["efold_time_over_bounce_time"] = (1 / gm) / a_["t_x_gt_1"] if gm > 0 else None
    # E197e
    out["E197e_nonlinear"] = nonlinear(); nlr = out["E197e_nonlinear"]
    gpred = float(growth(0.5, KS, "scalar").max())
    out["E197e_pred_rate"] = gpred                   # delta s is linear in delta psi, so it grows at the amplitude rate
    print("nonlinear", {k: v for k, v in nlr.items() if k != "t_rms"}, "pred amp rate", gpred, flush=True)
    # E197f
    out["E197f"] = anisotropy()
    v = dict(
        E197a=bool(out["E197a_max_abs_diff"] < 1e-10),
        E197b=bool(all(u < 1e-9 for u in uv.values())),
        E197c=bool(all(max(v_) - min(v_) < 1e-6 * max(abs(max(v_)), 1) for v_ in sc.values())),
        E197d_reported=True,
        E197e=bool(abs(nlr["measured_rate"] / gpred - 1) < 0.10 and nlr["charge_rel_change"] < 1e-8
                   and nlr["late_rms_std"] < 0.2 * nlr["late_rms_mean"]),
        E197f=out["E197f"]["ok"])
    # POST HOC (E197b FAILED as registered: scalar channel at x = 1.5 grows at a k-independent rate for k -> inf).
    uvx = [dict(x=x_, rate_k1e4=float(growth(x_, [1e4], "scalar")[0]), sqrt_x_minus_1=math.sqrt(x_ - 1)) for x_ in (1.1, 1.3, 1.5, 1.76, 1.95)]
    out["posthoc_scalar_UV_rate"] = uvx
    v["E197b_note"] = ("FAILED as registered: scalar channel, x > 1 (negative enthalpy): Gamma(k -> inf) = m sqrt(x - 1), bounded "
                       "(well-posed) but not decaying; chiral analogue UV-bounded")
    v["posthoc_UV_rate_sqrt_x_minus_1"] = bool(all(abs(r["rate_k1e4"] / r["sqrt_x_minus_1"] - 1) < 1e-3 for r in uvx))
    out["verdict"] = v; print(json.dumps(v))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E197_spinor_amplification.json"), "w"), indent=1, default=float)
