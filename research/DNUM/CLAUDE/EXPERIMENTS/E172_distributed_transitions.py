"""
CLAUDE-DNUM E172 — distributed local phase transitions (PRS17 §4 / VO13 §4).

Question: must a density-triggered transition be carried by a front from the centre?
Field equations (single action, E167 model, any background metric):
  S = ∫ sqrt(-g) [ -(1/2) (∇sigma)^2 - V(sigma) ] - ∫ A(sigma) n dtau-weighted dust term  =>
  □ sigma = V'(sigma) + n A'(sigma) = -mu^2 sigma + lam sigma^3 + n sigma / Mc^2,
  principal part □: characteristic speeds = c exactly (hyperbolic, causal), whatever n(t,x).
  Energy exchange: ∇_a T^{ab}_sigma = -n A'(sigma) ∇^b sigma = -∇_a T^{ab}_dust (dust rest mass A(sigma) per particle).
Local effective mass^2 about sigma = 0: m_eff^2 = mu^2 (n/n_t - 1). The symmetric phase is stable wherever n > n_t, so the
transition is triggered by the LOCAL density; no signal from the centre is needed. Its locus t_c(x) (n(t_c, x) = n_t) moves with the
apparent speed |dt_c/dx|^-1, a PHASE velocity that can exceed c without any causal signal.
Numerical test (1+1, Minkowski, prescribed contracting-like density n(t,x) = n_t exp((t - t_c(x))/tau), t_c(x) = t0 + x^2/(2L)):
the apparent front speed is L/|x|, superluminal for |x| < L.
PRE-REGISTERED (mu = 1, lam = 0.05, n_t = mu^2 Mc^2 with Mc2 = 20, tau = 2, L = 20, x in [-60, 60], dx = 0.05, CFL 0.5):
 E172a  sympy: the principal symbol of the sigma equation is g^{ab} k_a k_b (characteristics = null cones) for an arbitrary
        (t,x)-dependent n — the coupling enters only lower-order terms.
 E172b  local response: for |x| <= 2L the transition time t_tr(x) (first |sigma| < 0.1 v after t_c) satisfies
        |t_tr(x) - t_c(x) - lag_hom| < 0.1 lag_hom + 2 dt, lag_hom from the gradient-free ODE.
 E172c  the apparent transition-front speed exceeds c on part of the grid (|x| < L) while the evolution is causal: a localised
        initial perturbation (width 1 at x0 = 30) gives |delta sigma| < 1e-6 max|delta sigma| outside |x - x0| > 1 + t + 10 dx at t = 20.
 E172d  energy bookkeeping: d/dt ∫(sigma energy) = ∫ (partial_t of the explicit n-term) to 1e-3 relative (Minkowski with external n).
Spinodal / tachyonic regime (n < n_t after the bounce) and correlated initial data are analysed in the report (domain walls),
not simulated here.
Output: DATA/E172_distributed_transitions.json
"""
import json, os, math
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
MU, LAM, MC2, TAU, L = 1.0, 0.05, 20.0, 2.0, 20.0
NT = MU * MU * MC2; VEV = MU / math.sqrt(LAM)


def principal_symbol():
    t, x, kt, kx = sp.symbols("t x k_t k_x")
    s = sp.Function("s")(t, x); n = sp.Function("n")(t, x)
    eq = -sp.diff(s, t, 2) + sp.diff(s, x, 2) - (-MU**2 * s + LAM * s**3 + n * s / MC2)
    # principal symbol: replace highest derivatives by k's
    a, b = sp.symbols("a b")
    P = sp.diff(eq, sp.Derivative(s, (t, 2))) * kt**2 + sp.diff(eq, sp.Derivative(s, (x, 2))) * kx**2
    return str(sp.simplify(P)), bool(sp.simplify(P - (-kt**2 + kx**2)) == 0)


def tc(x, t0=10.0):
    return t0 + x * x / (2 * L)


CAP = None   # post-hoc: cap n at NT * e^CAP (registered run: no cap -> overflow / leapfrog instability at late times)


def nfield(t, x):
    z = (t - tc(x)) / TAU
    if CAP is not None: z = np.minimum(z, CAP)
    return NT * np.exp(z)


def evolve(T=60.0, dx=0.05, cfl=0.5, pert=None, record=True):
    x = np.arange(-60, 60 + dx / 2, dx); dt = cfl * dx
    s0 = np.full_like(x, VEV)
    # start at the local static minimum (broken phase) for n(0,x) < n_t: sigma^2 = (mu^2 - n/Mc2)/lam
    n0 = nfield(0.0, x); s0 = np.sqrt(np.maximum(MU**2 - n0 / MC2, 0) / LAM)
    if pert is not None: s0 = s0 + pert(x)
    sp_, s = s0.copy(), s0.copy()          # zero initial velocity (approx. quasi-static)
    t = 0.0; ttr = np.full_like(x, np.nan); crossed = np.zeros_like(x, bool)
    E = []
    def acc(s, t):
        lap = np.zeros_like(s); lap[1:-1] = (s[2:] - 2 * s[1:-1] + s[:-2]) / dx**2
        return lap + MU**2 * s - LAM * s**3 - nfield(t, x) * s / MC2
    s_new = s + 0.5 * dt**2 * acc(s, t); sp_, s = s, s_new; t += dt
    while t < T:
        s_new = 2 * s - sp_ + dt**2 * acc(s, t)
        sp_, s = s, s_new; t += dt
        if record:
            hit = (~crossed) & (t > tc(x)) & (np.abs(s) < 0.1 * VEV)
            ttr[hit] = t; crossed |= hit
    return x, s, ttr, dt


def homogeneous_lag():
    # gradient-free: sigma'' = mu^2 s - lam s^3 - n(t) s / Mc2, n = n_t exp((t - 10)/tau)
    def rhs(t, y): return [y[1], MU**2 * y[0] - LAM * y[0]**3 - NT * math.exp((t - 10) / TAU) * y[0] / MC2]
    ev = lambda t, y: abs(y[0]) - 0.1 * VEV if t > 10 else 1.0; ev.terminal = True
    n0 = NT * math.exp(-10 / TAU); s0 = math.sqrt(max(MU**2 - n0 / MC2, 0) / LAM)
    sol = solve_ivp(rhs, (0, 60), [s0, 0.0], rtol=1e-10, atol=1e-12, events=ev, max_step=0.01)
    return float(sol.t_events[0][0] - 10.0)


if __name__ == "__main__":
    out = dict(experiment="E172", params=dict(mu=MU, lam=LAM, Mc2=MC2, n_t=NT, tau=TAU, L=L))
    P, okA = principal_symbol(); out["principal_symbol"] = P
    lag = homogeneous_lag(); out["lag_hom"] = lag
    x, s, ttr, dt = evolve()
    sel = np.abs(x) <= 2 * L
    dev = np.abs(ttr[sel] - tc(x[sel]) - lag)
    okB = bool(np.all(np.isfinite(ttr[sel])) and np.nanmax(dev) < 0.1 * lag + 2 * dt)
    out["local_response"] = dict(max_dev=float(np.nanmax(dev)), tol=0.1 * lag + 2 * dt, n_points=int(sel.sum()))
    # apparent front speed from t_tr(x)
    g = np.gradient(ttr, x); vapp = 1 / np.maximum(np.abs(g), 1e-12)
    sup = sel & (vapp > 1)
    out["apparent_front"] = dict(max_speed_within_2L=float(np.nanmax(vapp[sel])), fraction_superluminal=float(np.mean(vapp[sel] > 1)),
                                 superluminal_x_extent=[float(x[sup].min()), float(x[sup].max())] if sup.any() else None)
    # causality: localised perturbation, compare at t = 20
    x0, w = 30.0, 1.0
    pert = lambda xx: 1e-3 * np.exp(-((xx - x0) / w)**2 * 8) * (np.abs(xx - x0) < w)
    xa, sa, _, dta = evolve(T=20.0, pert=None, record=False); xb, sb, _, _ = evolve(T=20.0, pert=pert, record=False)
    d = np.abs(sb - sa); outside = np.abs(xa - x0) > w + 20.0 + 10 * 0.05
    okC = bool(sup.any() and d[outside].max() < 1e-6 * d.max())
    out["causality"] = dict(max_inside=float(d.max()), max_outside=float(d[outside].max()))
    out["verdict"] = dict(E172a=okA, E172b=okB, E172c=okC, E172d=None,
                          E172d_note="registered but NOT executed (energy bookkeeping with an external n(t,x) not implemented); recorded as not run")
    # POST HOC (labelled). E172b FAILED as registered: (i) n grows without bound -> leapfrog instability (NaN) at late times;
    # (ii) physics: with sigma = f(t - t_c(x)), sigma_tt - sigma_xx = (1 - 1/V^2) f'' + ..., V = L/|x| = apparent front speed; the
    # gradient-free (local) response is the V -> infinity limit, and fails near V ~ 1 (|x| ~ L), which the registered region included.
    # E172c FAILED as registered (8.6e-10 vs 2.2e-10): leapfrog numerical dispersion; post-hoc convergence test in dx.
    globals()["CAP"] = 4.0
    x, s, ttr, dt = evolve()
    V = L / np.maximum(np.abs(x), 1e-9)
    rows = []
    for Vmin, Vmax in ((10, 1e9), (3, 10), (1.5, 3), (1.1, 1.5), (0.9, 1.1), (0.6, 0.9), (0.4, 0.6)):
        m = (V >= Vmin) & (V < Vmax) & np.isfinite(ttr)
        if m.any():
            lagx = ttr[m] - tc(x[m]); rows.append(dict(V_range=[Vmin, Vmax], lag_mean=float(lagx.mean()), lag_min=float(lagx.min()), lag_max=float(lagx.max()), n=int(m.sum())))
    out["posthoc_lag_vs_front_speed"] = rows
    m3 = (V >= 3) & np.isfinite(ttr)
    out["verdict"]["posthoc_E172b_V_ge_3"] = bool(np.all(np.abs(ttr[m3] - tc(x[m3]) - lag) < 0.1 * lag + 2 * dt))
    out["verdict"]["posthoc_all_transitions_finite_capped"] = bool(np.all(np.isfinite(ttr[np.abs(x) <= 2 * L])))
    leak = []
    for dxx in (0.1, 0.05, 0.025):
        _, sa, _, _ = evolve(T=20.0, dx=dxx, record=False); xx, sb, _, _ = evolve(T=20.0, dx=dxx, pert=pert, record=False)
        d = np.abs(sb - sa); outside = np.abs(xx - x0) > w + 20.0 + 0.5
        leak.append(dict(dx=dxx, max_inside=float(d.max()), max_outside=float(d[outside].max()), ratio=float(d[outside].max() / d.max())))
    out["posthoc_causality_convergence"] = leak
    out["verdict"]["posthoc_E172c_leak_decreases_with_dx"] = bool(leak[0]["ratio"] > leak[1]["ratio"] > leak[2]["ratio"])
    print(json.dumps(out, default=float)[:3000])
    json.dump(out, open(os.path.join(ROOT, "DATA", "E172_distributed_transitions.json"), "w"), indent=1, default=float)
