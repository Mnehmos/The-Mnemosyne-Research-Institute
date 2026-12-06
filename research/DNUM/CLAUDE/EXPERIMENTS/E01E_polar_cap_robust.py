"""
CLAUDE-DNUM E01-E (v2, supersedes the Nelder-Mead result inside E01_vacuum_transport.json, which
stalled on a local maximum: its 'sup' 0.75335 was beaten by a random sample 0.75593 — preserved as a
failed experiment, see CLAUDE/COUNTEREXAMPLES/F01_optimizer_failure.md).

Supremum of mu_+ over photons that have an outer radial turning point r_t in (r_+, r0] and then
escape (= the set of inward rays launched at r <= r0 that reach infinity; frame-independent).
  eta(r_t, lambda) from R(r_t) = 0;  constraints: R'(r_t) > 0, P(r_t) = r_t^2 + a^2 - a lambda > 0,
  polar motion allowed, no real root of R above r_t (escape).  Equatorial launch adds eta >= 0.
Method: vectorised dense grid in (r_t, lambda) with exact quartic roots, then 1-D bounded refinement
in lambda at the best r_t; plus a stratified direction sample from the ISCO emitter frame as an
independent lower bound on the supremum.
Output: DATA/E01E_polar_cap_robust.json
"""
import json, os, sys
import numpy as np
from scipy.optimize import minimize_scalar

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "IMPLEMENTATIONS"))
from dnum import kerr as K

A = 0.998
rp, _ = K.horizons(A)


def feasible_mu(rt, lam, equatorial):
    rt = np.broadcast_to(rt, lam.shape).astype(float)
    D = rt * rt - 2 * rt + A * A
    P = rt * rt + A * A - A * lam
    eta = P * P / D - (lam - A) ** 2
    Kc = eta + (lam - A) ** 2
    dR = 4 * rt * P - (2 * rt - 2) * Kc
    b = eta + lam * lam - A * A
    disc = b * b + 4 * A * A * eta
    ok = (P > 0) & (dR > 0) & (disc >= 0)
    if equatorial:
        ok &= eta >= 0
    mp2 = (-b + np.sqrt(np.maximum(disc, 0))) / (2 * A * A)
    mm2 = (-b - np.sqrt(np.maximum(disc, 0))) / (2 * A * A)
    ok &= (mp2 > 0) & ((eta >= 0) | (mm2 <= mp2))
    mu = np.sqrt(np.clip(mp2, 0, 1))
    idx = np.nonzero(ok)[0]
    if idx.size:
        roots = K.quartic_roots(K.radial_poly(A, lam[idx], eta[idx]))
        real = np.abs(roots.imag) <= 1e-7 * (1 + np.abs(roots.real))
        above = np.any(real & (roots.real > rt[idx, None] * (1 + 1e-7)), axis=1)
        ok[idx[above]] = False
    return np.where(ok, mu, -1.0), eta


def sup_cap(r0, equatorial, n_rt=300, n_lam=20000):
    best = (-1, None, None)
    rts = np.concatenate([np.linspace(rp + 1e-5, r0, n_rt), [r0]])
    lam = np.linspace(-10, 3, n_lam)
    per_rt = []
    for rt in rts:
        mu, _ = feasible_mu(rt, lam, equatorial)
        j = np.argmax(mu)
        per_rt.append(float(mu[j]))
        if mu[j] > best[0]:
            best = (mu[j], rt, lam[j])
    rt = best[1]; dl = lam[1] - lam[0]
    f = lambda l: -feasible_mu(rt, np.array([l]), equatorial)[0][0]
    r = minimize_scalar(f, bounds=(best[2] - 3 * dl, best[2] + 3 * dl), method="bounded",
                        options=dict(xatol=1e-13))
    mu = max(best[0], -r.fun)
    lam_b = r.x if -r.fun >= best[0] else best[2]
    _, eta = feasible_mu(rt, np.array([lam_b]), equatorial)
    return dict(r0=r0, equatorial_launch=equatorial, sup_mu_plus=float(mu),
                cap_half_angle_deg=float(np.degrees(np.arccos(mu))), excluded_sky_fraction=float(1 - mu),
                argmax_rt=float(rt), argmax_lambda=float(lam_b), argmax_eta=float(eta[0]),
                argmax_at_r0=bool(abs(rt - r0) < 1e-12),
                mu_profile_vs_rt_monotone=bool(np.all(np.diff(per_rt[:-1]) >= -1e-9)))


def sampled(r0, N, seed):
    rng = np.random.default_rng(seed)
    beta = K.frame_velocity_circular(K.r_isco(A), A) if abs(r0 - K.r_isco(A)) < 1e-12 else np.zeros(3)
    n = K.isotropic_dirs(N, rng); n = n[n[:, 0] < 0]
    E, L, Q, sr, _ = K.local_to_constants(r0, np.pi / 2, A, n, beta)
    esc, an = K.classify_escape(r0, A, E, L, Q, sr, rtol_imag=1e-7)
    mp = K.mu_plus(A, L[esc] / E[esc], Q[esc] / E[esc] ** 2)
    return dict(r0=r0, N=int(n.shape[0]), max_mu_plus=float(mp.max()),
                cap_upper_bound_deg=float(np.degrees(np.arccos(mp.max()))), anomalous=int(an.sum()))


if __name__ == "__main__":
    r0 = K.r_isco(A)
    out = dict(experiment="E01-E v2", optimized=[], sampled=[])
    for rr in [r0, r0 + 0.08]:
        for eq in [True, False]:
            out["optimized"].append(sup_cap(rr, eq)); print(out["optimized"][-1], flush=True)
        out["sampled"].append(sampled(rr, 2 ** 22, 9)); print(out["sampled"][-1], flush=True)
    # grid-resolution control
    out["resolution_control"] = sup_cap(r0, True, n_rt=150, n_lam=60000)
    print(out["resolution_control"])
    json.dump(out, open(os.path.join(ROOT, "DATA", "E01E_polar_cap_robust.json"), "w"), indent=1)
