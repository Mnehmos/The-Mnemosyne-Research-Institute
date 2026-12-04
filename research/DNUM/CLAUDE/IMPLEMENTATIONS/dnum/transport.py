"""
CLAUDE-DNUM optically-thin single-scattering transport (independent of CP02/CP03 MC).

Method (deterministic path quadrature + MC over scattering outcomes):
  For each launched ray (vacuum-captured), integrate the geodesic in Mino time s,
  and accumulate  d tau = n sigma_T (-k.u) d lambda_aff = [n sigma_T r_g](r) * eps_hat * Sigma * ds,
  where eps_hat is the fluid-frame photon energy per unit Killing energy.
  At each quadrature node, sample scattered photons in the fluid frame
  (cold: Thomson dipole about the incoming direction; hot: Maxwell-Juttner electron,
  Thomson in the electron rest frame), and record their Killing energy if they escape.

  Escaping Killing fraction  f = sum_i E_i int d tau  eps_hat <E'_inf * 1_esc> / sum_i E_i
  This is the exact O(tau) term; multiple scattering and attenuation are O(tau^2)
  (tau ~ 1e-7 here).

Flow models (density from CP03 continuity: n sigma_T r_g = mdot0 g / sqrt(2 r (r^2+a^2))):
  'rain'       : E=1, L=0, Q=0 Kerr rain; relative to ZAMO a pure inward radial boost with gamma = 1/alpha
  'zamo_static': same density, gas held at rest in the ZAMO frame (CP02/CP03 'stationary' control)
"""
import numpy as np
from scipy.integrate import solve_ivp
from . import kerr as K

ME_C2_KEV = 510.99895


def density_coeff(r, a, mdot0, g=1.0):
    return mdot0 * g / np.sqrt(2.0 * r * (r * r + a * a))


def _held_mask(r, flow):
    """For a heterogeneous flow dict(kind='held_shell', r1, r2, density_factor): nodes with r1 <= r < r2 are held."""
    return (r >= flow["r1"]) & (r < flow["r2"])


def density_factor(r, flow):
    if isinstance(flow, dict):
        return np.where(_held_mask(r, flow), flow.get("density_factor", 1.0), 1.0)
    return np.ones(np.shape(r))


def flow_beta(r, th, a, flow):
    """Fluid velocity relative to ZAMO (orthonormal r, theta, phi).
    flow: 'rain', 'zamo_static', or dict(kind='held_shell', r1, r2[, density_factor]) = rain with a held shell."""
    m = K.metric_functions(r, th, a)
    z = np.zeros(np.shape(r) + (3,))
    if isinstance(flow, dict):
        assert flow["kind"] == "held_shell"
        z[..., 0] = np.where(_held_mask(r, flow), 0.0, -np.sqrt(np.clip(1.0 - m["alpha"] ** 2, 0, 1)))
        return z
    if flow == "rain":
        z[..., 0] = -np.sqrt(np.clip(1.0 - m["alpha"] ** 2, 0, 1))
    elif flow != "zamo_static":
        raise ValueError(flow)
    return z


def thomson_dirs(kin, rng):
    """Sample scattered directions with (1+cos^2) phase function about kin (...,3)."""
    shp = kin.shape[:-1]
    n = int(np.prod(shp))
    # sample mu from (3/8)(1+mu^2) on [-1,1] by inversion of cubic
    u = rng.random(n)
    q = 4.0 * (2.0 * u - 1.0)
    w = np.cbrt(q / 2.0 + np.sqrt(q * q / 4.0 + 1.0)) + np.cbrt(q / 2.0 - np.sqrt(q * q / 4.0 + 1.0))
    mu = np.clip(w, -1.0, 1.0)  # Cardano root of mu^3 + 3 mu - q = 0 (inverse CDF)
    ph = 2.0 * np.pi * rng.random(n)
    k = kin.reshape(n, 3)
    ref = np.where(np.abs(k[:, :1]) < 0.9, np.array([[1.0, 0, 0]]), np.array([[0, 1.0, 0]]))
    t1 = np.cross(k, ref); t1 /= np.linalg.norm(t1, axis=1, keepdims=True)
    t2 = np.cross(k, t1)
    st = np.sqrt(1 - mu * mu)
    out = mu[:, None] * k + (st * np.cos(ph))[:, None] * t1 + (st * np.sin(ph))[:, None] * t2
    return out.reshape(shp + (3,))


_MJ_CACHE = {}


def _mj_inverse_cdf(theta_e, n_grid=40000):
    """Tabulated inverse CDF of the Maxwell-Juttner kinetic energy x = gamma - 1,
    f(x) ~ (1+x) sqrt(x (2+x)) exp(-x/theta).  Grid in u = sqrt(x) (resolves x->0)."""
    if theta_e in _MJ_CACHE:
        return _MJ_CACHE[theta_e]
    xmax = theta_e * 80.0 + 1e-6
    u = np.linspace(0.0, np.sqrt(xmax), n_grid)
    x = u * u
    pdf_u = (1 + x) * np.sqrt(x * (2 + x)) * np.exp(-x / theta_e) * 2 * u   # dx = 2u du
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (pdf_u[1:] + pdf_u[:-1]) * np.diff(u))])
    cdf /= cdf[-1]
    _MJ_CACHE[theta_e] = (cdf, x)
    return cdf, x


def sample_mj_electrons(n, theta_e, kin, rng):
    """Electron velocities from Maxwell-Juttner(theta_e), weighted by the flux factor
    (1 - beta . kin[i]) for collision with photon i moving along kin[i].
    Speed from a tabulated inverse CDF; direction by per-slot rejection with envelope 2
    (acceptance mean 1/2 independent of beta, so the speed distribution is not biased)."""
    kin = kin.reshape(-1, 3)
    assert kin.shape[0] == n
    cdf, xg = _mj_inverse_cdf(theta_e)
    x = np.interp(rng.random(n), cdf, xg)
    g = 1.0 + x
    b = np.sqrt(np.clip(1 - 1 / g ** 2, 0, 1))
    out = np.empty((n, 3))
    todo = np.arange(n)
    while todo.size:
        m = todo.size
        d = rng.normal(size=(m, 3)); d /= np.linalg.norm(d, axis=1, keepdims=True)
        mu = np.sum(d * kin[todo], axis=1)
        ok = rng.random(m) < (1 - b[todo] * mu) / 2.0
        out[todo[ok]] = b[todo[ok], None] * d[ok]
        todo = todo[~ok]
    return out


def scatter(kin, eps_in, rng, theta_e=0.0):
    """Return (eps_out/eps_in, direction_out) in the fluid frame."""
    if theta_e <= 0:
        return np.ones(kin.shape[:-1]), thomson_dirs(kin, rng)
    shp = kin.shape[:-1]
    k = kin.reshape(-1, 3)
    be = sample_mj_electrons(k.shape[0], theta_e, k, rng)
    e1, p1 = K._boost(-be, np.ones(k.shape[0]), k)          # into electron rest frame
    n1 = p1 / e1[:, None]
    n2 = thomson_dirs(n1, rng)
    e3, p3 = K._boost(be, e1, e1[:, None] * n2)               # back to fluid frame (Thomson: e2 = e1)
    return e3.reshape(shp), (p3 / e3[:, None]).reshape(shp + (3,))


def ray_path(r0, th0, a, lam, eta, sr, sth, r_stop, rtol=1e-10, atol=1e-12):
    from .geodesic import _rhs_factory
    D0 = r0 * r0 - 2 * r0 + a * a
    R0 = (r0 * r0 + a * a - a * lam) ** 2 - D0 * (eta + (lam - a) ** 2)
    c, s = np.cos(th0), np.sin(th0)
    Th0 = eta + a * a * c * c - lam * lam * c * c / (s * s)
    y0 = [r0, th0, sr * np.sqrt(max(R0, 0)), sth * np.sqrt(max(Th0, 0))]

    def ev(s_, y):
        return y[0] - r_stop
    ev.terminal = True

    def ev_out(s_, y):
        return y[0] - 1e3
    ev_out.terminal = True
    sol = solve_ivp(_rhs_factory(a, lam, eta), [0, 50.0], y0, method="DOP853", rtol=rtol, atol=atol,
                    events=[ev, ev_out], dense_output=True)
    return sol


def gauss_nodes(s_end, panels, order):
    x, w = np.polynomial.legendre.leggauss(order)
    edges = np.linspace(0.0, s_end, panels + 1)
    S, W = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        S.append(0.5 * (hi - lo) * x + 0.5 * (hi + lo)); W.append(0.5 * (hi - lo) * w)
    return np.concatenate(S), np.concatenate(W)


def single_scatter_ray(r0, a, E, L, Q, sr, sth, flow, mdot0, rng, h_eps=1e-3, panels=24, order=8,
                       n_scat=256, theta_e=0.0, r_medium_out=20.0, nodes_mode="r", return_nodes=False):
    """Escaping Killing energy (per unit launched Killing energy E) from one launched ray,
    and its optical depth, to first order in tau."""
    rp, _ = K.horizons(a)
    lam, eta = L / E, Q / E ** 2
    sol = ray_path(r0, np.pi / 2, a, lam, eta, sr, sth if sth != 0 else 1.0, rp + h_eps)
    s_end = sol.t[-1]
    if sol.t_events[1].size:
        return dict(nodes=None, escaped_direct=True, tau=0.0, f=0.0, f_polar_bound=0.0, var=0.0, n_escape_samples=0,
                    n_samples=0, anomalous=0, mean_energy_ratio=1.0, s_end=float(s_end))
    S, W = gauss_nodes(s_end, panels, order)
    Y = sol.sol(S)
    r, th, vr, vth = Y
    m = K.metric_functions(r, th, a)
    # photon (E=1 normalisation) in ZAMO frame
    Ez, pz = K.constants_to_zamo(r, th, a, 1.0, lam, eta, np.sign(vr), np.sign(vth))
    beta = flow_beta(r, th, a, flow)
    ef, pf = K._boost(-beta, Ez, pz)                       # fluid frame
    kin = pf / ef[:, None]
    dtau_ds = density_coeff(r, a, mdot0) * density_factor(r, flow) * ef * m["Sigma"] * (r < r_medium_out)
    tau = float(np.sum(W * dtau_ds))
    # scattering outcomes
    kin_rep = np.repeat(kin[:, None, :], n_scat, axis=1)
    ratio, nout = scatter(kin_rep, None, rng, theta_e)     # (M, n_scat)
    rr = np.repeat(r[:, None], n_scat, 1); tt = np.repeat(th[:, None], n_scat, 1)
    bb = np.repeat(beta[:, None, :], n_scat, 1)
    E2, L2, Q2, sr2, _ = K.local_to_constants(rr.ravel(), tt.ravel(), a, nout.reshape(-1, 3),
                                             bb.reshape(-1, 3), eps=(ef[:, None] * ratio).ravel())
    esc, anom = K.classify_escape(rr.ravel(), a, E2, L2, Q2, sr2)
    gain = (E2 * esc).reshape(r.size, n_scat).mean(axis=1)    # Killing energy escaping per scattering (E=1 photon)
    # polar-accessible upper bound: escaping photons whose polar motion can reach |cos i| > mu_cap
    mu_cap = np.cos(np.radians(40.8305))
    mp = np.zeros(E2.shape)
    ok = esc & (E2 > 0)
    mp[ok] = K.mu_plus(a, L2[ok] / E2[ok], Q2[ok] / E2[ok] ** 2)
    gain_polar = (E2 * ok * (mp > mu_cap)).reshape(r.size, n_scat).mean(axis=1)
    e_esc = (E2 * esc).reshape(r.size, n_scat)
    nesc = esc.reshape(r.size, n_scat).sum(axis=1)
    f = float(np.sum(W * dtau_ds * gain))
    f_polar_bound = float(np.sum(W * dtau_ds * gain_polar))
    # variance proxy: per-node sample variance of gain
    var_gain = (E2 * esc).reshape(r.size, n_scat).var(axis=1) / n_scat
    var = float(np.sum((W * dtau_ds) ** 2 * var_gain))
    nodes = None
    if return_nodes:
        esc_m = esc.reshape(r.size, n_scat)
        nodes = dict(r=r, th=th, w=W * dtau_ds, gain=gain,
                     esc_E=E2.reshape(r.size, n_scat)[esc_m],                    # escaping Killing energies (E_in = 1)
                     esc_w=np.repeat(W * dtau_ds / n_scat, n_scat).reshape(r.size, n_scat)[esc_m])
    return dict(nodes=nodes, escaped_direct=False, tau=tau, f=f, f_polar_bound=f_polar_bound, var=var, n_escape_samples=int(nesc.sum()),
                n_samples=int(esc.size), anomalous=int(anom.sum()),
                mean_energy_ratio=float(ratio.mean()), s_end=float(s_end))
