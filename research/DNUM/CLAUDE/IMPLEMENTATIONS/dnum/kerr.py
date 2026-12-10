"""
CLAUDE-DNUM independent Kerr geometry and photon classification core.

Units: G = c = M = 1 (lengths in r_g = GM/c^2, times in GM/c^3).
Boyer-Lindquist coordinates, signature (-+++).

Written from first principles for CLAUDE-DNUM CP01; shares no code with the
historical CP01-CP03 archive (unavailable) or with NEON's suite.

Photon constants: E = -p_t, L = p_phi, Carter Q.  For E > 0 use
lambda = L/E, eta = Q/E^2.
  R(r)     = (r^2 + a^2 - a lambda)^2 - Delta (eta + (lambda - a)^2)
  Theta(mu)= eta - (eta + lambda^2 - a^2) mu^2 - a^2 mu^4      (times 1/(1-mu^2)),  mu = cos(theta)
"""
from __future__ import annotations

import numpy as np

# ----------------------------------------------------------------------------
# Exact analytical geometry
# ----------------------------------------------------------------------------

def horizons(a):
    s = np.sqrt(1.0 - a * a)
    return 1.0 + s, 1.0 - s


def r_isco(a, prograde=True):
    """Bardeen-Press-Teukolsky (1972) ISCO radius."""
    z1 = 1.0 + (1.0 - a * a) ** (1.0 / 3.0) * ((1.0 + a) ** (1.0 / 3.0) + (1.0 - a) ** (1.0 / 3.0))
    z2 = np.sqrt(3.0 * a * a + z1 * z1)
    sgn = -1.0 if prograde else 1.0
    return 3.0 + z2 + sgn * np.sqrt((3.0 - z1) * (3.0 + z1 + 2.0 * z2))


def r_photon_circular(a, prograde=True):
    """Equatorial circular photon orbit (BPT 1972)."""
    s = -1.0 if prograde else 1.0
    return 2.0 * (1.0 + np.cos(2.0 / 3.0 * np.arccos(s * a)))


def omega_circular(r, a, prograde=True):
    s = 1.0 if prograde else -1.0
    return s / (r ** 1.5 + s * a)


def clock_rate_circular(r, a, prograde=True):
    """d tau / dt for a circular equatorial geodesic (exact)."""
    s = 1.0 if prograde else -1.0
    return np.sqrt(r ** 1.5 - 3.0 * np.sqrt(r) + s * 2.0 * a) * r ** 0.75 / (r ** 1.5 + s * a)


def circular_E_L(r, a, prograde=True):
    """Specific energy and angular momentum of a circular equatorial geodesic (BPT)."""
    s = 1.0 if prograde else -1.0
    den = r ** 0.75 * np.sqrt(r ** 1.5 - 3.0 * np.sqrt(r) + s * 2.0 * a)
    E = (r ** 1.5 - 2.0 * np.sqrt(r) + s * a) / den
    L = s * (r * r - s * 2.0 * a * np.sqrt(r) + a * a) / den
    return E, L


def irreducible_mass(a):
    return np.sqrt((1.0 + np.sqrt(1.0 - a * a)) / 2.0)


def horizon_angular_velocity(a):
    rp, _ = horizons(a)
    return a / (rp * rp + a * a)


def metric_functions(r, th, a):
    """Return dict of BL metric functions at (r, theta)."""
    r = np.asarray(r, float)
    th = np.asarray(th, float)
    c, s = np.cos(th), np.sin(th)
    Sigma = r * r + a * a * c * c
    Delta = r * r - 2.0 * r + a * a
    A = (r * r + a * a) ** 2 - a * a * Delta * s * s
    alpha = np.sqrt(Sigma * Delta / A)          # ZAMO lapse
    omega = 2.0 * a * r / A                      # frame dragging
    e_psi = np.sqrt(A / Sigma) * s               # sqrt(g_phiphi)
    e_r = np.sqrt(Sigma / Delta)                 # sqrt(g_rr)
    e_th = np.sqrt(Sigma)                        # sqrt(g_thth)
    return dict(Sigma=Sigma, Delta=Delta, A=A, alpha=alpha, omega=omega,
                e_psi=e_psi, e_r=e_r, e_th=e_th, cos=c, sin=s)


# ----------------------------------------------------------------------------
# Local frames  <->  constants of motion
# ----------------------------------------------------------------------------

def _boost(beta, e, p):
    """Boost photon (e, p[...,3]) from a frame moving with velocity beta (relative to the
    target frame) into the target frame.  beta: (...,3)."""
    b2 = np.sum(beta * beta, axis=-1)
    g = 1.0 / np.sqrt(1.0 - b2)
    bp = np.sum(beta * p, axis=-1)
    e2 = g * (e + bp)
    with np.errstate(invalid="ignore", divide="ignore"):
        k = np.where(b2 > 0, (g - 1.0) * bp / np.where(b2 > 0, b2, 1.0), 0.0)
    p2 = p + (k + g * e)[..., None] * beta
    return e2, p2


def frame_velocity_circular(r, a, prograde=True, th=np.pi / 2):
    """Velocity (r, theta, phi components, orthonormal) of a circular orbiter
    (angular velocity of the equatorial geodesic) relative to the ZAMO."""
    m = metric_functions(r, th, a)
    Om = omega_circular(r, a, prograde)
    v = m["e_psi"] * (Om - m["omega"]) / m["alpha"]
    return np.array([0.0, 0.0, float(v)])


def local_to_constants(r, th, a, n, beta=(0.0, 0.0, 0.0), eps=1.0):
    """Photon with unit direction n (...,3; orthonormal r,theta,phi) and energy eps in a
    frame moving with velocity beta relative to the ZAMO at (r, th).
    Returns E, L, Q, sign(p_r), sign(p_theta) (BL covariant)."""
    n = np.asarray(n, float)
    beta = np.broadcast_to(np.asarray(beta, float), n.shape)
    m = metric_functions(r, th, a)
    eps = np.broadcast_to(np.asarray(eps, float), n.shape[:-1])
    Ez, pz = _boost(beta, eps, eps[..., None] * n)
    L = m["e_psi"] * pz[..., 2]
    E = m["alpha"] * Ez + m["omega"] * L
    p_r = m["e_r"] * pz[..., 0]
    # theta direction: orthonormal e_theta points toward increasing theta
    p_th = m["e_th"] * pz[..., 1]
    c, s = m["cos"], m["sin"]
    Q = p_th ** 2 + c * c * (L * L / (s * s) - a * a * E * E)
    return E, L, Q, np.sign(p_r), np.sign(p_th)


def constants_to_zamo(r, th, a, E, L, Q, sr, sth):
    """ZAMO-frame energy and orthonormal momentum of a photon with constants (E,L,Q)
    at (r, th) with radial/polar signs."""
    m = metric_functions(r, th, a)
    Ez = (E - m["omega"] * L) / m["alpha"]
    P = (r * r + a * a) * E - a * L
    Rr = P * P - m["Delta"] * (Q + (L - a * E) ** 2)
    c, s = m["cos"], m["sin"]
    Th = Q - c * c * (L * L / (s * s) - a * a * E * E)
    pr = sr * np.sqrt(np.maximum(Rr, 0.0)) / np.sqrt(m["Sigma"] * m["Delta"])
    pth = sth * np.sqrt(np.maximum(Th, 0.0)) / np.sqrt(m["Sigma"])
    pph = L / m["e_psi"]
    return Ez, np.stack([pr, pth, pph], axis=-1)


# ----------------------------------------------------------------------------
# Radial potential and escape classification
# ----------------------------------------------------------------------------

def radial_poly(a, lam, eta):
    """Coefficients (descending) of R(r) for E = 1."""
    lam = np.asarray(lam, float)
    eta = np.asarray(eta, float)
    c = a * a - a * lam
    K = eta + (lam - a) ** 2
    one = np.ones_like(lam)
    return np.stack([one, 0.0 * one, 2.0 * c - K, 2.0 * K, c * c - a * a * K], axis=-1)


def R_of_r(r, a, lam, eta):
    D = r * r - 2.0 * r + a * a
    return (r * r + a * a - a * lam) ** 2 - D * (eta + (lam - a) ** 2)


def quartic_roots(coef):
    """Batch roots of monic quartics via companion-matrix eigenvalues. coef: (N,5)."""
    N = coef.shape[0]
    C = np.zeros((N, 4, 4))
    C[:, 0, :] = -coef[:, 1:] / coef[:, :1]
    C[:, 1, 0] = C[:, 2, 1] = C[:, 3, 2] = 1.0
    return np.linalg.eigvals(C)


def classify_escape(r0, a, E, L, Q, sr, chunk=200000, rtol_imag=1e-9):
    """Vectorized escape classifier.
    Returns (escape[bool], anomalous[bool]).  Photons with E <= 0 are captured.
    Outgoing (sr>0): escape iff no real root of R in (r0, inf).
    Ingoing  (sr<0): escape iff a real root lies in (r_+, r0) and none in (r0, inf).
    anomalous flags rays with real roots on both sides of r0 (would be bound; should
    never occur for photons outside the horizon)."""
    E = np.asarray(E, float); L = np.asarray(L, float); Q = np.asarray(Q, float)
    sr = np.broadcast_to(np.asarray(sr, float), E.shape)
    r0 = np.broadcast_to(np.asarray(r0, float), E.shape)
    rp, _ = horizons(a)
    esc = np.zeros(E.shape, bool)
    anom = np.zeros(E.shape, bool)
    idx = np.nonzero(E > 0)[0]
    for k in range(0, idx.size, chunk):
        ii = idx[k:k + chunk]
        lam = L[ii] / E[ii]
        eta = Q[ii] / E[ii] ** 2
        roots = quartic_roots(radial_poly(a, lam, eta))
        real = np.abs(roots.imag) <= rtol_imag * (1.0 + np.abs(roots.real))
        rr = np.where(real, roots.real, np.nan)
        r0b = r0[ii][:, None]
        above = np.any(rr > r0b, axis=-1)
        between = np.any((rr > rp) & (rr < r0b), axis=-1)
        out = sr[ii] > 0
        esc[ii] = np.where(out, ~above, between & ~above)
        anom[ii] = between & above
    return esc, anom


def mu_plus(a, lam, eta):
    """Largest |cos theta| reachable on the photon's polar motion."""
    lam = np.asarray(lam, float); eta = np.asarray(eta, float)
    b = eta + lam * lam - a * a
    if a == 0:
        return np.sqrt(np.clip(eta / (eta + lam * lam), 0, 1))
    disc = np.sqrt(b * b + 4.0 * a * a * eta)
    return np.sqrt(np.clip((-b + disc) / (2.0 * a * a), 0.0, 1.0))


# ----------------------------------------------------------------------------
# Direction sampling
# ----------------------------------------------------------------------------

def isotropic_dirs(n, rng):
    """Uniform on the sphere; columns (r, theta, phi)."""
    v = rng.normal(size=(n, 3))
    return v / np.linalg.norm(v, axis=1, keepdims=True)


def cone_dirs(n, axis, half_angle, rng, lambertian=False):
    """Uniform (or cosine-weighted about the axis) directions inside a cone."""
    axis = np.asarray(axis, float); axis = axis / np.linalg.norm(axis)
    u = rng.random(n)
    if lambertian:
        ct = np.sqrt(1.0 - u * np.sin(half_angle) ** 2)
    else:
        ct = 1.0 - u * (1.0 - np.cos(half_angle))
    st = np.sqrt(1.0 - ct * ct)
    ph = 2 * np.pi * rng.random(n)
    t1 = np.cross(axis, [0.0, 1.0, 0.0] if abs(axis[1]) < 0.9 else [1.0, 0.0, 0.0])
    t1 /= np.linalg.norm(t1)
    t2 = np.cross(axis, t1)
    return ct[:, None] * axis + (st * np.cos(ph))[:, None] * t1 + (st * np.sin(ph))[:, None] * t2


def lambert_hemisphere(n, normal, rng):
    return cone_dirs(n, normal, np.pi / 2, rng, lambertian=True)
