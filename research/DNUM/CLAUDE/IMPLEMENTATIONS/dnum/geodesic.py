"""
Independent check: direct integration of Kerr null geodesics in Mino time using
the second-order (turning-point-free) form
    r''     = R'(r)/2,          theta'' = Theta'(theta)/2,
    phi'    = a(P/Delta) - a + lambda/sin^2,   t' = (r^2+a^2) P/Delta - a(a sin^2 - lambda)
with P = r^2 + a^2 - a lambda (E = 1).  Used only to cross-check the root classifier,
asymptotic inclinations, and to generate paths for transport quadrature.
"""
import numpy as np
from scipy.integrate import solve_ivp
from .kerr import horizons


def _rhs_factory(a, lam, eta):
    K = eta + (lam - a) ** 2

    def rhs(s, y):
        r, th, vr, vth = y
        D = r * r - 2 * r + a * a
        P = r * r + a * a - a * lam
        dR = 4 * r * P - (2 * r - 2) * K            # R'(r)
        c, sn = np.cos(th), np.sin(th)
        dTh = -2 * a * a * c * sn + 2 * lam * lam * c / sn ** 3   # dTheta/dtheta
        return [vr, vth, 0.5 * dR, 0.5 * dTh]
    return rhs


def integrate_ray(r0, th0, a, lam, eta, sr, sth, r_out=1.0e3, h_eps=1e-4,
                  rtol=1e-10, atol=1e-12, dense=False, s_max=1e3):
    """Return dict(fate='escape'|'capture'|'unresolved', th_final, residual, sol)."""
    rp, _ = horizons(a)
    D0 = r0 * r0 - 2 * r0 + a * a
    R0 = (r0 * r0 + a * a - a * lam) ** 2 - D0 * (eta + (lam - a) ** 2)
    c, s = np.cos(th0), np.sin(th0)
    Th0 = eta + a * a * c * c - lam * lam * c * c / (s * s)
    y0 = [r0, th0, sr * np.sqrt(max(R0, 0.0)), sth * np.sqrt(max(Th0, 0.0))]

    def ev_out(s_, y):
        return y[0] - r_out
    ev_out.terminal = True

    def ev_in(s_, y):
        return y[0] - (rp + h_eps)
    ev_in.terminal = True

    sol = solve_ivp(_rhs_factory(a, lam, eta), [0.0, s_max], y0, method="DOP853",
                    rtol=rtol, atol=atol, events=[ev_out, ev_in], dense_output=dense)
    if sol.t_events[0].size:
        fate = "escape"
    elif sol.t_events[1].size:
        fate = "capture"
    else:
        fate = "unresolved"
    r, th, vr, vth = sol.y[:, -1]
    D = r * r - 2 * r + a * a
    Rr = (r * r + a * a - a * lam) ** 2 - D * (eta + (lam - a) ** 2)
    res = abs(vr * vr - Rr) / max(1.0, (r * r + a * a) ** 2)
    return dict(fate=fate, th_final=th, residual=res, sol=sol)
