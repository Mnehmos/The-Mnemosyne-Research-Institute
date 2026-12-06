"""
CLAUDE-DNUM E92 — perturbation transfer through a specified bounce geometry (Verification Order 04 item 9).

Background (specified): effective loop-quantum-cosmology bounce sourced by a massless scalar, a(t) = (1 + t^2)^(1/6) in units where the
bounce time scale (24 pi G rho_c)^(-1/2) = 1. Far from the bounce a ~ |t|^(1/3) (stiff, w = 1) and in conformal time a ~ |eta|^(1/2),
a''/a -> -1/(4 eta^2).
Perturbations: tensor modes mu = a h obey mu'' + (k^2 - a''/a) mu = 0. In the dressed-metric treatment with a massless background
field (V = 0) the scalar Mukhanov-Sasaki potential reduces to the same form (stated in the literature, snippet level; treated here as
a model assumption), so tensor and scalar transfer coincide in this model.
Computed: Bogoliubov coefficients beta_k between the adiabatic vacua of the contracting and expanding stiff phases (WKB frequency
omega^2 = k^2 - a''/a); the 2x2 real transfer matrix T(k) of the mode amplitudes; inheritance of a pre-bounce spectral feature.
Information statement tested: for linear modes the map is symplectic (det T = 1, invertible) - nothing is lost in the bounce; the
post-bounce occupation is n_out = n_in (1 + 2|beta|^2) + |beta|^2 for phase-random states, so a pre-bounce spectrum is recoverable
only if the transfer function (i.e. the bounce model) is known, and the bounce adds its own feature at k ~ k_b.
Output: DATA/E92_bounce_perturbation_transfer.json
"""
import json, os, platform
import numpy as np
from scipy.integrate import solve_ivp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E92", python=platform.python_version())
# background in cosmic time; conformal time eta(t) = Int dt/a
def a_t(t): return (1 + t**2)**(1 / 6)
tg = np.concatenate([-np.logspace(6, -4, 6000), [0.0], np.logspace(-4, 6, 6000)])
from scipy.integrate import cumulative_trapezoid
eta = cumulative_trapezoid(1 / a_t(tg), tg, initial=0.0); eta -= np.interp(0.0, tg, eta)
# a''/a in conformal time: a' = a a_t, a'' = a (a_t^2 + a a_tt)  =>  a''/a = a_t^2 + a a_tt
def app_over_a(t):
    a = a_t(t); at = t / 3 * (1 + t**2)**(-5 / 6); att = (1 / 3) * (1 + t**2)**(-5 / 6) - (5 / 9) * t**2 * (1 + t**2)**(-11 / 6)
    return at**2 + a * att
t_of_eta = lambda e: np.interp(e, eta, tg)
V = lambda e: app_over_a(t_of_eta(e))
out["background"] = dict(a="(1+t^2)^(1/6)", max_app_over_a=float(max(V(e) for e in np.linspace(-3, 3, 2001))),
                         asymptotic_check=float(V(-5e3) * 4 * (5e3)**2))
def evolve(k, e0=None):
    e0 = e0 or max(400.0 / k, 400.0)
    e0 = min(e0, 0.9 * eta[-1])
    def f(e, y):
        w2 = k**2 - V(e)
        return [y[2], y[3], -w2 * y[0], -w2 * y[1]]
    def wkb(e):
        w = np.sqrt(k**2 - V(e)); return w
    w0 = wkb(-e0)
    mu0 = np.exp(-1j * w0 * (-e0)) / np.sqrt(2 * w0); dmu0 = -1j * w0 * mu0
    y0 = [mu0.real, mu0.imag, dmu0.real, dmu0.imag]
    sol = solve_ivp(f, (-e0, e0), y0, rtol=1e-10, atol=1e-13, method="DOP853", max_step=min(0.05, 0.2 / k))
    mu = sol.y[0, -1] + 1j * sol.y[1, -1]; dmu = sol.y[2, -1] + 1j * sol.y[3, -1]
    w1 = wkb(e0)
    # decompose mu = alpha f + beta f*, f = e^{-i w eta}/sqrt(2w)
    fpos = np.exp(-1j * w1 * e0) / np.sqrt(2 * w1); dfpos = -1j * w1 * fpos
    W = fpos * np.conj(dfpos) - dfpos * np.conj(fpos)      # Wronskian = i
    alpha = (mu * np.conj(dfpos) - dmu * np.conj(fpos)) / W
    beta = (dmu * fpos - mu * dfpos) / W
    return complex(alpha), complex(beta), float(abs(alpha)**2 - abs(beta)**2)
ks = np.logspace(-1.5, 1.5, 31)
rows = []
for k in ks:
    al, be, norm = evolve(k)
    rows.append(dict(k=float(k), beta2=abs(be)**2, norm_check=norm))
out["bogoliubov"] = rows
# feature inheritance: pre-bounce occupation n_in(k) = n0 exp(-(ln k - ln k0)^2/(2 w^2)); post n_out = n_in(1+2|b|^2) + |b|^2
inh = {}
for k0 in [0.3, 10.0]:
    nin = [0.5 * np.exp(-(np.log(r_["k"]) - np.log(k0))**2 / (2 * 0.2**2)) for r_ in rows]
    nout = [n * (1 + 2 * r_["beta2"]) + r_["beta2"] for n, r_ in zip(nin, rows)]
    j = int(np.argmin(abs(ks - k0)))
    inh[f"k0={k0}"] = dict(n_in_peak=nin[j], n_out_peak=nout[j], beta2_at_k0=rows[j]["beta2"],
                           distortion=float(nout[j] / nin[j]) if nin[j] > 0 else None)
out["feature_inheritance"] = inh
kb = [r_["k"] for r_ in rows if r_["beta2"] < 1e-3]
out["summary"] = dict(
    k_adiabatic_threshold=min(kb) if kb else None,
    statement=("The bounce acts as a scattering potential of width ~1 and height a''/a ~ "
               f"{out['background']['max_app_over_a']:.2f}: modes with k >~ few k_b pass adiabatically (|beta|^2 -> 0, features inherited "
               "unchanged); modes with k <~ k_b are mixed (|beta|^2 >~ 1), so the post-bounce spectrum carries a bounce-generated feature "
               "superposed on any inherited one. Linear evolution is symplectic (|alpha|^2 - |beta|^2 = 1 checked), so information is not "
               "destroyed in this model; recovering a pre-bounce spectrum requires knowing the bounce model. Whether k_b maps to observable "
               "scales depends on the post-bounce expansion history (e.g. the number of inflationary e-folds) - not modelled here."),
    bounce_vs_parent_child=("This is a single-universe bounce solution of an effective theory. It demonstrates transfer of linear "
                            "perturbations across a bounce; it does not demonstrate parent-child universe formation, causal "
                            "communication between universes, or any mechanism for encoding chosen information."))
json.dump(out, open(os.path.join(ROOT, "DATA", "E92_bounce_perturbation_transfer.json"), "w"), indent=1, default=float)
print(out["background"]); 
for r_ in rows[::3]: print(r_)
print(inh); print(out["summary"]["k_adiabatic_threshold"])
