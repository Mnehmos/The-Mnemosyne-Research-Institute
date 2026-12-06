"""
CLAUDE-DNUM E100 — perturbation transfer operators and observational identifiability across bounce models
(Verification Order 05 item 8; PR05.5).

Backgrounds (cosmic time t, bounce at t = 0, conformal time eta = Int dt/a; all specified, not derived):
  S  stiff / massless-scalar effective LQC bounce  a = (1 + t^2)^(1/6)            (E92)
  W  wide stiff bounce                              a = (1 + (t/3)^2)^(1/6)
  R  radiation-like                                 a = (1 + t^2)^(1/4)
  M  matter-like                                    a = (1 + t^2)^(1/3)
  X  asymmetric (stiff before, radiation-like after) a = (1 + t^2)^(p(t)), p = 1/6 + (1/12)(1 + tanh t)/2
Tensor modes mu'' + (k^2 - a''/a) mu = 0 (a''/a = a_t^2 + a a_tt, exact via sympy).
A  Real transfer matrix T_k: (mu, mu')_out = T_k (mu, mu')_in from two real solutions; det T_k = Wronskian = 1 (symplectic, 2x2).
   Bogoliubov alpha_k, beta_k from adiabatic modes; |alpha|^2 - |beta|^2 = 1.
B  Identifiability from the power spectrum: for random-phase (diagonal) states n_out + 1/2 = (n_in + 1/2)(1 + 2|beta|^2).
   Given the output of (state X, bounce A), the state n_Y = (n_X + 1/2)(1 + 2|beta_A|^2)/(1 + 2|beta_B|^2) - 1/2 through bounce B
   gives the identical spectrum wherever n_Y >= 0: the pair (pre-bounce spectrum, bounce) is not identifiable from the spectrum,
   except where bounce B would overproduce from vacuum (n_Y < 0 excludes B).
C  Phase information: for a pure squeezed/coherent in-state the late-time two-point function carries cos(2 omega eta + arg(alpha beta));
   the phase arg(alpha_k beta_k) differs between bounces, so phase-coherent observables can discriminate them.
D  Vector and anisotropic modes (GR, analytic): vector modes without anisotropic stress obey v ∝ a^-2 (no propagating degree):
   transmitted with factor (a_in/a_out)^2; Bianchi-I shear sigma^2 ∝ a^-6 equals the stiff-matter scaling, so sigma^2/rho is
   inherited unchanged through a stiff bounce in this classical treatment (effective LQC corrections not modelled).
   Scalar transfer equals tensor only for model S (z ∝ a for a massless scalar); for R, M, X the matter content is unspecified.
Output: DATA/E100_transfer_operators_identifiability.json
"""
import json, os, platform
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp, cumulative_trapezoid
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E100", python=platform.python_version())
t = sp.symbols("t", real=True)
MODELS = {"S": (1 + t**2)**sp.Rational(1, 6), "W": (1 + (t / 3)**2)**sp.Rational(1, 6), "R": (1 + t**2)**sp.Rational(1, 4),
          "M": (1 + t**2)**sp.Rational(1, 3), "X": (1 + t**2)**(sp.Rational(1, 6) + sp.Rational(1, 12) * (1 + sp.tanh(t)) / 2)}

def background(a_expr):
    fa = sp.lambdify(t, a_expr, "numpy"); fat = sp.lambdify(t, sp.diff(a_expr, t), "numpy"); fatt = sp.lambdify(t, sp.diff(a_expr, t, 2), "numpy")
    tg = np.concatenate([-np.logspace(7, -4, 8000), [0.0], np.logspace(-4, 7, 8000)])
    eta = cumulative_trapezoid(1 / fa(tg), tg, initial=0.0); eta -= np.interp(0.0, tg, eta)
    V = lambda e: (lambda tt: fat(tt)**2 + fa(tt) * fatt(tt))(np.interp(e, eta, tg))
    return V, eta

def transfer(V, eta, k):
    e0 = min(max(400.0 / k, 400.0), 0.9 * min(-eta[0], eta[-1]))
    f = lambda e, y: [y[1], -(k**2 - V(e)) * y[0], y[3], -(k**2 - V(e)) * y[2]]
    s = solve_ivp(f, (-e0, e0), [1.0, 0.0, 0.0, 1.0], rtol=1e-11, atol=1e-14, method="DOP853", max_step=min(0.05, 0.2 / k))
    T = np.array([[s.y[0, -1], s.y[2, -1]], [s.y[1, -1], s.y[3, -1]]])
    w0, w1 = np.sqrt(k**2 - V(-e0)), np.sqrt(k**2 - V(e0))
    mu0 = np.exp(1j * w0 * e0) / np.sqrt(2 * w0); dmu0 = -1j * w0 * mu0
    mu, dmu = T @ np.array([mu0, dmu0])
    fp = np.exp(-1j * w1 * e0) / np.sqrt(2 * w1); dfp = -1j * w1 * fp
    W = fp * np.conj(dfp) - dfp * np.conj(fp)
    al = (mu * np.conj(dfp) - dmu * np.conj(fp)) / W; be = (dmu * fp - mu * dfp) / W
    return T, complex(al), complex(be)

ks = np.logspace(-1.5, 1.0, 21)
res = {}
for name, a_expr in MODELS.items():
    V, eta = background(a_expr)
    rows = []
    for k in ks:
        T, al, be = transfer(V, eta, k)
        rows.append(dict(k=float(k), det_T=float(np.linalg.det(T)), beta2=abs(be)**2, norm=abs(al)**2 - abs(be)**2,
                         phase_alpha_beta=float(np.angle(al * be))))
    res[name] = rows
    print(name, "max|detT-1|", max(abs(r["det_T"] - 1) for r in rows), "max|norm-1|", max(abs(r["norm"] - 1) for r in rows),
          [round(r["beta2"], 4) for r in rows[::5]])
out["A_transfer"] = {n: dict(rows=r, max_det_dev=max(abs(x["det_T"] - 1) for x in r), max_norm_dev=max(abs(x["norm"] - 1) for x in r)) for n, r in res.items()}

# ---------------- B: degeneracy construction
nX = np.array([0.5 * np.exp(-(np.log(k) - np.log(0.3))**2 / (2 * 0.3**2)) + 0.05 for k in ks])
degen = {}
for A, B in [("S", "R"), ("S", "M"), ("S", "W"), ("S", "X"), ("R", "S")]:
    bA = np.array([r["beta2"] for r in res[A]]); bB = np.array([r["beta2"] for r in res[B]])
    nout = (nX + 0.5) * (1 + 2 * bA) - 0.5
    nY = (nX + 0.5) * (1 + 2 * bA) / (1 + 2 * bB) - 0.5
    noutY = (nY + 0.5) * (1 + 2 * bB) - 0.5
    ok = nY >= 0
    degen[f"{A}->{B}"] = dict(max_spectrum_mismatch=float(np.max(np.abs(noutY - nout))), fraction_k_degenerate=float(np.mean(ok)),
                             k_excluding_B=[float(k) for k, o in zip(ks, ok) if not o])
out["B_degeneracy"] = dict(rows=degen, statement="For random-phase states, (pre-bounce spectrum, bounce) is identifiable from the output "
                           "power spectrum only through the positivity constraint n_in >= 0; otherwise exactly one function is undetermined.")
# ---------------- C: phase discriminant
ph = {n: [r["phase_alpha_beta"] for r in res[n]] for n in res}
dphase = {f"S-{n}": float(np.median(np.abs(np.angle(np.exp(1j * (np.array(ph['S']) - np.array(ph[n]))))))) for n in res if n != "S"}
out["C_phase"] = dict(median_abs_phase_difference_rad=dphase,
    note="arg(alpha beta) sets the phase of the post-bounce standing wave; phase-coherent (squeezed, non-random-phase) observables "
         "distinguish bounces when |beta| is not negligible; the power spectrum of random-phase states does not")
out["D_vector_anisotropic"] = dict(vector="v ∝ a^-2: transmitted by (a_in/a_out)^2, no mixing",
                                   shear="sigma^2 ∝ a^-6 ∝ rho_stiff: sigma^2/rho inherited unchanged (classical GR stiff phase)",
                                   scalar="equals tensor only in model S (massless scalar, z ∝ a); unspecified in R, M, X")
out["verdict"] = ("Transfer is symplectic (det T = 1) in all five bounces, so the full linear state is mathematically recoverable "
                  "if the bounce is known. From a power spectrum alone the pre-bounce spectrum and the bounce are degenerate along "
                  "one function per mode; phase-coherent observables and the vacuum-positivity bound break the degeneracy only partially. "
                  "Reversibility does not imply observational recoverability.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E100_transfer_operators_identifiability.json"), "w"), indent=1, default=float)
print(degen); print(dphase)
