"""
CLAUDE-DNUM E224 — radiation pressure on a static domain wall between degenerate, inequivalent vacua (VO17; 34-A §2).
Prior art: Romańczukiewicz 2017 (radiation pressure selecting degenerate vacua with different masses) — PRINCIPAL-REPORTED
reading; NOT read here (hosts unreachable). This is a reproduction/application in the DNUM model, not an original result.
Model: final DEG potential V(s) = (lam/4)(s^2 - v^2)^2 (1 + eta tanh^3(s/v)), lam = 0.05, v = sqrt(20), eta = 0.3.
Static kink from s = -v (x -> -inf; LIGHTER, m_L^2 = 2 lam v^2 (1 - eta tanh^3 1)) to s = +v (x -> +inf; HEAVIER, m_R^2 = ... (1 + ...)),
x(s) = ∫ ds / sqrt(2 V) (exact first integral; V >= 0). Fluctuations: -psi'' + U(x) psi = w^2 psi, U = V''(s_k(x)).
Momentum flux of a travelling wave of amplitude A: <T^xx> = A^2 k^2 / 2. Force on the wall toward +x (toward the HEAVIER side):
  left incidence (unit amplitude):  F_L = (k_L^2 (1 + |r|^2) - k_R^2 |t|^2)/2
  right incidence (unit amplitude): F_R = (k_L^2 |t'|^2 - k_R^2 (1 + |r'|^2))/2
PRE-REGISTERED (w^2/m_R^2 on a 24-point grid in [1.02, 6]; plus 6 points with m_L < w < m_R):
 E224a  flux conservation |k_L(1 - |r|^2) - k_R |t|^2| / k_L < 1e-8 and the same for right incidence.
 E224b  F_L > 0 at every w (follows from flux conservation when k_L > k_R: F_L = k_L[(k_L - k_R) + |r|^2 (k_L + k_R)]/2).
 E224c  (principal's claim) F_R > 0 at every grid w — i.e. radiation from EITHER side pushes the wall toward the heavier vacuum.
        Equivalent to |r'|^2 < (k_L - k_R)/(k_L + k_R).
 E224d  REPORTED: equal-temperature classical bath pressure P/T = ∫ dk/(2 pi) (2/w^2) F (both sides), sign and value.
 E224e  REPORTED: kink mass M_k = ∫ sqrt(2V) ds and |r|^2(w).
Output: DATA/E224_wall_scattering.json
IMPLEMENTATION NOTE (written before any result was seen): the first implementation (adaptive solve_ivp with an interpolated
potential, one w at a time) exceeded its 20-min runtime limit; replaced by a vectorised fixed-step RK4 (h = 0.005) over all w at
once. Criteria unchanged.
SECOND DEFECT (disclosed): the first vectorised run returned NaN for every row: the kink built by integrating s' = sqrt(2V)
overshot the vacuum (|s| ~ 1e104; the solve_ivp version had the same defect). Fixed by the exact quadrature kink_table(). A THIRD defect: the first kink table underflowed (tanh y -> 1), producing a STEP potential; the run
made with it (verdicts a, b, c T; P/T = 0.0495 / 0.0208) is INVALID and recorded as 'step_run'. That
NaN run's verdicts (all F, physically meaningless) are recorded as 'nan_run' in the output, not as results.
"""
import json, os, math
import numpy as np
from scipy import integrate
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
LAM, ETA = 0.05, 0.3; VEV = math.sqrt(20.0)
th1 = math.tanh(1.0)**3
mL2 = 2 * LAM * VEV**2 * (1 - ETA * th1); mR2 = 2 * LAM * VEV**2 * (1 + ETA * th1)


def V(s): return LAM / 4 * (s * s - VEV**2)**2 * (1 + ETA * np.tanh(s / VEV)**3)
def V2(s, h=1e-4): return (V(s + h) - 2 * V(s) + V(s - h)) / h**2


S0_ = None  # set below
# kink profile: dx/ds = 1/sqrt(2V), centred at s = s0 where V is max on (-v, v)
ss = np.linspace(-VEV, VEV, 400001)[1:-1]
s0 = ss[np.argmax(V(ss))]; S0_ = s0

def kink_table(Y=25.0, n=200001):
    """Exact kink from the first integral: s = v tanh(y), x(y) = ∫ v sech^2(y) / sqrt(2 V(v tanh y)) dy (finite integrand),
    centred at the potential maximum s0. Avoids the overshoot of integrating s' = sqrt(2V) past the vacuum (defect of the first
    implementation, which produced |s| ~ 1e104)."""
    y = np.linspace(-Y, Y, n); sv = VEV * np.tanh(y)
    # exact: s^2 - v^2 = -v^2 sech^2 y, so v sech^2 / sqrt(2V) = 1 / (v sqrt(lam/2) sqrt(1 + eta tanh^3(tanh y))) — bounded
    # (third defect, disclosed: the first table evaluated V(v tanh y) directly, which underflows to 0 where tanh y rounds to 1,
    #  giving x ~ 1e134 and a STEP profile instead of the kink)
    g = 1.0 / (VEV * np.sqrt(LAM / 2) * np.sqrt(1 + ETA * np.tanh(np.tanh(y))**3))
    xc = np.concatenate([[0.0], np.cumsum((g[1:] + g[:-1]) / 2 * np.diff(y))])
    xc -= np.interp(S0_, sv, xc)
    return xc, sv

def kink_x(s): return integrate.quad(lambda u: 1 / math.sqrt(2 * V(u)), s0, s, limit=400)[0]
# integrate the kink ODE s' = sqrt(2V(s)) in x from 0 both ways with high accuracy
from scipy.integrate import solve_ivp
def kink_on(xgrid):
    f = lambda x, y: [math.sqrt(max(2 * V(y[0]), 0.0))]
    fr = solve_ivp(f, (0, xgrid[-1]), [s0], dense_output=True, rtol=1e-12, atol=1e-14, method="DOP853")
    fl = solve_ivp(lambda x, y: [-math.sqrt(max(2 * V(y[0]), 0.0))], (0, -xgrid[0]), [s0], dense_output=True, rtol=1e-12, atol=1e-14, method="DOP853")
    return np.array([fr.sol(x)[0] if x >= 0 else fl.sol(-x)[0] for x in xgrid])
XL = 60.0
xs = np.linspace(-XL, XL, 24001); _xc, _sv = kink_table(); sk = np.interp(xs, _xc, _sv); U = V2(sk)
Uf = lambda x: np.interp(x, xs, U)
Mk = integrate.quad(lambda u: math.sqrt(2 * V(u)), -VEV, VEV, limit=400)[0]


def scatter_all(w2s, side, h=0.005):
    """Vectorised RK4 (all w^2 at once) on a uniform grid; U interpolated at half steps. Returns arrays (r, t)."""
    w2s = np.asarray(w2s, float)
    kL = np.sqrt(np.maximum(w2s - mL2, 0)); kR = np.sqrt(np.maximum(w2s - mR2, 0))
    if side == "L":
        x0, x1 = XL, -XL; hh = -h
        prop = w2s > mR2; kap = np.sqrt(np.maximum(mR2 - w2s, 0))
        p = np.where(prop, np.exp(1j * kR * x0), np.exp(-kap * x0) + 0j); dp = np.where(prop, 1j * kR * np.exp(1j * kR * x0), -kap * np.exp(-kap * x0) + 0j)
        k = kL
    else:
        x0, x1 = -XL, XL; hh = h
        p = np.exp(-1j * kL * x0); dp = -1j * kL * np.exp(-1j * kL * x0); k = kR
    n = int(round(abs(x1 - x0) / h)); xg = x0 + hh * np.arange(n + 1); xm = xg[:-1] + hh / 2
    Ug = Uf(xg); Um = Uf(xm)
    for i in range(n):
        f = lambda pp, dd, u: (dd, (u - w2s) * pp)
        k1 = f(p, dp, Ug[i]); k2 = f(p + hh / 2 * k1[0], dp + hh / 2 * k1[1], Um[i]); k3 = f(p + hh / 2 * k2[0], dp + hh / 2 * k2[1], Um[i])
        k4 = f(p + hh * k3[0], dp + hh * k3[1], Ug[i + 1])
        p = p + hh / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); dp = dp + hh / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
    a = (p + dp / (1j * k)) / 2 / np.exp(1j * k * x1); b = (p - dp / (1j * k)) / 2 / np.exp(-1j * k * x1)
    if side == "L":
        return b / a, 1 / a
    return a / b, 1 / b


rows = []
grid = list(np.linspace(1.02, 6.0, 24) * mR2)
below = list(np.linspace(mL2 * 1.02, mR2 * 0.98, 6))
W2 = np.array(below + grid)
rL, tL = scatter_all(W2, "L"); rR, tR = scatter_all(np.array(grid), "R")
for i, w2 in enumerate(W2):
    kL = math.sqrt(w2 - mL2); row = dict(w2=float(w2), w2_over_mR2=float(w2 / mR2), kL=kL); r, t = rL[i], tL[i]
    if w2 > mR2:
        j = i - len(below); rp, tp = rR[j], tR[j]
        kR = math.sqrt(w2 - mR2); row["kR"] = kR
        row["R_L"] = abs(r)**2; row["flux_L"] = abs(kL * (1 - abs(r)**2) - kR * abs(t)**2) / kL
        row["F_L"] = (kL**2 * (1 + abs(r)**2) - kR**2 * abs(t)**2) / 2
        row["R_R"] = abs(rp)**2; row["flux_R"] = abs(kR * (1 - abs(rp)**2) - kL * abs(tp)**2) / kR
        row["F_R"] = (kL**2 * abs(tp)**2 - kR**2 * (1 + abs(rp)**2)) / 2
        row["R_R_threshold"] = (kL - kR) / (kL + kR)
    else:
        row["R_L"] = abs(r)**2; row["flux_L"] = abs(1 - abs(r)**2); row["F_L"] = kL**2 * (1 + abs(r)**2) / 2
    rows.append(row)
G = [r_ for r_ in rows if "F_R" in r_]
# thermal pressure per T: P/T = ∫ dk/(2pi) (2/w^2) F ; dk = w dw / k
def PT(side):
    if side == "L":
        ws = [math.sqrt(r_["w2"]) for r_ in rows]; ks = [r_["kL"] for r_ in rows]; Fs = [r_["F_L"] for r_ in rows]
    else:
        ws = [math.sqrt(r_["w2"]) for r_ in G]; ks = [r_["kR"] for r_ in G]; Fs = [r_["F_R"] for r_ in G]
    return float(np.trapezoid([2 / w**2 * F / (2 * math.pi) for w, F in zip(ws, Fs)], ks))
out = dict(experiment="E224", mL2=mL2, mR2=mR2, kink_mass=Mk, rows=rows, P_over_T_left=PT("L"), P_over_T_right=PT("R"),
           P_over_T_total_truncated=PT("L") + PT("R"), note="thermal integral truncated at w^2 = 6 m_R^2 (tail ~ 1/w^2, positive in both sides at high w)")
v = dict(E224a=bool(all(r_["flux_L"] < 1e-8 for r_ in G) and all(r_["flux_R"] < 1e-8 for r_ in G)),
         E224b=bool(all(r_["F_L"] > 0 for r_ in rows)), E224c=bool(all(r_["F_R"] > 0 for r_ in G)), E224d_reported=True, E224e_reported=True)
out["verdict"] = v
out["step_run"] = dict(note="kink table underflow -> step potential; INVALID", verdicts_T=["E224a", "E224b", "E224c"], P_over_T=[0.04949878102192656, 0.020786478137260492])
out["nan_run"] = dict(note="first vectorised run: kink overshoot -> NaN everywhere; verdicts a, b, c F as code defect", E224a=False, E224b=False, E224c=False)
for r_ in G[::4]: print({k: round(val, 6) if isinstance(val, float) else val for k, val in r_.items()})
print("Mk", Mk, "P/T", out["P_over_T_left"], out["P_over_T_right"], json.dumps(v))
json.dump(out, open(os.path.join(ROOT, "DATA", "E224_wall_scattering.json"), "w"), indent=1)
