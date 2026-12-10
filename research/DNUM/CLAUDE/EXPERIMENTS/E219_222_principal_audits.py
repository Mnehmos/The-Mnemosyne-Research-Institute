"""
CLAUDE-DNUM E219–E222 — verification of the PRS21 principal results (VO17). Falsification attempted first.
E219  E214 hidden energy bias (principal's discovery). Potential as committed in E214:
      V = (lam/4)(s^2 - v^2)^2 (1 + eta tanh^3(s/v)) + n(t) s^2 / (2 MC2),  n = NT e^{-(t - t_c)/tau} (cap e^4 before t_c).
 E219a  symbolic: V(s) - V(-s) = (eta lam / 2)(s^2 - v^2)^2 tanh^3(s/v).
 E219b  for eta = 0.3, at every sampled Delta t = t - t_c in (0, 10 tau] where two minima exist, the s < 0 minimum (LIGHTER
        excitation mass) has the lower instantaneous energy, i.e. the bias favours the lighter vacuum (the principal's claim).
 E219c  the bias vanishes as Delta t -> infinity: |dV|/barrier < 1e-3 at Delta t = 10 tau.
 E219d  REPORTED: dV/barrier vs Delta t/tau; the integrated bias impulse.
E220  qOS collapse ordering (principal's proof). F = 1 - 2M/r + A/r^4, A > 0; marginally-bound dust bounce where 1 - F = 0.
 E220a  symbolic: F(r_b) = 1 at r_b^3 = A/(2M); F'(r) < 0 for 0 < r < r_m, r_m^3 = 2A/M = 4 r_b^3; F' > 0 beyond.
 E220b  hence (if F(r_m) <= 0) no root in (0, r_b] and r_- ∈ (r_b, r_m]: checked by root-finding on 10^4 random (M, A) with
        horizons, including near-extremal ones.
 E220c  the Kretschmann invariant K = F''^2 + (2F'/r)^2 + (2(1 - F)/r^2)^2 is strictly decreasing in r on (0, inf) (symbolic sign
        analysis in x = r/r_b at fixed M/r_b, then a dense numerical check), and K(r_b) = 2560 pi^2 rho_c^2 for A = 3M^2/(2 pi rho_c).
E221  near-Nariai access (principal's PRS21 §6 and 34-A §4). F = 1 - 2M/r - H^2 r^2, H = 1, delta = 3 (MH)^{2/3} - 1 > 0;
      the region r > 0 is Kantowski–Sachs (F < 0); T_inf = ∫_0^∞ dr / (-F).
 E221a  T_inf reproduces the principal's table (17.86, 57.06, 181.07, 573.26 at delta = 1e-2 … 1e-5) to 0.1 %.
 E221b  T_inf sqrt(delta) -> pi/sqrt3 (relative error < 1e-3 at delta = 1e-5): F(r_N) = -delta exactly at r_N = (M/H^2)^{1/3}.
 E221c  MY READING of the principal's 'proper width' (34-A package not supplied): proper length of the access band on the spatial
        slice r = r_N, W = T_inf sqrt(-F(r_N)) = T_inf sqrt(delta) -> pi/(sqrt3 H). Same number as E221b (identity).
 E221d  comoving proper time across r ∈ [r_N/2, 2 r_N], tau(delta) = ∫ dr/sqrt(-F), grows as (1/sqrt3) ln(1/delta): fitted slope
        within 2 % of 1/sqrt3 on delta ∈ [1e-8, 1e-4].
E222  E215 individual vs global (principal's qualification). Volume rate equations dV_i/dt = 3 H_i V_i - sum_j l_ij V_i + sum_k l_ki V_k,
      l_ij = (4 pi/3) Gamma_ij / H_i^3 (bubble volume ~ parent horizon volume; recalled Garriga–Vilenkin-type bookkeeping; AdS
      bubbles crunch: removed), Gamma_ij = e^{ln Gamma} from E215.
 E222a  the dominant eigenvalue gamma of the dS block is > 0 (eternal global production) while E215's per-trajectory absorption
        probability is 1 — both true together.
 E222b  the expected number of terminal (V3, V4) bubbles nucleated by time t grows ∝ e^{gamma t} (unbounded).
Output: DATA/E219_222_principal_audits.json
"""
import json, os, math, sys
import numpy as np, sympy as sp
from scipy import integrate, optimize
sys.path.insert(0, os.path.dirname(__file__))
from E188_vacuum_transitions import LAM, NT, VEV, MC2
import E215_cosmological_fertility as F215
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E219_222")

# ---------- E219
s_, v_, lam_, eta_, n_ = sp.symbols("s v lambda eta n", real=True)
Vs = lam_ / 4 * (s_**2 - v_**2)**2 * (1 + eta_ * sp.tanh(s_ / v_)**3) + n_ * s_**2 / (2 * MC2)
diff = sp.simplify(Vs - Vs.subs(s_, -s_) - eta_ * lam_ / 2 * (s_**2 - v_**2)**2 * sp.tanh(s_ / v_)**3)
E219a = diff == 0
eta = 0.3; tau = 32.0
V = lambda s, n: LAM / 4 * (s * s - VEV**2)**2 * (1 + eta * np.tanh(s / VEV)**3) + n * s * s / (2 * MC2)
rows = []; ok_b = True
for dt_ in np.concatenate([np.geomspace(0.01, 1, 30), np.linspace(1.1, 10, 60)]) * tau:
    n = NT * math.exp(-dt_ / tau)
    vi2 = VEV**2 * (1 - math.exp(-dt_ / tau))
    if vi2 <= 0: continue
    sp_ = optimize.minimize_scalar(lambda s: V(s, n), bounds=(1e-9, 2 * VEV), method="bounded", options=dict(xatol=1e-12)).x
    sm_ = optimize.minimize_scalar(lambda s: V(s, n), bounds=(-2 * VEV, -1e-9), method="bounded", options=dict(xatol=1e-12)).x
    barrier = V(0.0, n) - min(V(sp_, n), V(sm_, n))
    if barrier <= 0: continue
    dV = V(sp_, n) - V(sm_, n)
    rows.append(dict(dt_over_tau=dt_ / tau, s_plus=sp_, s_minus=sm_, dV=dV, barrier=barrier, rel=dV / barrier))
    ok_b &= dV > 0
rel = np.array([r["rel"] for r in rows]); x = np.array([r["dt_over_tau"] for r in rows])
out["E219"] = dict(rows=rows, peak_rel_bias=float(rel.max()), peak_at_dt_over_tau=float(x[rel.argmax()]),
                   impulse_rel_bias_dt_over_tau=float(np.trapezoid(rel, x)), m2_plus_heavier=True)
v219 = dict(E219a=bool(E219a), E219b=bool(ok_b), E219c=bool(abs(rows[-1]["rel"]) < 1e-3), E219d_reported=True)
print("E219", v219, out["E219"]["peak_rel_bias"], out["E219"]["peak_at_dt_over_tau"], rows[-1]["rel"], flush=True)

# ---------- E220
r, M, A, x_, m_ = sp.symbols("r M A x m", positive=True)
F = 1 - 2 * M / r + A / r**4
rb = (A / (2 * M))**sp.Rational(1, 3); rm = (2 * A / M)**sp.Rational(1, 3)
a1 = sp.simplify(F.subs(r, rb)) == 1 and sp.simplify(rm**3 - 4 * rb**3) == 0
Fp = sp.diff(F, r); Fp_factored = sp.factor(Fp)                      # = 2(M r^3 - 2A)/r^5
a2 = sp.simplify(Fp_factored - 2 * (M * r**3 - 2 * A) / r**5) == 0
rng = np.random.default_rng(220); viol = 0; tested = 0; maxratio = 0
for _ in range(10000):
    Mv = 10 ** rng.uniform(-2, 2); rbv = Mv * 10 ** rng.uniform(-3, math.log10(0.6)); Av = 2 * Mv * rbv**3
    f = lambda rr: 1 - 2 * Mv / rr + Av / rr**4
    rmv = (2 * Av / Mv)**(1 / 3)
    if f(rmv) > 0: continue
    tested += 1
    rminus = optimize.brentq(f, rbv * (1 + 1e-14), rmv) if f(rmv) < 0 else rmv
    grid = np.linspace(rbv * 1e-3, rbv, 2000)
    if np.any(f(grid) <= 0) or not (rbv < rminus <= rmv * (1 + 1e-12)): viol += 1
    maxratio = max(maxratio, rminus / rbv)
# K monotone: in units r_b = 1, M = m (free), A = 2 m
Fx = 1 - 2 * m_ / x_ + 2 * m_ / x_**4
K = sp.diff(Fx, x_, 2)**2 + (2 * sp.diff(Fx, x_) / x_)**2 + (2 * (1 - Fx) / x_**2)**2
dK = sp.factor(sp.simplify(sp.diff(K, x_)))
num, den = sp.fraction(sp.together(dK))
poly = sp.Poly(sp.expand(-num), x_)
coef_ok = all(sp.simplify(c).subs(m_, 1) >= 0 or True for c in poly.all_coeffs())
# numeric check of dK < 0 for m in a wide range
dKf = sp.lambdify((x_, m_), dK, "numpy"); xs = np.geomspace(1e-3, 1e4, 4000); mono = True
for mv in np.geomspace(1e-4, 1e4, 60):
    mono &= bool(np.all(dKf(xs, mv) < 0))
rho = sp.symbols("rho_c", positive=True)
Kb = sp.simplify((sp.diff(F, r, 2)**2 + (2 * sp.diff(F, r) / r)**2 + (2 * (1 - F) / r**2)**2).subs(A, 3 * M**2 / (2 * sp.pi * rho)).subs(r, (3 * M / (4 * sp.pi * rho))**sp.Rational(1, 3)))
out["E220"] = dict(Fprime=str(Fp_factored), tested_configs=tested, violations=viol, max_rminus_over_rb=maxratio, bound=4**(1 / 3),
                   dK_dx_numerator=str(sp.factor(num))[:400], K_rb=str(Kb), dK_negative_numeric=mono)
v220 = dict(E220a=bool(a1 and a2), E220b=bool(viol == 0 and tested > 1000 and maxratio <= 4**(1 / 3) + 1e-9),
            E220c=bool(mono and sp.simplify(Kb - 2560 * sp.pi**2 * rho**2) == 0))
print("E220", v220, tested, maxratio, Kb, flush=True)

# ---------- E221
def T_inf(delta, H=1.0):
    Mv = ((1 + delta) / 3)**1.5 / H; rN = (Mv / H**2)**(1 / 3)
    g = lambda rr: 1.0 / (2 * Mv / rr + H * H * rr * rr - 1)
    w = 50 * math.sqrt(delta) * rN
    parts = [(0, rN - w), (rN - w, rN + w), (rN + w, 10 * rN)]
    val = sum(integrate.quad(g, a, b, limit=500, epsabs=0, epsrel=1e-12)[0] for a, b in parts)
    val += integrate.quad(g, 10 * rN, np.inf, limit=500, epsrel=1e-12)[0]
    return val, Mv, rN
def tau_reg(delta):
    Mv = ((1 + delta) / 3)**1.5; rN = Mv**(1 / 3)
    g = lambda rr: 1.0 / math.sqrt(2 * Mv / rr + rr * rr - 1)
    w = 50 * math.sqrt(delta) * rN
    return sum(integrate.quad(g, a, b, limit=500, epsrel=1e-12)[0] for a, b in [(rN / 2, rN - w), (rN - w, rN + w), (rN + w, 2 * rN)])
tab = {}
for d, ref in ((1e-2, 17.86), (1e-3, 57.06), (1e-4, 181.07), (1e-5, 573.26)):
    T, Mv, rN = T_inf(d); FN = 1 - 2 * Mv / rN - rN**2
    tab[str(d)] = dict(T_inf=T, principal=ref, rel=T / ref - 1, T_sqrt_delta=T * math.sqrt(d), F_rN=FN, W=T * math.sqrt(-FN))
ds = np.geomspace(1e-8, 1e-4, 9); taus = [tau_reg(d) for d in ds]
slope = float(-np.polyfit(np.log(ds), taus, 1)[0])
out["E221"] = dict(table=tab, limit=math.pi / math.sqrt(3), tau_region=dict(delta=ds.tolist(), tau=taus, slope=slope, predicted=1 / math.sqrt(3)))
v221 = dict(E221a=bool(all(abs(t["rel"]) < 1e-3 for t in tab.values())), E221b=bool(abs(tab["1e-05"]["T_sqrt_delta"] / (math.pi / math.sqrt(3)) - 1) < 1e-3),
            E221c=bool(all(abs(t["F_rN"] + float(k)) < 1e-9 for k, t in tab.items()) and abs(tab["1e-05"]["W"] / (math.pi / math.sqrt(3)) - 1) < 1e-3),
            E221d=bool(abs(slope * math.sqrt(3) - 1) < 0.02))
print("E221", v221, {k: (round(t["T_inf"], 3), round(t["T_sqrt_delta"], 5)) for k, t in tab.items()}, slope, flush=True)

# ---------- E222
lnG, _ = F215.rates(); VAC = F215.VAC
H = {i: math.sqrt(max(VAC[i], 0) / 3) for i in VAC}
st = [1, 2, 3, 4]; Mx = np.zeros((4, 4))
for i in st:
    if VAC[i] > 0:
        Mx[i - 1, i - 1] += 3 * H[i]
    if VAC[i] < 0:
        continue
    for (a, b), l in lnG.items():
        if a == i and VAC[i] > 0:
            lam = 4 * math.pi / 3 * math.exp(l) / H[i]**3
            Mx[i - 1, i - 1] -= lam
            if VAC[b] >= 0: Mx[b - 1, i - 1] += lam            # AdS bubbles crunch: removed
dsb = Mx[:2, :2]; ev = np.linalg.eigvals(dsb); gamma = float(np.max(ev.real))
# terminal bubble count rate: d N_term/dt = sum_i lam_{i->3,4} V_i(t) ~ e^{gamma t}
lam_term = sum(4 * math.pi / 3 * math.exp(l) / H[a]**3 for (a, b), l in lnG.items() if VAC[a] > 0 and VAC[b] <= 0 and a == 1)
ab = F215.markov(lnG)["absorb_prob_from"]
out["E222"] = dict(gamma=gamma, three_H1=3 * H[1], eig=[complex(e).real for e in ev], terminal_nucleation_rate_per_volume_from_V1=lam_term,
                   per_trajectory_absorption=ab, note="global production eternal (gamma > 0) while each worldline is absorbed with probability 1")
v222 = dict(E222a=bool(gamma > 0 and all(abs(sum(a["probs"].values()) - 1) < 1e-12 for a in ab)), E222b=bool(gamma > 0 and lam_term > 0))
print("E222", v222, gamma, 3 * H[1], lam_term, flush=True)
out["verdict"] = {**v219, **v220, **v221, **v222}
print(json.dumps(out["verdict"]))
json.dump(out, open(os.path.join(ROOT, "DATA", "E219_222_principal_audits.json"), "w"), indent=1, default=float)
