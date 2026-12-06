"""
CLAUDE-DNUM E81 — verification of DNUM Principal Research Checkpoint 01 (PR01, received 2026-12-05).

A  Constant-compactness envelope identities: M_proper = M_env/sqrt(1-C); p_t/rho = C(1+w)^2/[4(1-C)]; DEC -> k <= sqrt(C/(1-C));
   restricted bound M_p/M_env >= sqrt(1 + (ln D_env/ln q)^2). Checked by direct numerical TOV integration.
B  Radial signal time t = R2/(c N2 sqrt(1-C)) (q^(k-1)-1)/(k-1): numerical quadrature; reproduce the PR01 widget numbers
   (0.000189 s, x4.12, C = 0.941176, 4.580e-9 s) and identify the clock ratio actually used.
C  Proper mass of the E74 radial-tension configurations (CL-114): does the cost reappear as proper mass?
D  Challenge with non-constant compactness: random DEC profiles (tension allowed) tested against
       (I1)  ln D <= Int sqrt(x/(1-x)) dln m  - 1/2 ln(1 - x_max)        [local form of the PR01 bound + boundary term]
   Since sqrt(x/(1-x)) <= 1/sqrt(1-x), (I1) implies the proper-resource form  ln D <= Int dM_proper/m - 1/2 ln(1-x_max).
E  Industrial fuel/radiator numbers (PR01.4) recomputed with CP15 efficiencies.
Output: DATA/E81_principal_PR01_verification.json
"""
import json, os, platform, warnings
import numpy as np
from scipy.integrate import solve_ivp, quad
warnings.filterwarnings("ignore")
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E81", python=platform.python_version())
c, G, sig, yr, AU, Msun = 2.99792458e8, 6.67430e-11, 5.670374419e-8, 3.15576e7, 1.495978707e11, 1.98892e30

# --- A: constant-C envelope, numerical TOV (s = ln r, P = 8 pi r^2 p_r, u = 8 pi r^2 rho)
A = {}
for C in [0.5, 0.9, 16 / 17, 0.99999]:
    wmin = -1 + 2 * np.sqrt((1 - C) / C)          # DEC-saturating tension: C(1+w)^2 = 4(1-C)
    for w in [0.0, max(wmin, -0.999999), -0.5]:
        if C * (1 + w)**2 > 4 * (1 - C) * (1 + 1e-12): continue
        k = C * (1 + w) / (2 * (1 - C)); q = 10.0
        f = lambda s, y: [(C + w * C) / (2 * (1 - C)), (C * np.exp(s) / 2) / np.sqrt(1 - C), C * np.exp(s) / 2]  # lnN, dMp/ds, dm/ds
        sol = solve_ivp(f, [0, np.log(q)], [0, 0, 0], rtol=1e-12, atol=1e-14)
        lnD, Mp, Me = sol.y[:, -1]
        pt = C * (1 + w)**2 / (4 * (1 - C))
        A[f"C={C:.6f}|w={w:.6f}"] = dict(k=k, lnD_env=lnD, lnD_formula=k * np.log(q), Mp_over_Menv=Mp / Me, formula=1 / np.sqrt(1 - C),
                                        pt_over_rho=pt, DEC_ok=bool(abs(w) <= 1 and pt <= 1 + 1e-9),
                                        k_le_sqrtC=bool(k <= np.sqrt(C / (1 - C)) * (1 + 1e-12)),
                                        bound_rhs=np.sqrt(1 + (lnD / np.log(q))**2), bound_ok=bool(Mp / Me >= np.sqrt(1 + (lnD / np.log(q))**2) * (1 - 1e-10)))
out["A_constant_C"] = A

# --- B: signal time and the PR01 example
def t_signal(R2, C, k, q, N2):
    num = quad(lambda r: 1 / (N2 * (r / R2)**k * np.sqrt(1 - C)), R2 / q, R2, epsrel=1e-12)[0] / c
    form = R2 / (c * N2 * np.sqrt(1 - C)) * ((q**(k - 1) - 1) / (k - 1) if abs(k - 1) > 1e-12 else np.log(q))
    return num, form
C = 16 / 17; k = np.sqrt(C / (1 - C)); q = 10.0; R1 = 1.0; R2 = 10.0; N2 = np.sqrt(1 - C)
tn, tf = t_signal(R2, C, k, q, N2)
out["B_example"] = dict(C=C, k_DEC_saturated=k, t_numeric_s=tn, t_formula_s=tf, PR01_t_s=1.89e-4,
                        Mp_multiplier=1 / np.sqrt(1 - C), core_clock_time_s=tf * N2 / q**k, PR01_core_s=4.580e-9,
                        envelope_clock_ratio=q**k, total_clock_ratio_vs_infinity=q**k / N2,
                        note="PR01 labels this case 'clock ratio 10x'; the numbers (t, x4.12, C = 16/17, 4.58e-9 s) correspond to k = 4, "
                             "i.e. an envelope clock ratio 10^4 (4.1e4 relative to infinity). For D_env = 10 with q = 10, k = 1 and the "
                             "DEC-saturating envelope has C = 1/2, multiplier sqrt(2).")
C1 = 0.5; t1n, t1f = t_signal(R2, C1, 1.0, q, np.sqrt(1 - C1))
out["B_D10_case"] = dict(C=C1, k=1.0, Mp_multiplier=1 / np.sqrt(1 - C1), t_signal_s=t1f, t_numeric_s=t1n)

# --- C/D: general profiles with tension allowed
rng = np.random.default_rng(81)
def integ(segfun_list):
    pass
def random_profile(nseg=7):
    y = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]); s = 0.0   # x, P, lnD_bulk, 2m, Mp(x2), I1, viol, xmax
    for i in range(nseg + 1):
        last = i == nseg
        U = 0.05 + 1.5 * rng.random(); qq = rng.uniform(-1, 0.6); ds = 0.2 + 1.2 * rng.random()
        def f(t, yy, U=U, qq=qq, last=last):
            x, P = yy[0], yy[1]
            u = max(U, abs(P)) if not last else max(abs(P) * 1.0005, 1e-300)
            K = (u + P) * (x + P) / (2 * (1 - x))
            Q = (np.sign(-P) if last else qq) * u * 0.999
            dP = 2 * Q - K; viol = 0.0
            if P <= -u and dP < -(-u - 0) * 0 and dP < 0: dP = 0.0
            Qeff = (dP + K) / 2; viol = max(0.0, abs(Qeff) - u)
            r = np.exp(t); a = 1 / np.sqrt(1 - x)
            return [u - x, dP, (x + P) / (2 * (1 - x)), r * u, r * u * a, np.sqrt(x / (1 - x)) * u / max(x, 1e-12) if x > 1e-12 else 0.0, viol, 0.0]
        evx = lambda t, yy: 0.9999 - yy[0]; evx.terminal = True
        evP = lambda t, yy: abs(yy[1]) - 1e-9; evP.terminal = True; evP.direction = -1
        sol = solve_ivp(f, [s, s + (ds if not last else 40.0)], y, events=[evx] + ([evP] if last else []), rtol=1e-10, atol=1e-13, dense_output=True)
        if sol.status == 1 and sol.t_events[0].size: return None
        xs = sol.sol(np.linspace(sol.t[0], sol.t[-1], 400))[0]
        y = sol.y[:, -1].copy(); y[7] = max(y[7], xs.max()); s = sol.t[-1]
        if last and abs(y[1]) > 1e-6: return None
    return y, s
rows = []; tries = 0
while len(rows) < 200 and tries < 30000:
    tries += 1; r = random_profile()
    if r is None: continue
    y, s_end = r
    if y[6] > 1e-9: continue
    x_end = y[0]; lnD = y[2] - 0.5 * np.log(1 - x_end); M2 = y[3]; Mp2 = y[4]
    I1 = y[5] - 0.5 * np.log(1 - y[7])
    rows.append(dict(lnD=lnD, I1=I1, slack_I1=I1 - lnD, Mp_over_M=Mp2 / M2, xmax=y[7], min_P_over_u=None))
sl = np.array([r_["slack_I1"] for r_ in rows])
out["D_random_tension_profiles"] = dict(n=len(rows), I1_violations=int(np.sum(sl < -1e-7)), I1_min_slack=float(sl.min()) if len(sl) else None,
                                         max_lnD=float(max(r_["lnD"] for r_ in rows)), rows=rows[:40])

# E74 configurations: proper mass
import importlib.util
spec = importlib.util.spec_from_file_location("e74", os.path.join(ROOT, "CLAUDE", "EXPERIMENTS", "E74_dec_mass_redshift.py"))
Cc = {}
def proper_mass_e74(C, w, S):
    # re-run the E74 construction locally (same controls) with proper-mass accumulation
    eta, kk, decay, MARGIN, U = 1e-3, 40.0, 1.9, 1e-3, C + 3
    def mk(ufun, Pt):
        def f(s, y):
            x, P = y[0], y[1]; u = ufun(s, y); K = (u + P) * (x + P) / (2 * (1 - x))
            Q = np.clip((kk * (Pt - P) + K) / 2, -(1 - MARGIN) * u, (1 - MARGIN) * u)
            r = np.exp(s); return [u - x, 2 * Q - K, (x + P) / (2 * (1 - x)), r * u, r * u / np.sqrt(1 - x), np.sqrt(x / (1 - x)) * u / max(x, 1e-12)]
        return f
    TOL = dict(rtol=1e-12, atol=1e-15, method="DOP853")
    evA = lambda s, y: y[0] - C; evA.terminal = True
    s1 = solve_ivp(mk(lambda s, y: U, -C * (1 - eta)), [0, 60], [0, 0, 0, 0, 0, 0], events=evA, **TOL)
    s2 = solve_ivp(mk(lambda s, y: C, w * C), [s1.t[-1], s1.t[-1] + S], s1.y[:, -1], **TOL)
    s3 = solve_ivp(mk(lambda s, y: C, -C * (1 - eta)), [s2.t[-1], s2.t[-1] + 0.5], s2.y[:, -1], **TOL)
    def ft(s, yy):
        x, P = yy[0], yy[1]; u = -P * (1 + eta); r = np.exp(s)
        return [u - x, decay * (-P), (x + P) / (2 * (1 - x)), r * u, r * u / np.sqrt(1 - x), np.sqrt(x / (1 - x)) * u / max(x, 1e-12)]
    s4 = solve_ivp(ft, [s3.t[-1], s3.t[-1] + 30], s3.y[:, -1], **TOL)
    y = s4.y[:, -1]
    return dict(lnD=y[2] - 0.5 * np.log(1 - y[0]), twoM=y[3], Mp_over_M=y[4] / y[3], I1=y[5] - 0.5 * np.log(1 - C),
                ln_extent=s4.t[-1] * 0 + s3.t[-1])
for w in [0.0, -0.5, -0.9, -0.99, -0.995]:
    Cw = 1 / (1 + (1 + w)**2 / 3.6)
    v = proper_mass_e74(Cw, w, 1.0); v["lnD_over_MpM"] = v["lnD"] / v["Mp_over_M"]
    v["PR01_bound_with_extent"] = np.sqrt(1 + (v["lnD"] / v["ln_extent"])**2); v["ratio_to_PR01_bound"] = v["Mp_over_M"] / v["PR01_bound_with_extent"]
    Cc[f"w={w}"] = v
out["C_E74_proper_mass"] = Cc

# --- E: industrial numbers
Pu = 1e26; Pprim = Pu / 0.5; Eyr = Pprim * yr / c**2
eff = {"H fusion (0.00712)": 0.00712, "ISCO accretion a=0.998 (0.321)": 0.3209941656162, "Thorne accretion (0.308, snippet)": 0.308,
       "disk-coupled cycle (0.436)": 0.4363439435055414, "reversible cycle (0.632)": 0.6321485916941835}
E = {k: Eyr / v for k, v in eff.items()}
A_rad = Pprim / (sig * 300**4)
out["E_industry"] = dict(P_primary_W=Pprim, fuel_kg_per_yr=E, radiator_m2=A_rad, radius_AU=np.sqrt(A_rad / (4 * np.pi)) / AU,
                         PR01=dict(fusion=9.86e18, accretion=2.31e17, disk=1.61e17, reversible=1.11e17, area=4.354e23, radius_AU=1.24),
                         note="PR01's accretion figure 2.31e17 kg/yr implies eta = 0.304, not the CP15 0.321 (which gives 2.19e17); other rows reproduce.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E81_principal_PR01_verification.json"), "w"), indent=1, default=float)
for k_, v in A.items(): print(k_, {q: (round(w_, 6) if isinstance(w_, float) else w_) for q, w_ in v.items()})
print(out["B_example"]); print(out["B_D10_case"])
print({k_: v for k_, v in out["D_random_tension_profiles"].items() if k_ != "rows"})
for k_, v in Cc.items(): print(k_, v)
print(out["E_industry"])
