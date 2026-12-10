"""
CLAUDE-DNUM E229–E231 POST HOC (written after the registered run: E230a F, E230b F, E231c F). Registered verdicts unchanged.
Diagnosis: all three failures are convergence-rate misjudgements in MY tolerances, not disagreements with the claims.
 P1 (E230a) 3D: adding the standard next high-T term (recalled: thermal bosonic J_B expansion, ln a_b = 2 ln 4π - 2γ_E + 3/2)
    ΔP = (m_H²-m_L²)T²/24 - (m_H³-m_L³)T/(12π) + [m_L⁴ ln(m_L²/(a_b T²)) - m_H⁴ ln(m_H²/(a_b T²))]/(64π²)
    gives relative residual < 1e-3 for T ≥ 5.
 P2 (E230b) 1D: |ΔP/T - (m_H-m_L)/2| decreases like ln T / T: residual < 1e-2 at T = 1000 and (residual·T/ln T) varies < 30 %
    between T = 1e3 and 1e4.
 P3 (E231c) P34-A3 limit: T_remaining√δ → π/(2√3H): relative error < 1e-3 at δ = 1e-8 and decreasing monotonically with δ.
DEFECT (disclosed): the first post hoc run used UNSORTED quadrature split points (double-counted [T, 5m] when T < 5m),
giving negative dP at T = 2, 5 and P1 F; recorded as posthoc_first_run_P1 = False. Fixed by sorting; criteria unchanged.
Output: merged into DATA/E229_231_thermal_and_errata.json under "posthoc".
"""
import json, os, math
import numpy as np
from scipy import integrate
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
fn = os.path.join(ROOT, "DATA", "E229_231_thermal_and_errata.json"); d = json.load(open(fn))
mL, mH = d["E229"]["mL"], d["E229"]["mH"]
def P(dim, m, T):
    if dim == 1: f = lambda k: math.log(-math.expm1(-math.sqrt(k * k + m * m) / T)) / math.pi
    else: f = lambda k: k * k * math.log(-math.expm1(-math.sqrt(k * k + m * m) / T)) / (2 * math.pi**2)
    pts = sorted({0, m, 5 * m, T, 10 * T, 60 * T + 60 * m})
    return -T * sum(integrate.quad(f, a, b, limit=400, epsabs=0, epsrel=1e-13)[0] for a, b in zip(pts[:-1], pts[1:]) if b > a)
lnab = 2 * math.log(4 * math.pi) - 2 * 0.5772156649015329 + 1.5
def three(T):
    return ((mH**2 - mL**2) * T * T / 24 - (mH**3 - mL**3) * T / (12 * math.pi)
            + (mL**4 * (math.log(mL**2 / T**2) - lnab) - mH**4 * (math.log(mH**2 / T**2) - lnab)) / (64 * math.pi**2))
r3 = [dict(T=T, dP=P(3, mL, T) - P(3, mH, T), three_term=three(T)) for T in (2, 5, 10, 20, 100)]
for r in r3: r["rel"] = (r["dP"] - r["three_term"]) / r["dP"]
P1 = all(abs(r["rel"]) < 1e-3 for r in r3 if r["T"] >= 5)
r1 = []
for T in (100, 1000, 10000):
    dp = P(1, mL, T) - P(1, mH, T); res = abs(dp / T - (mH - mL) / 2); r1.append(dict(T=T, dP_over_T=dp / T, residual=res, scaled=res * T / math.log(T)))
P2 = r1[1]["residual"] < 1e-2 and abs(r1[2]["scaled"] / r1[1]["scaled"] - 1) < 0.3
bt = d["E231"]["table"]; tgt = math.pi / (2 * math.sqrt(3))
errs = [abs(b["T_remaining_sqrt_delta"] - tgt) / tgt for b in bt]
P3 = errs[-1] < 1e-3 and all(e2 <= e1 for e1, e2 in zip(errs, errs[1:]))
d["posthoc"] = dict(P1_3D_three_term=r3, P2_1D=r1, P3_errors=errs, verdict=dict(P1=P1, P2=P2, P3=P3))
d["verdict"].update(posthoc_first_run_P1=False, posthoc_P1=P1, posthoc_P2=P2, posthoc_P3=P3)
json.dump(d, open(fn, "w"), indent=1, default=float); print(json.dumps(d["posthoc"], default=float, indent=0)[:1800])
