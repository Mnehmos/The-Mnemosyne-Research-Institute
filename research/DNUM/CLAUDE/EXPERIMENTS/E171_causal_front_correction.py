"""
CLAUDE-DNUM E171 — correction of the E167 phase-transition causality criterion (PRS17 §4 / VO13 §3).

Error in CP29 (E167): v_req = R_b(t_i)/dt_tr compares a PHYSICAL radius at one instant with a coordinate time interval. In closed
FRW, ds^2 = -dt^2 + a^2 (dchi^2 + sin^2 chi dOmega^2), a radial signal moving at local speed v relative to the comoving observers has
dchi/dt = v/a. A centre-launched front at constant local speed v reaches chi_b during [t_i, t_f] iff
      v * Dchi_light >= chi_b,   Dchi_light = int_{t_i}^{t_f} dt / a(t)   (conformal-time interval)        (identity)
so v_req = chi_b / Dchi_light. The CP29 form R_b(t_i)/dt = sin(chi_b) a(t_i)/dt differs by (i) sin chi vs chi and (ii) a(t_i)/a
averaged; during contraction a(t) < a(t_i), so the CP29 value is biased high.
Transition window (as E167): t_i = first time sigma < 0.9 v, t_f = first later time sigma < 0.1 v, now located by solve_ivp EVENTS
(root-finding on the dense output), not by grid samples.
PRE-REGISTERED (written before the run):
 E171a  corrected v_req for (mu 0.3, lam 0.0045, nt 5) and (mu 0.6, lam 0.018, nt 20) at chi_b = 0.8, 1.3 matches the principal's
        0.911, 1.481, 0.848, 1.378 to within 1 % each.
 E171b  the CP29 formula evaluated with event-located times reproduces the CP29 stored values (1.319, 1.771, 1.244, 1.670) to 1 %.
 E171c  identity check: Dchi_light computed by quadrature of 1/a on the dense output agrees with an independent integration of the
        augmented ODE d(eta)/dt = 1/a to 1e-8 relative.
 E171d  (rejection criterion for the CP29 claim) if any trapped boundary has corrected v_req < 1, the CP29 statement "v_req > 1 iff
        trapped" (CL-201, test_cp29) is WITHDRAWN.
Window sensitivity (reported, no verdict): (0.99 v -> 0.01 v), (0.9 -> 0.1), (0.5 v -> bounce), and maximal causal reach
(from the turnaround at t = 0 to the bounce). The "required speed" is window-convention dependent; the convention-free statement
is whether the boundary's transition-completion event lies in the causal future of the centre's onset event.
Output: DATA/E171_causal_front_correction.json
"""
import json, os, math, sys
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
sys.path.insert(0, os.path.dirname(__file__))
from E167_phase_transition_engine import model
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
CASES = [dict(label="sustained expansion", mu=0.3, lam_f=1 / 20, nt=5.0, principal={0.8: 0.911, 1.3: 1.481}, cp29={0.8: 1.318720159521419, 1.3: 1.771314999762798}),
         dict(label="recollapsing model", mu=0.6, lam_f=1 / 20, nt=20.0, principal={0.8: 0.848, 1.3: 1.378}, cp29={0.8: 1.2435647336098634, 1.3: 1.6703656571221175})]


def collapse(mu, lam, Mc2):
    md = model(mu, lam, Mc2); v = md["v"]
    f = lambda a: md["A"](v) * md["n0"] / a**3 - md["B"] / a**6 - 3 / a**2
    ag = np.geomspace(0.05, 50, 20001); fv = np.array([f(x) for x in ag])
    i = next(i for i in range(len(ag) - 1) if fv[i] > 0 >= fv[i + 1])
    a0 = brentq(f, ag[i], ag[i + 1], xtol=1e-15)
    rhs0 = md["rhs"]
    def rhs(t, y):  # augmented with conformal time eta
        return rhs0(t, y[:4]) + [math.exp(-y[0])]
    evs = []
    for frac in (0.99, 0.9, 0.5, 0.1, 0.01):
        e = (lambda fr: (lambda t, y: y[2] - fr * v))(frac); e.direction = -1; evs.append(e)
    up = lambda t, y: y[1]; up.direction = 1; up.terminal = True
    s = solve_ivp(rhs, (0, 400), [math.log(a0), 0.0, v * (1 - 1e-9), 0.0, 0.0], method="DOP853", rtol=1e-12, atol=1e-14,
                  max_step=0.01, events=evs + [(lambda t, y: y[1] if t > 1e-6 else -1.0), up], dense_output=True)
    T = {fr: (float(s.t_events[k][0]) if len(s.t_events[k]) else None) for k, fr in enumerate((0.99, 0.9, 0.5, 0.1, 0.01))}
    tb = float(s.t_events[6][0])
    return md, s, T, tb


def dchi(s, t1, t2):
    q = quad(lambda t: math.exp(-s.sol(t)[0]), t1, t2, epsabs=1e-13, epsrel=1e-12, limit=400)[0]
    eta = s.sol(t2)[4] - s.sol(t1)[4]
    return q, eta


if __name__ == "__main__":
    out = dict(experiment="E171", cases=[])
    okA, okB, okC, withdraw = True, True, True, False
    for c in CASES:
        lam = c["mu"]**2 * c["lam_f"]; Mc2 = c["nt"] / c["mu"]**2
        md, s, T, tb = collapse(c["mu"], lam, Mc2)
        row = dict(label=c["label"], mu=c["mu"], lam=lam, Mc2=Mc2, t_events=T, t_bounce=tb, boundaries=[])
        windows = {"0.9->0.1 (E167)": (T[0.9], T[0.1]), "0.99->0.01": (T[0.99], T[0.01]), "0.5->bounce": (T[0.5], tb), "turnaround->bounce": (0.0, tb)}
        wres = {}
        for name, (t1, t2) in windows.items():
            if t1 is None or t2 is None: wres[name] = None; continue
            q, eta = dchi(s, t1, t2); okC &= abs(q / eta - 1) < 1e-8
            wres[name] = dict(t1=t1, t2=t2, dchi_light=q, dchi_eta=eta, a_t1=float(math.exp(s.sol(t1)[0])), a_t2=float(math.exp(s.sol(t2)[0])))
        row["windows"] = wres
        for chi in (0.05, 0.3, 0.8, 1.3):
            w = wres["0.9->0.1 (E167)"]
            v_corr = chi / w["dchi_light"]
            v_cp29 = math.sin(chi) * w["a_t1"] / (w["t2"] - w["t1"])
            sens = {k: (chi / x["dchi_light"] if x else None) for k, x in wres.items()}
            b = dict(chi_b=chi, v_req_corrected=v_corr, v_req_cp29_formula_events=v_cp29, sensitivity=sens)
            if chi in c["principal"]:
                b["principal"] = c["principal"][chi]; b["cp29_stored"] = c["cp29"][chi]
                okA &= abs(v_corr / c["principal"][chi] - 1) < 0.01
                okB &= abs(v_cp29 / c["cp29"][chi] - 1) < 0.01
                if v_corr < 1: withdraw = True      # chi 0.8, 1.3 were trapped before the bounce (CP29 data)
            row["boundaries"].append(b)
        out["cases"].append(row)
        print(json.dumps({k: v for k, v in row.items() if k != "windows"}, default=float)[:1500], flush=True)
        print({k: (round(x["dchi_light"], 6) if x else None) for k, x in wres.items()})
    out["verdict"] = dict(E171a=bool(okA), E171b=bool(okB), E171c=bool(okC), E171d_withdraw_CP29_claim=bool(withdraw))
    print(json.dumps(out["verdict"]))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E171_causal_front_correction.json"), "w"), indent=1, default=float)
