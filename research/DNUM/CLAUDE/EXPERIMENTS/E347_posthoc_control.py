"""CLAUDE-DNUM E347-PH2 — POST HOC (not registered). Diagnosis of E347/E347-PH: the tether thrust ∝ B(r) ∝ r⁻³ is larger at
periapsis, which pumps eccentricity (Gauss: tangential δF = −k δr gives de/dt = +k e/(n m) for k > 0); Io's forced
eccentricity then drives the craft resonantly. Remedy tested: schedule the current I(r) = I0 (r/a_Io)^(3+β), so that the
thrust ∝ r^β (β > 0 damps e at rate ≈ β F/(m n a)). Full E347 model (J2, J4, Io e = 0.0041, Europa, Ganymede), 5 yr.
"""
import json, os, math, sys
import numpy as np
from scipy.integrate import solve_ivp
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
import E342_tether_jacobi as T
import E347_fuller_dynamics as F
from E343_posthoc_trapped import theta_star


def go(args):
    acc, beta, years = args
    T.I0 = acc * T.M / (T.LT * T.B_IO)
    base = F.f
    def f(t, s):
        x, y = s[0], s[1]; r = math.hypot(x, y); k = (r / F.A_IO) ** (3 + beta)
        T_I0 = T.I0; T.I0 = T_I0 * k
        try: out = base(t, s)
        finally: T.I0 = T_I0
        return out
    th = math.radians(theta_star(acc)); lam0 = F.io_pos(0)[2] + th; r0 = F.A_IO; v = F.N_I * r0
    s0 = [r0 * math.cos(lam0), r0 * math.sin(lam0), -v * math.sin(lam0), v * math.cos(lam0), 0.0]
    def hit(t, s): xi, yi, _ = F.io_pos(t); return math.hypot(s[0] - xi, s[1] - yi) - T.R_IO
    hit.terminal = True; Tend = years * 365.25 * T.DAY
    te = np.linspace(0, Tend, 8001)       # sampled output (dense_output exhausted memory in run 2; see log)
    sol = solve_ivp(f, (0, Tend), s0, method="DOP853", rtol=1e-11, atol=1e-6, max_step=3 * 3600.0, t_eval=te, events=hit)
    tt = sol.t; Y = sol.y; r = np.hypot(Y[0], Y[1])
    lio = np.array([F.io_pos(t)[2] for t in tt]); lam = np.degrees((np.arctan2(Y[1], Y[0]) - lio + np.pi) % (2 * np.pi) - np.pi)
    dr = np.abs(r / F.A_IO - 1); late = tt > 0.8 * tt[-1]
    ok = bool(sol.t[-1] >= Tend * 0.999 and dr.max() < 0.01 and lam.min() > 0 and lam.max() < 60)
    Pel = np.polyfit(tt[late], Y[4][late], 1)[0] * T.M
    return dict(acc=acc, beta=beta, years=years, survived=ok, status=int(sol.status), message=str(sol.message), t_end_day=float(sol.t[-1] / T.DAY),
                impact=bool(len(sol.t_events[0]) > 0), nfev=int(sol.nfev), lam_min=float(lam.min()), lam_max=float(lam.max()), lam_late_mean=float(lam[late].mean()),
                max_dr=float(dr.max()), late_max_dr=float(dr[late].max()), P_el_late_kW=float(Pel / 1e3), Eel_MWh_per_t=float(Y[4][-1] * T.M / 3.6e9),
                series=dict(t_day=(tt[::40] / T.DAY).tolist(), dr=dr[::40].tolist(), lam=lam[::40].tolist()))


if __name__ == "__main__":
    import time
    jobs = [(1.835e-4, 3.0, 5), (1.835e-4, 10.0, 5), (5e-4, 3.0, 5), (5e-4, 10.0, 5), (8e-4, 10.0, 5),
            (1.835e-4, 0.0, 5), (1.835e-4, -3.0, 5),
            (1.835e-4, -2.0, 5), (1.835e-4, -1.0, 5), (1.835e-4, 1.0, 5), (1.835e-4, 2.0, 5),
            (5e-4, -3.0, 5), (5e-4, -1.0, 5), (5e-4, 0.0, 5), (5e-4, 1.0, 5), (8e-4, 0.0, 5),
            (5e-4, -2.0, 5), (8e-4, -1.0, 5), (8e-4, -2.0, 5)]
    # Jobs 2–4 (β = 3, 10 at 5e-4 / 8e-4) were stopped unfinished (>30 min each) once jobs 13–14 showed β ≥ 0 already impacts at 5e-4;
    # thrust ∝ r^β with large β becomes stiff after escape. They are recorded as not completed. Jobs 16–18 close the scan.
    # ERRATUM E-CP44-3: the original comment said "β = 0 is E347 itself". Wrong: thrust ∝ r^β, so the unscheduled E347 model is
    # β = −3 (job 6 reproduces E347 exactly). Jobs 5–6 were added after jobs 0–1 impacted Io; jobs 7–15 are a post-hoc β scan.
    # run 1 stopped at the 30-min limit; run 2 OOM (dense_output); run 3 stopped near the 2-h limit (no partial output).
    # Run 4: one job per call, cached to DATA/E347_control_jobs/<i>.json; then "collect".
    CD = os.path.join(T.ROOT, "DATA", "E347_control_jobs"); os.makedirs(CD, exist_ok=True)
    if sys.argv[1] == "job":
        for i in map(int, sys.argv[2:]):
            t0 = time.time(); r = go(jobs[i]); r["wall_s"] = time.time() - t0
            json.dump(r, open(os.path.join(CD, f"{i}.json"), "w")); print("job", i, "done", r["wall_s"], flush=True)
    else:
        res = [json.load(open(os.path.join(CD, f"{i}.json"))) for i in range(len(jobs)) if os.path.exists(os.path.join(CD, f"{i}.json"))]
        json.dump(dict(experiment="E347-PH2 (post hoc current-scheduling control)", runs=res, n_done=len(res), n_jobs=len(jobs)),
                  open(os.path.join(T.ROOT, "DATA", "E347_posthoc_control.json"), "w"), indent=1)
        for r in res: print(r["acc"], r["beta"], r["survived"], round(r["lam_min"], 1), round(r["lam_max"], 1), round(r["lam_late_mean"], 2), round(r["max_dr"], 4), round(r["late_max_dr"], 4), round(r["P_el_late_kW"], 2), round(r["wall_s"]))
