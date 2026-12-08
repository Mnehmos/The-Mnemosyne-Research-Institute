#!/usr/bin/env python3
"""E306-PH1 (POST HOC, not registered). Registered control (ii) replaced φ by RADIATION, which expands more slowly
than the oscillating φ (matter-like on average), so the χ modes redshift less and the load collects more; that
confounds the E306e test. Here the control is a smooth DUST fluid (w = 0) of the same initial ρ: it has the same
mean expansion law as φ but no oscillation. Paired by seed. Output: DATA/E306_posthoc_dust_control.json"""
import json, math
import numpy as np
from scipy.integrate import solve_ivp
import E306_backreacting_frw_engine as M

NK, K = M.NK, M.K


def run_dust(phi0, gam, seed):
    x0, xd0 = M.seed_modes(seed)
    rc0, _ = M.rho_p_chi(1.0, x0, xd0)
    r0 = 0.5 * phi0 ** 2

    def f(t, y):
        a, ad = y[0], y[1]
        x, xd = y[2:2 + NK], y[2 + NK:2 + 2 * NK]
        H = ad / a
        rL = y[2 + 2 * NK] / a ** 4
        rc, pc = M.rho_p_chi(a, x, xd)
        rho, p = r0 / a ** 3 + rc + rL, pc + rL / 3
        diss = gam * np.sum(xd * xd)
        return np.concatenate([[ad, -a * (rho + 3 * p) / 6], xd, -3 * H * xd - (K / a) ** 2 * x - gam * xd,
                               [a ** 4 * diss, a ** 3 * diss]])
    y0 = np.concatenate([[1.0, math.sqrt((r0 + rc0) / 3)], x0, xd0, [0.0, 0.0]])
    s = solve_ivp(f, (0, M.TEND), y0, method="DOP853", rtol=M.RTOL, atol=M.ATOL)
    assert s.success
    return float(s.y[-1, -1]), float(s.y[0, -1])


def main():
    sc = json.load(open("../../DATA/E306_backreacting_frw.json"))["runs"]["sc"]
    rows = []
    for p in M.PHI0:
        for g in M.GAM[1:]:
            d_osc = np.array([r["D"] for r in sorted(sc, key=lambda r: r["seed"]) if r["phi0"] == p and r["gam"] == g])
            dd = [run_dust(p, g, s) for s in M.SEEDS]
            d_dust = np.array([x[0] for x in dd])
            dif = d_osc - d_dust
            se = dif.std(ddof=1) / 2
            rows.append(dict(phi0=p, gam=g, D_osc=d_osc.mean(), D_dust=d_dust.mean(), rel=float(dif.mean() / d_dust.mean()),
                             z=float(dif.mean() / se), a_end_dust=dd[0][1]))
            print(rows[-1], flush=True)
    json.dump(dict(experiment="E306-PH1", label="POST HOC", rows=rows), open("../../DATA/E306_posthoc_dust_control.json", "w"), indent=1)


if __name__ == "__main__":
    main()
