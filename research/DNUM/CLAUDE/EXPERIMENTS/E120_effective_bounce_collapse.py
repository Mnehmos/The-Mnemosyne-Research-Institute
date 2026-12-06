"""
CLAUDE-DNUM E120 (part 1) — can an effective bounce of a collapsing star form a child universe? (PRS07 VO07 E120, critical.)

Model. Homogeneous collapsing ball (Oppenheimer–Snyder interior: closed FRW dust, k = +1), starting from rest at areal radius
R0. Corrections to GR collapse are taken in the common effective form
    H^2 = (8 pi / 3) rho (1 - rho/rho_c) - 1/a^2           (G = c = 1)
which arises (i) in Einstein–Cartan gravity with a Weyssenhoff spin fluid whose spin-squared term scales as n^2 (rho_c set by
the fermion number density; dust approximation), and (ii) in loop-quantum-cosmology-type effective dynamics (rho_c ~ 0.41
rho_Planck). Both are recalled from the literature, not re-derived (PRIOR_ART L83, MISSING_SOURCES 52). rho_c is scanned.

REJECTION CRITERIA (fixed before running). A pathway counts as "child-universe formation" only if ALL hold:
 C1 bounce: the interior reaches a minimum a > 0 with finite curvature (Kretschmann bounded);
 C2 growth: after the bounce the child region reaches a maximum proper size >= 1e10 R0 (any cosmologically relevant child);
 C3 separation: the post-bounce expansion is causally separated from the parent exterior (not a white hole re-emerging into it);
 C4 energy conditions: the matter satisfies the NEC (effective-geometry violations are reported separately, not counted as
    matter violations).
Scope: homogeneous interior; no perturbations, no semiclassical stress-energy, no inner-extremal geometry (E110 covers it).
Output: DATA/E120_effective_bounce_collapse.json
"""
import json, os
import numpy as np
from scipy.integrate import solve_ivp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
MSUN_M = 1476.6                     # G M_sun / c^2 in metres
RHO_P = 5.155e96                    # Planck density kg/m^3
RHO_NUC = 2.3e17


def run(M_msun, R0_over_Rs, rho_c_kgm3, check_ode=False):
    """Units: metres, G = c = 1. adot^2 = F(a) = A/a - B/a^4 - 1 with A = (8 pi/3) C, B = A C / rho_c, C = rho a^3.
    The motion is periodic between the two positive roots of F (a0 = start at rest, a_min = bounce). Solved by roots + quadrature
    (the density ratio spans up to ~80 orders, which defeats direct integration); direct ODE integration cross-checks mild cases."""
    import mpmath as mp
    mp.mp.dps = 100
    M = mp.mpf(M_msun) * MSUN_M; R0 = R0_over_Rs * 2 * M
    G_c2 = mp.mpf("7.4247e-28")
    rho_c = mp.mpf(rho_c_kgm3) * G_c2
    rho0 = 3 * M / (4 * mp.pi * R0**3)
    a0 = 1 / mp.sqrt(8 * mp.pi / 3 * rho0 * (1 - rho0 / rho_c))
    C = rho0 * a0**3; A = 8 * mp.pi / 3 * C; B = A * C / rho_c
    F = lambda a: A / a - B / a**4 - 1
    # bounce root: a^4 F = A a^3 - B - a^4 = 0, small root ~ (B/A)^(1/3)
    amin = mp.findroot(lambda a: A * a**3 - B - a**4, (B / A)**(mp.mpf(1) / 3))
    # other roots of the quartic a^4 - A a^3 + B = 0 (to test that no turning point exceeds a0)
    roots = [complex(r) for r in mp.polyroots([1, -A, 0, 0, B], maxsteps=200, extraprec=200)]
    pos = sorted(r.real for r in roots if abs(r.imag) < 1e-20 * abs(r) and r.real > 0)
    # exact factorisation a^4 - A a^3 + B = (a - amin)(a - a0)(a^2 + s a + r) avoids cancellation near the roots:
    # adot^2 = F = (a - amin)(a0 - a)(a^2 + s a + r)/a^4. With a = amin + (a0 - amin) sin^2(th):  dt = 2 a^2 dth / sqrt(a^2 + s a + r)
    s_ = amin + a0 - A; r_ = amin * a0 * s_ / (amin + a0)
    quadratic_min = min(mp.mpf(0), *(x**2 + s_ * x + r_ for x in (amin, a0, -s_ / 2) if amin <= x <= a0))
    def integrand(th):
        a = amin + (a0 - amin) * mp.sin(th)**2
        return 2 * a**2 / mp.sqrt(a**2 + s_ * a + r_)
    brk = [0] + [mp.mpf(10)**(-e) for e in (16, 12, 8, 4, 2)] + [mp.pi / 4, mp.pi / 2]
    half = mp.quad(integrand, brk)
    tff = mp.pi / 2 * mp.sqrt(R0**3 / (2 * M))
    rho_b = C / amin**3
    add = (-A / amin**2 + 4 * B / amin**5) / 2                                    # a'' = F'(a)/2
    K = 12 * ((add / amin)**2 + (1 / amin**2)**2)                                 # FRW Kretschmann at adot = 0
    # fraction of proper time in the cycle with effective NEC violation (rho > rho_c/2  <=>  a < (2 C/rho_c)^(1/3))
    a_nec = (2 * C / rho_c)**(mp.mpf(1) / 3)
    th_nec = mp.asin(mp.sqrt((a_nec - amin) / (a0 - amin))) if a_nec > amin else mp.mpf(0)
    t_nec = mp.quad(integrand, [b for b in brk if b < th_nec] + [th_nec]) if th_nec > 0 else mp.mpf(0)
    out = dict(M_msun=M_msun, R0_over_Rs=R0_over_Rs, rho_c_kgm3=rho_c_kgm3, rho0_kgm3=float(rho0 / G_c2),
               a_min_over_a0=float(amin / a0), positive_turning_points_over_a0=[float(p / a0) for p in pos],
               a_max_after_bounce_over_a0=float(max(pos) / a0),
               rho_bounce_over_rho_c=float(rho_b / rho_c), kretschmann_bounce_m4=float(K),
               kretschmann_bounce_over_planck=float(K * mp.mpf("1.616e-35")**4),
               R_areal_min_m=float(amin * R0 / a0), cycle_period_s=float(2 * half / mp.mpf("2.998e8")),
               cycle_period_over_tff=float(2 * half / tff), GR_freefall_s=float(tff / mp.mpf("2.998e8")),
               fraction_cycle_effective_NEC_violated=float(t_nec / half),
               matter_NEC="satisfied (dust: rho >= 0, p = 0)", quadratic_factor_min=float(quadratic_min))
    out["C1_bounce"] = bool(amin > 0 and mp.isfinite(K))
    out["C2_growth"] = bool(max(pos) / a0 >= mp.mpf(10)**10)
    if check_ode:                                                                 # direct integration in (ln a, proper time)
        f = lambda a: float(F(mp.mpf(a)))
        a0f, aminf = float(a0), float(amin)
        rhs = lambda tt, y: [y[1], 0.5 * (float(-A) / y[0]**2 + 4 * float(B) / y[0]**5)]
        ev = lambda tt, y: y[1]; ev.direction = 1
        sol = solve_ivp(rhs, (0, 1.5 * float(half)), [a0f, 0.0], method="DOP853", rtol=1e-12, atol=1e-15 * a0f, events=ev)
        out["ode_check"] = dict(a_min_ode_over_root=float(sol.y_events[0][0][0] / aminf) if len(sol.y_events[0]) else None,
                                t_bounce_ode_over_quad=float(sol.t_events[0][0] / float(half)) if len(sol.t_events[0]) else None)
    return out


if __name__ == "__main__":
    rows = []
    for M in (10.0, 4.3e6, 1e9):
        for rc in (1e50, 1e70, 0.41 * RHO_P):
            r = run(M, 5.0, rc); rows.append(r)
            print(M, f"{rc:.2g}", r["C1_bounce"], f"{r['a_min_over_a0']:.3g}", r["positive_turning_points_over_a0"],
                  f"Kplanck {r['kretschmann_bounce_over_planck']:.3g}", f"period {r['cycle_period_s']:.3g} s", f"NECfrac {r['fraction_cycle_effective_NEC_violated']:.2g}")
    # cross-check of the root/quadrature solution against direct ODE integration on a mild case (rho_c = 1e3 rho0)
    rho0_10 = 3 * 10 * MSUN_M / (4 * np.pi * (10 * 10 * MSUN_M)**3) / 7.4247e-28   # rho0 for M = 10, R0 = 5 R_s
    chk = run(10.0, 5.0, 1e3 * rho0_10, check_ode=True)
    print("ODE cross-check", chk["ode_check"])
    # conversion test: at the bounce a fraction eps of the dust energy becomes radiation (energy density continuous):
    # C_m -> (1 - eps) C_m, C_r = eps C_m a_b. Next maximum: root of (8 pi/3)(C_m'/a + C_r/a^2) = 1 (rho << rho_c there).
    conv = []
    r10 = rows[2]; ab = r10["a_min_over_a0"]                          # in units of a0; C_m (8 pi/3) = a0 in these units
    for eps in (0.0, 0.01, 0.1, 0.5):
        Am, Ar = (1 - eps) * 1.0, eps * 1.0 * ab                        # a^2 - Am a - Ar = 0
        conv.append(dict(eps=eps, next_a_max_over_a0=float((Am + np.sqrt(Am**2 + 4 * Ar)) / 2)))
    print("conversion", conv)
    C1 = all(r["C1_bounce"] for r in rows); C2 = any(r["C2_growth"] for r in rows)
    amax = max(r["a_max_after_bounce_over_a0"] for r in rows)
    verdict = dict(
        C1=f"{'satisfied' if C1 else 'NOT satisfied'}: bounce with finite Kretschmann in every case scanned",
        C2=f"{'satisfied' if C2 else 'NOT satisfied'}: largest post-bounce maximum a_max/a0 = {amax:.12g} (closed interior "
           "oscillates between a_min and a0; with dust and no rest-mass or vacuum-energy creation it cannot exceed a0; converting "
           "rest mass to radiation at the bounce lowers the next maximum because radiation redshifts)",
        C3="NOT satisfied (analytic argument from the OS matching, recalled; not a computation): matched to Schwarzschild (OS), the post-bounce expansion is a white-hole region re-emerging into "
           "the SAME exterior unless a different maximal extension (new sheet) is chosen by hand; the effective equations do not "
           "select it. White holes are classically unstable to accretion (Eardley 1974, recalled, unread).",
        C4="matter NEC satisfied; the effective geometry violates the NEC near the bounce (rho > rho_c/2), as any bounce in a "
           "GR-form description must",
        overall=("REJECTED" if not (C1 and C2) else "NOT REJECTED") + " as a child-universe formation mechanism under the pre-set "
                "criteria (C2 and C3 fail). What is missing: (i) a growth mechanism (net rest-mass or vacuum-energy creation, "
                "inflation) in the child; (ii) a dynamical reason for causal separation from the parent.")
    out = dict(experiment="E120-part1", rows=rows, ode_cross_check=chk, radiation_conversion=conv, verdict=verdict,
               E110_link="Inner-extremal (kappa_- = 0) geometries: 0/7244 with rho >= 0 in the minimal family (E110), and "
                         "semiclassical instabilities reported in the literature (L81). Not re-run here.")
    json.dump(out, open(os.path.join(ROOT, "DATA", "E120_effective_bounce_collapse.json"), "w"), indent=1)
    print(json.dumps(verdict, indent=1))
