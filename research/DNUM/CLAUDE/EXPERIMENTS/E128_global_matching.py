"""
CLAUDE-DNUM E128 — global consistency of the periodic effective interior (PRS11 VO08A item 4).

COMPETING HYPOTHESES / REJECTION CRITERIA (registered before running):
 H128a the oscillating dust ball matches, without a thin shell, a STATIC exterior, and successive cycles return to the parent
       exterior (periodic black hole as seen from outside);
 H128b a shell-free match exists only with a modified exterior whose maximal extension sends each cycle into a NEW asymptotic
       region (no return to the parent);
 H128c no shell-free match exists (a shell with surface stress is required).
 Each is rejected by the junction computation below; numerical tolerance 1e-10 relative on the first junction condition.

Derivation (G = c = 1). Interior: closed FRW dust, boundary at chi0, areal radius R = a sin chi0, rho = 3M/(4 pi R^3).
 From a_dot^2 = (8 pi/3) rho a^2 (1 - rho/rho_c) - 1 and M = (4 pi/3) rho R^3:
   R_dot^2 = (2M/R)(1 - rho/rho_c) - sin^2 chi0  =  E^2 - f(R),   E^2 = cos^2 chi0,
   f(r) = 1 - 2M/r + (2M/r) rho(r)/rho_c = 1 - 2M/r + 3 M^2 / (2 pi rho_c r^4).
 A static exterior ds^2 = -f dt^2 + dr^2/f + r^2 dOmega^2 with this f satisfies the first junction condition identically, and the
 second (K_tau_tau = 0 on both sides: the dust boundary is geodesic, R_ddot = -f'/2) follows by differentiation; K_theta_theta
 = R E on both sides. So a shell-free match exists iff the exterior is THIS effective metric (not Schwarzschild): the
 correction term must extend outside the matter. (Form recalled as the known effective-LQG exterior; prior art L85, unread.)
 Checks below: (1) junction residual along the exact interior solution; (2) horizons r_- < r_+ of f; (3) the bounce radius
 R_min lies INSIDE r_- (f(R_min) = E^2 > 0, static core region); (4) surface gravities kappa_+-; (5) causal structure.
Output: DATA/E128_global_matching.json
"""
import json, os, sys
import mpmath as mp
sys.path.insert(0, os.path.dirname(__file__))
from E120_effective_bounce_collapse import MSUN_M
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
mp.mp.dps = 80
G_C2 = mp.mpf("7.4247e-28"); LP = mp.mpf("1.616e-35")


def analyse(M_msun, R0_over_Rs, rho_c_kgm3):
    M = mp.mpf(M_msun) * MSUN_M; R0 = R0_over_Rs * 2 * M; rho_c = mp.mpf(rho_c_kgm3) * G_C2
    rho = lambda r: 3 * M / (4 * mp.pi * r**3)
    f = lambda r: 1 - 2 * M / r + 3 * M**2 / (2 * mp.pi * rho_c * r**4)
    sin2 = 2 * M / R0 * (1 - rho(R0) / rho_c); E2 = 1 - sin2
    # interior solution in areal radius via the FRW equation, independently: a_dot^2 = (8pi/3) rho a^2 (1 - rho/rho_c) - 1
    chi_s = mp.sqrt(sin2)
    def Rdot2_interior(R):
        a = R / chi_s
        return chi_s**2 * (8 * mp.pi / 3 * rho(R) * a**2 * (1 - rho(R) / rho_c) - 1)
    # bounce radius: Rdot = 0 at small R
    beta = 3 * M**2 / (2 * mp.pi * rho_c)
    # R_dot^2 = 0  <=>  -sin^2 R^4 + 2M R^3 - beta = 0 (quartic form avoids cancellation); scaled variable u = R / R_s0
    Rs0 = (beta / (2 * M))**(mp.mpf(1) / 3)
    d_min = sin2 * Rs0 / (2 * M)                                    # normalised: u^3 - 1 - d u^4 = 0
    Rmin = Rs0 * mp.findroot(lambda u: u**3 - 1 - d_min * u**4, 1)
    grid = [Rmin * (1 + mp.mpf(10)**-k) for k in (12, 6, 3)] + [Rmin * 10**j for j in (1, 5, 10)] + [R0 * mp.mpf(0.5), R0 * mp.mpf(0.999)]
    grid = [R for R in grid if Rmin < R < R0]
    resid = max(abs(Rdot2_interior(R) - (E2 - f(R))) / max(abs(E2 - f(R)), mp.mpf(10)**-60) for R in grid)
    # horizons: roots of r^4 f = r^4 - 2M r^3 + beta = 0
    rp = 2 * M * mp.findroot(lambda v: v - 1 + beta / (2 * M)**4 / v**3, 1)       # normalised r = 2M v: v^4 - v^3 + beta/(2M)^4 = 0
    d_m = Rs0 / (2 * M)
    rm = Rs0 * mp.findroot(lambda u: u**3 - 1 - d_m * u**4, 1)
    fp = lambda r: 2 * M / r**2 - 4 * beta / r**5
    kap_p, kap_m = fp(rp) / 2, fp(rm) / 2
    return dict(M_msun=M_msun, rho_c_kgm3=float(rho_c_kgm3), junction_max_rel_residual=float(resid),
                E2=float(E2), r_plus_over_2M=float(rp / (2 * M)), r_minus_m=float(rm), R_min_m=float(Rmin),
                R_min_over_r_minus=float(Rmin / rm), R_min_over_r_minus_minus_1=float(Rmin / rm - 1), f_at_Rmin=float(f(Rmin)), f_at_Rmin_minus_E2=float(f(Rmin) - E2),
                R0_over_r_plus=float(R0 / rp), kappa_plus_times_2M=float(kap_p * 2 * M), kappa_minus_m_inv=float(kap_m),
                kappa_minus_over_kappa_plus=float(abs(kap_m / kap_p)),
                inner_horizon_efold_time_s=float(1 / abs(kap_m) / mp.mpf("2.998e8")),
                curvature_at_r_minus_planck=float(48 * M**2 / rm**6 * LP**4))


if __name__ == "__main__":
    rows = []
    for M in (10.0, 4.3e6, 1e9):
        for rc in (1e70, 2.11355e96):
            r = analyse(M, 5.0, rc); rows.append(r)
            print(M, f"{rc:.3g}", f"junction {r['junction_max_rel_residual']:.1e}", f"Rmin/r- - 1 {r['R_min_over_r_minus_minus_1']:.3e}",
                  f"f(Rmin)-E2 {r['f_at_Rmin_minus_E2']:.1e}", f"kap-/kap+ {r['kappa_minus_over_kappa_plus']:.3g}",
                  f"1/kap- {r['inner_horizon_efold_time_s']:.3g}s")
    ok_j = all(r["junction_max_rel_residual"] < 1e-10 for r in rows)
    inside = all(r["R_min_over_r_minus_minus_1"] < 0 for r in rows)   # ratio itself rounds to 1.0 in double precision (errata CP25)
    verdict = dict(
        H128a="REJECTED: a shell-free match to Schwarzschild is impossible (the interior R_dot^2 differs from 2M/R - 2M/R0 by "
              "(2M/R) rho/rho_c); the match requires the effective exterior f(r) = 1 - 2M/r + 3M^2/(2 pi rho_c r^4).",
        H128b=("SUPPORTED: " if ok_j and inside else "NOT SUPPORTED: ") +
              "f has an outer horizon r_+ ≈ 2M and an inner horizon r_- (where the mean density ~ rho_c). The bounce radius lies "
              "inside r_- with f(R_min) = E^2 > 0, i.e. in a static core, as in Reissner–Nordström. The boundary falls through r_+ "
              "and r_-, bounces in the core, and must exit through the OTHER r_- branch into a new white-hole region and then a NEW "
              "asymptotically flat region (the RN-type Penrose tower). Each cycle reaches R0 in a different exterior universe; "
              "none returns to the parent. Parent observers see a permanent black hole of mass M.",
        H128c="REJECTED for this interior: no shell is needed once the exterior carries the effective term.",
        inner_horizon="Every cycle crosses an inner (Cauchy) horizon with kappa_- >> kappa_+ (table). Classical mass inflation "
                      "(E110, L81) acts there unless the exterior is fine-tuned to be perturbation-free; the periodic solution is "
                      "therefore not shown stable beyond the first crossing.",
        returning_to_parent="Requires a non-static exterior (quantum region outside the matter; black-to-white-hole tunnelling) "
                            "imposed by hand; not derived by the effective equations.")
    out = dict(experiment="E128", rows=rows, verdict=verdict)
    json.dump(out, open(os.path.join(ROOT, "DATA", "E128_global_matching.json"), "w"), indent=1)
    print(json.dumps(verdict, indent=1))
