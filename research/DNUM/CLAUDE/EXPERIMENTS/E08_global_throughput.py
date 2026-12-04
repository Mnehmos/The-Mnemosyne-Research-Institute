"""
CLAUDE-DNUM E08 — Global gravitational throughput (Directive 04, items 3-4).

  E08-A  Static Schwarzschild shells: numerical capture map (Class I = from past null infinity,
         Class II = horizon-trapped) vs NEON CP02 Theorem A2 closed forms; Killing power,
         radiated entropy (4/3 factor) and reservoir entropy per distant time.
  E08-B  Exact phase-space integrals for Class II rays (invariant measure dG = dOmega_L d(beta) b db,
         unit Killing energy), giving global bounds for ANY distribution of static radiators:
           fixed local temperature T : P_inf,II <= 4 pi sigma T^4 r_g^2  (J_P = 1/2 exactly)
           radiated entropy          : finite (J_S, numerical)
           rest-frame power          : log-divergent
           fixed Tolman temperature  : divergent (G_II = infinity)
         plus the measure check G_loc(x) identity against direct local counting.
  E08-C  Static-support requirement: thin test shell (Israel junction, numerical) needs
         tangential pressure / surface energy = 1/(2(x-2)); compared with material limits.
  E08-D  Tolman-temperature optimum of an inward-facing static shell with material limit T_max.
  E08-E  Kerr a = 0.998 ISCO orbiting flat radiator: per-area captured etendue by class
         (I, II, E<=0), Killing power and angular momentum carried per distant time, g range,
         recoil drift time.

Run: python3 E08_global_throughput.py [--quick]      Output: DATA/E08_global_throughput.json
"""
import json, os, sys, time, platform
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "IMPLEMENTATIONS"))
from dnum import kerr as K

QUICK = "--quick" in sys.argv
NSKY = 40000 if QUICK else 400000
SQ27 = np.sqrt(27.0)


def fib_sphere(n):
    i = np.arange(n) + 0.5
    z = 1 - 2 * i / n
    ph = np.pi * (1 + 5 ** 0.5) * i
    s = np.sqrt(1 - z * z)
    return np.stack([z, s * np.cos(ph), s * np.sin(ph)], 1)   # (r, theta, phi) orthonormal components


def classes(r, a, sky, beta):
    E, L, Q, sr, sth = K.local_to_constants(r, np.pi / 2, a, sky, beta)
    esc, an1 = K.classify_escape(r, a, E, L, Q, sr)
    back, an2 = K.classify_escape(r, a, E, L, Q, -sr)     # past fate of the same geodesic
    cap = ~esc
    c1 = cap & back & (E > 0)
    c2 = cap & ~back & (E > 0)
    neg = E <= 0
    return E, L, cap, c1, c2, neg, int(an1.sum() + an2.sum())


# ------------------------------------------------------------------ E08-A
def e08a():
    sky = fib_sphere(NSKY)
    w = 4 * np.pi / NSKY
    inward = sky[:, 0] < 0
    cosw = np.clip(-sky[:, 0], 0, None)                   # Lambert weight, inward-facing face
    cosw_out = np.clip(sky[:, 0], 0, None)
    rows = []
    for x in [2.02, 2.05, 2.1, 2.2, 2.5, 2.8, 2.99, 3.0, 3.01, 3.5, 4.0, 6.0, 10.0, 20.0, 100.0]:
        E, L, cap, c1, c2, neg, an = classes(x, 0.0, sky, np.zeros(3))
        Pi_I = float(np.sum(cosw * c1) * w); Pi_II = float(np.sum(cosw * c2) * w)
        Pi_out = float(np.sum(cosw_out * cap) * w)
        sin2psi = min(1.0, 27 * (1 - 2 / x) / x ** 2)
        g2 = 1 - 2 / x
        # analytic (NEON A2, inward face only)
        PA = 4 * x * (x - 2) if x < 3 else 108 * g2 ** 2
        Pnum = 4 * x * x * ((Pi_I + Pi_II) / np.pi) * g2           # P_inf / (pi sigma T^4 r_g^2)
        rows.append(dict(x=x, Pi_in_classI_sr=Pi_I, Pi_in_classII_sr=Pi_II,
                         Pi_in_classI_analytic_sr=float(np.pi * sin2psi),
                         Pi_in_classII_analytic_sr=float(np.pi * (1 - sin2psi)) if x < 3 else 0.0,
                         Pi_outward_face_captured_sr=Pi_out,
                         P_inf_norm_numeric=float(Pnum), P_inf_norm_NEON_A2=float(PA),
                         P_inf_norm_classI_only=float(4 * x * x * Pi_I / np.pi * g2),
                         # entropy per distant time, in units pi sigma T^3 r_g^2:
                         S_radiated_norm=float(4 / 3 * 4 * x * x * ((Pi_I + Pi_II) / np.pi) * np.sqrt(g2)),
                         S_reservoir_norm=float(4 * x * x * ((Pi_I + Pi_II) / np.pi) * np.sqrt(g2)),
                         S_NEON_A2_norm=float(108 * g2 ** 1.5 if x >= 3 else 4 * x * x * np.sqrt(g2)),
                         anomalous=an))
        print("E08-A", x, rows[-1]["P_inf_norm_numeric"], PA, Pi_II, Pi_out, flush=True)
    return dict(nsky=NSKY, rows=rows)


# ------------------------------------------------------------------ E08-B
def rt_of_b(b):
    """Turning radius (2<r<3) of a Class II ray with impact parameter b > sqrt(27)."""
    return brentq(lambda r: r ** 3 / (r - 2) - b * b, 2 + 1e-15, 3.0, xtol=1e-15)


def e08b():
    # integrals over b of b * weight(r_t(b)); analytic substitution b^2 = r^3/(r-2)
    JP_sub = quad(lambda r: 0.5 * (6 - 2 * r), 2, 3)[0]                        # g^4 weighting
    JP_b = quad(lambda b: b * (1 - 2 / rt_of_b(b)) ** 2, SQ27, np.inf, limit=400)[0]
    JS_sub = quad(lambda r: 0.5 * (6 - 2 * r) * np.sqrt(r) / np.sqrt(r - 2), 2, 3)[0]   # g^3 weighting
    JS_b = quad(lambda b: b * (1 - 2 / rt_of_b(b)) ** 1.5, SQ27, np.inf, limit=400)[0]
    # rest-frame (g^2) weighting: integrand ~ 1/(r-2) -> log divergence; show partial integrals
    Jrest = [dict(r_min=2 + d, J=quad(lambda r: 0.5 * (6 - 2 * r) * r / (r - 2), 2 + d, 3)[0])
             for d in [1e-1, 1e-2, 1e-3, 1e-4, 1e-6]]
    meas = 8 * np.pi ** 2      # dOmega_L * d(beta)
    # measure check: local inward Class II etendue at x from the b-integral vs direct counting
    mcheck = []
    for x in [2.05, 2.2, 2.5, 2.9]:
        via_b = (1 - 2 / x) * 0.5 * meas * (x ** 3 / (x - 2) - 27)
        direct = 4 * np.pi * x * x * np.pi * (1 - 27 * (1 - 2 / x) / x ** 2)
        mcheck.append(dict(x=x, G_loc_classII_via_measure=via_b, G_loc_classII_direct=direct))
    return dict(
        J_P_substitution=JP_sub, J_P_b_quadrature=JP_b,
        classII_killing_power_bound_norm=meas * JP_sub / np.pi,   # in pi sigma T^4 r_g^2 -> (sigma/pi)*8pi^2*J/(pi)
        classI_killing_power_bound_norm=108.0,
        J_S_substitution=JS_sub, J_S_b_quadrature=JS_b,
        classII_radiated_entropy_bound_norm=4 / 3 * meas * JS_sub / np.pi ** 2,
        classI_radiated_entropy_bound_norm=4 / 3 * 108.0,
        restframe_power_partial_integrals=Jrest, measure_check=mcheck)


# ------------------------------------------------------------------ E08-C
def israel_shell(x, delta=1e-7):
    """Thin static shell of radius x (units r_g = M) between interior mass 1 and exterior 1+delta.
    Returns tangential pressure / surface energy density (numerical, exact junction formulae)."""
    M1, M2 = 1.0, 1.0 + delta
    f1, f2 = 1 - 2 * M1 / x, 1 - 2 * M2 / x
    sig = (np.sqrt(f1) - np.sqrt(f2)) / (4 * np.pi * x)
    p = ((1 - M2 / x) / np.sqrt(f2) - (1 - M1 / x) / np.sqrt(f1)) / (8 * np.pi * x)
    return p / sig


def e08c():
    rows = []
    for x in [2.05, 2.1, 2.5, 3.0, 6.0, 20.0, 1e3, 1e6]:
        rows.append(dict(x=x, p_over_sigma_numeric=float(israel_shell(x)),
                         p_over_sigma_analytic=1 / (2 * (x - 2)),
                         proper_accel_c2_per_rg=float(1 / (x * x * np.sqrt(1 - 2 / x)))))
    # material: strongest known (graphene, ~130 GPa, 2200 kg/m^3): sigma_t/(rho c^2)
    mat = 130e9 / (2200 * 299792458.0 ** 2)
    return dict(rows=rows, dominant_energy_min_x=2.5, material_stress_ratio_graphene=mat,
                material_min_x=2 + 1 / (2 * mat))


# ------------------------------------------------------------------ E08-D
def tolman_shell(x, Tinf, Tmax):
    """Inward-facing static shell at x, Tolman temperature Tinf (= g T_loc), local temperature capped at Tmax.
    Returns P_inf / (pi sigma Tinf^4 r_g^2) (Class I + II, inward face)."""
    g = np.sqrt(1 - 2 / x)
    Tloc = min(Tmax, Tinf / g)
    frac = 1.0 if x < 3 else 27 * (1 - 2 / x) / x ** 2
    return 4 * x * x * frac * g * g * (Tloc / Tinf) ** 4


def e08d():
    out = []
    for R in [1.0001, 2.0, 5.0, 10.0]:
        xs = np.concatenate([np.linspace(2.0005, 3, 4000), np.geomspace(3, 1e3, 2000)])
        P = np.array([tolman_shell(x, 1.0, R) for x in xs])
        k = int(np.argmax(P))
        gs = 1 / R
        xa = 2 / (1 - gs * gs)
        out.append(dict(Tmax_over_Tinf=R, x_opt_numeric=float(xs[k]), P_opt_numeric=float(P[k]),
                        x_opt_analytic=float(xa) if xa < 3 else None,
                        P_opt_analytic=float(4 * xa * xa * R * R) if xa < 3 else 108.0,
                        p_over_sigma_needed=float(1 / (2 * (xs[k] - 2)))))
    return out


# ------------------------------------------------------------------ E08-E
def e08e():
    a = 0.998
    sky = fib_sphere(NSKY)
    w = 4 * np.pi / NSKY
    res = {}
    for frame in ["circular", "zamo"]:
        r0 = K.r_isco(a)
        beta = K.frame_velocity_circular(r0, a) if frame == "circular" else np.zeros(3)
        E, L, cap, c1, c2, neg, an = classes(r0, a, sky, beta)
        normals = fib_sphere(3000)
        Pi = np.concatenate([np.clip(normals[i:i + 100] @ sky.T, 0, None) @ (cap * w)
                             for i in range(0, len(normals), 100)])      # chunked (memory)
        k = int(np.argmax(Pi))
        cw = np.clip(sky @ normals[k], 0, None)
        Gam = float(K.clock_rate_circular(r0, a)) if frame == "circular" else float(K.metric_functions(r0, np.pi / 2, a)["alpha"])
        d = dict(frame=frame, r=float(r0), clock_rate=Gam, best_normal=normals[k].tolist(), anomalous=an)
        for lab, msk in [("captured", cap), ("classI", c1), ("classII", c2), ("negE", neg), ("escaping", ~cap)]:
            d[f"Pi_{lab}_sr"] = float(np.sum(cw * msk) * w)
            # Killing energy and axial angular momentum per unit local energy, Lambert-weighted (per unit sigma T^4/pi)
            d[f"Killing_{lab}"] = float(np.sum(cw * msk * E) * w)
            d[f"Lz_{lab}"] = float(np.sum(cw * msk * L) * w)
        pos = cap & (E > 0) & (cw > 0)
        d["g_max_captured"] = float(E[pos].max()); d["g_min_captured_positive"] = float(E[pos].min())
        d["g_mean_classI"] = float(np.sum(cw * c1 * E) / np.sum(cw * c1)) if np.any(c1 & (cw > 0)) else None
        d["g_mean_classII"] = float(np.sum(cw * c2 * E) / np.sum(cw * c2)) if np.any(c2 & (cw > 0)) else None
        # net rest-frame momentum flux of a one-sided Lambert plate (all directions): 2/3 sigma T^4 / c along normal
        T = 300.0; sig = 5.670374419e-8; c = 299792458.0
        F = 2 / 3 * sig * T ** 4 / c
        d["recoil_pressure_300K_N_m2"] = F
        v = float(np.linalg.norm(beta))
        d["orbital_speed_rel_zamo"] = v
        d["recoil_drift_time_yr_for_1kg_m2"] = float(1.0 * max(v, 1e-9) * c / F / 3.15576e7) if v > 0 else None
        res[frame] = d
        print("E08-E", frame, {k_: d[k_] for k_ in ["Pi_captured_sr", "Pi_classI_sr", "Pi_classII_sr", "Pi_negE_sr",
                                                    "Killing_captured", "g_max_captured"]}, flush=True)
    return res


# ------------------------------------------------------------------ E08-F
def e08f():
    """What the radiator SEES in its captured emission directions (Kirchhoff loading).
    The incoming photon seen in direction n travels along -n; its past fate decides whether the
    sky there is lit from infinity or comes out of the hole region (white hole in eternal Kerr;
    the exponentially redshifted collapse surface in an astrophysical hole).
    In Schwarzschild this is the time reverse of the emitted ray; in Kerr (a -> -a under t -> -t) it is not."""
    out = {}
    sky = fib_sphere(NSKY)
    w = 4 * np.pi / NSKY
    for a, frame in [(0.998, "circular"), (0.998, "zamo"), (0.0, "static_r2.5")]:
        r0 = K.r_isco(a) if a > 0 else 2.5
        beta = K.frame_velocity_circular(r0, a) if frame == "circular" else np.zeros(3)
        E, L, cap, c1, c2, neg, _ = classes(r0, a, sky, beta)
        Ei, Li, Qi, sri, _ = K.local_to_constants(r0, np.pi / 2, a, -sky, beta)
        from_inf, _ = K.classify_escape(r0, a, Ei, Li, Qi, -sri)        # incoming ray's past: infinity?
        from_inf &= Ei > 0
        d = dict(a=a, r=float(r0), frame=frame,
                 captured_sr=float(cap.sum() * w),
                 captured_but_sky_from_infinity_sr=float((cap & from_inf).sum() * w),
                 classII_sky_from_infinity_sr=float((c2 & from_inf).sum() * w),
                 negE_sky_from_infinity_sr=float((neg & from_inf).sum() * w),
                 classI_sky_from_infinity_sr=float((c1 & from_inf).sum() * w))
        out[f"{frame}|a={a}"] = d
        print("E08-F", d, flush=True)
    return out


if __name__ == "__main__":
    t0 = time.time()
    OUT = dict(experiment="E08", quick=QUICK, python=platform.python_version(), numpy=np.__version__,
               started=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
    OUT["E08-B"] = e08b(); print("E08-B", {k: v for k, v in OUT["E08-B"].items() if not isinstance(v, list)}, flush=True)
    OUT["E08-C"] = e08c(); print("E08-C", OUT["E08-C"], flush=True)
    OUT["E08-D"] = e08d(); print("E08-D", OUT["E08-D"], flush=True)
    OUT["E08-A"] = e08a()
    OUT["E08-E"] = e08e()
    OUT["E08-F"] = e08f()
    OUT["wall_s"] = time.time() - t0
    json.dump(OUT, open(os.path.join(ROOT, "DATA", "E08_global_throughput" + ("_quick" if QUICK else "") + ".json"), "w"),
              indent=1, default=float)
    print("done", OUT["wall_s"])
