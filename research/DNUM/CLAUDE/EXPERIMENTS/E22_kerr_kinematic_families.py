"""
CLAUDE-DNUM E22 — NEON CP05 V05-A: Kerr kinematic families K1, K2, K3 (a* = 0.998 unless stated).

g := (Killing energy at infinity) / (photon energy in the emitter frame) = E returned by classes() for unit local energy.

E22-A  K1 (prograde circular equatorial geodesics, r >= r_ISCO): sup of g over CAPTURED rays vs r, split into Class I,
       Class II (E>0) and E<=0.  Tests NEON Conjecture K1: g <= 1 on every captured ray.
E22-B  K2 (retrograde circular equatorial geodesics, r >= r_ISCO,retro): same quantities.  Inclined spherical orbits: not run.
E22-C  K3 (powered emitters with Lorentz factor gamma relative to the ZAMO): sup of g_ZAMO over captured rays vs r.
       For an emitter boosted along a ray, g = g_ZAMO * gamma (1 + beta) exactly, so sup g = gamma(1+beta) sup g_ZAMO.
E22-D  Per-area rates for a one-sided plate with the best normal (300 trial normals): captured Killing power per unit
       proper area per unit PROPER time (E17 convention) and per unit DISTANT time (x dtau/dt), and captured entropy.
E22-E  Spin dependence of the Class I ceiling 4 sigma T^4 <A_shadow>(a) and its entropy analogue.
g_max refinement: the 40 captured directions with largest g are re-sampled in a cone of 3 grid spacings (4,000 rays each).
Output: DATA/E22_kerr_kinematic_families.json
"""
import json, os, sys, platform, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "IMPLEMENTATIONS")); sys.path.insert(0, HERE)
from dnum import kerr as K
from E08_global_throughput import fib_sphere, classes

A = 0.998
NSKY = 60000
rng = np.random.default_rng(22)
sky = fib_sphere(NSKY); W = 4 * np.pi / NSKY
normals = fib_sphere(300)
spacing = np.sqrt(4 * np.pi / NSKY)


def cone(axis, half, n):
    axis = axis / np.linalg.norm(axis)
    t = np.array([0, 0, 1.0]) if abs(axis[2]) < 0.9 else np.array([1.0, 0, 0])
    e1 = np.cross(axis, t); e1 /= np.linalg.norm(e1); e2 = np.cross(axis, e1)
    mu = 1 - rng.random(n) * (1 - np.cos(half)); ph = 2 * np.pi * rng.random(n); s = np.sqrt(1 - mu * mu)
    return mu[:, None] * axis + (s * np.cos(ph))[:, None] * e1 + (s * np.sin(ph))[:, None] * e2


def gsup(r, beta, mask_fn):
    """max g over rays selected by mask_fn(E, cap, c1, c2, neg), with local refinement."""
    E, L, cap, c1, c2, neg, an = classes(r, A, sky, beta)
    m = mask_fn(E, cap, c1, c2, neg)
    if not m.any():
        return None
    best = float(E[m].max())
    idx = np.argsort(np.where(m, E, -np.inf))[-40:]
    for i in idx:
        d = cone(sky[i], 3 * spacing, 4000)
        E2, L2, cap2, a1, a2, ng, _ = classes(r, A, d, beta)
        m2 = mask_fn(E2, cap2, a1, a2, ng)
        if m2.any():
            best = max(best, float(E2[m2].max()))
    return best


SEL = dict(captured=lambda E, cap, c1, c2, neg: cap,
           classI=lambda E, cap, c1, c2, neg: c1,
           classII=lambda E, cap, c1, c2, neg: c2)


def family_row(r, beta, Gam):
    E, L, cap, c1, c2, neg, an = classes(r, A, sky, beta)
    row = dict(r=float(r), dtau_dt=float(Gam), anomalous=an,
               frac_captured=float(cap.mean()), frac_classI=float(c1.mean()), frac_classII=float(c2.mean()),
               frac_negE=float(neg.mean()))
    for k, f in SEL.items():
        row[f"g_max_{k}"] = gsup(r, beta, f)
    # best plate (one-sided Lambert), captured projected solid angle and captured Killing energy
    Pi = np.concatenate([np.clip(normals[i:i + 100] @ sky.T, 0, None) @ (cap * W) for i in range(0, len(normals), 100)])
    k = int(np.argmax(Pi)); cw = np.clip(sky @ normals[k], 0, None)
    row["plate_Pi_captured"] = float(np.sum(cw * cap) * W)
    row["plate_E_captured_per_proper_time"] = float(np.sum(cw * cap * E) * W)            # (sigma T^4/pi) per unit proper area
    row["plate_E_captured_per_distant_time"] = row["plate_E_captured_per_proper_time"] * Gam
    row["plate_E_classI_per_distant_time"] = float(np.sum(cw * c1 * E) * W) * Gam
    row["plate_E_classII_per_distant_time"] = float(np.sum(cw * c2 * E) * W) * Gam
    row["plate_E_negE_per_distant_time"] = float(np.sum(cw * neg * E) * W) * Gam
    # entropy: radiated entropy is a count, so per distant time = Gamma x proper rate; units (4/3) sigma T^3 / pi
    row["plate_S_captured_per_distant_time"] = row["plate_Pi_captured"] * Gam
    return row


t0 = time.time()
out = dict(experiment="E22", python=platform.python_version(), numpy=np.__version__, a=A, NSKY=NSKY)
ri = K.r_isco(A, True); rr = K.r_isco(A, False)
out["r_isco_pro"], out["r_isco_retro"] = float(ri), float(rr)
out["r_ph_pro"], out["r_ph_retro"] = float(K.r_photon_circular(A, True)), float(K.r_photon_circular(A, False))

K1 = []
for r in [ri, 1.27, 1.3, 1.4, 1.5, 1.75, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 6.0, 8.0, 10.0, 15.0, 20.0, 50.0, 100.0]:
    K1.append(family_row(r, K.frame_velocity_circular(r, A, True), K.clock_rate_circular(r, A, True)))
    print("K1", {k: (round(v, 5) if isinstance(v, float) else v) for k, v in K1[-1].items() if k.startswith(("r", "g_max", "plate_E_captured"))}, round(time.time() - t0), flush=True)
out["K1"] = K1

K2 = []
for r in [rr, 10.0, 12.0, 15.0, 20.0, 30.0, 50.0, 100.0]:
    K2.append(family_row(r, K.frame_velocity_circular(r, A, False), K.clock_rate_circular(r, A, False)))
    print("K2", {k: (round(v, 5) if isinstance(v, float) else v) for k, v in K2[-1].items() if k.startswith(("r", "g_max", "plate_E_captured"))}, round(time.time() - t0), flush=True)
out["K2_retro"] = K2

K3 = []
for r in [1.08, 1.15, ri, 1.5, 2.0, 3.0, 4.0, 6.0, 10.0, 20.0, 100.0]:
    al = K.metric_functions(r, np.pi / 2, A)["alpha"]
    K3.append(family_row(r, np.zeros(3), float(al)))
    print("K3/ZAMO", {k: (round(v, 5) if isinstance(v, float) else v) for k, v in K3[-1].items() if k.startswith(("r", "g_max"))}, round(time.time() - t0), flush=True)
out["K3_ZAMO"] = K3


# E22-E spin dependence of Class I ceiling (Bardeen shadow, inclination average) -- same method as E13-E
def shadow_area(a, th, n=40000):
    if a == 0:
        return 27 * np.pi
    r1 = 2 * (1 + np.cos(2 / 3 * np.arccos(-a))); r2 = 2 * (1 + np.cos(2 / 3 * np.arccos(a)))
    r = np.linspace(r1, r2, n)
    xi = -(r ** 3 - 3 * r ** 2 + a * a * r + a * a) / (a * (r - 1))
    eta = r ** 3 * (4 * a * a - r * (r - 3) ** 2) / (a * a * (r - 1) ** 2)
    al = -xi / np.sin(th); b2 = eta + a * a * np.cos(th) ** 2 - xi ** 2 / np.tan(th) ** 2
    ok = b2 >= 0; al, be = al[ok], np.sqrt(b2[ok]); o = np.argsort(al)
    return 2 * np.trapezoid(be[o], al[o])


spin = {}
for a in [0.0, 0.1, 0.3, 0.5, 0.7, 0.9, 0.95, 0.99, 0.998, 0.9999]:
    ths = np.linspace(1e-3, np.pi / 2, 721)
    ar = np.array([shadow_area(a, t) for t in ths])
    avg = np.trapezoid(ar * np.sin(ths), ths) / np.trapezoid(np.sin(ths), ths)
    spin[str(a)] = dict(A_avg=float(avg), classI_power_ceiling_pi=float(4 * avg / np.pi),
                        classI_entropy_ceiling_pi=float(4 / 3 * 4 * avg / np.pi))
out["spin_classI"] = spin
gz = max(d["g_max_classI"] for d in K3 if d["g_max_classI"] is not None)
c998 = spin["0.998"]["classI_power_ceiling_pi"]
out["K3_envelope"] = {str(gm): dict(boost=gm * (1 + np.sqrt(1 - 1 / gm ** 2)),
                                    classI_power_sup_pi=(gm * (1 + np.sqrt(1 - 1 / gm ** 2)) * max(gz, 1.0)) ** 2 * c998,
                                    classI_entropy_sup_pi=(gm * (1 + np.sqrt(1 - 1 / gm ** 2)) * max(gz, 1.0)) ** 3 * 4 / 3 * c998)
                      for gm in [1.0, 2.0, 5.0, 10.0]}
out["sup_gZAMO_classI_sampled"] = gz
out["runtime_s"] = time.time() - t0
json.dump(out, open(os.path.join(ROOT, "DATA", "E22_kerr_kinematic_families.json"), "w"), indent=1, default=float)
print(json.dumps(dict(spin=spin, K3=out["K3_envelope"], gz=gz), indent=1, default=float))
