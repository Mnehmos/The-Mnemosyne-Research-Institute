"""
CLAUDE-DNUM E01-T — Optically thin scattering transport from the certified aperture
through cold and hot pressureless Kerr inflow (independent reproduction of CP03 Sec. 2
and first-principles test of NEON-CP01 Sec. 5 Comptonization claim N01-C05).

Aperture: 14 deg half-angle cone, axis 22 deg from radial-inward toward retrograde,
emitter on the prograde circular ISCO orbit, a = 0.998 (CP02 definition).
Density: n sigma_T r_g = mdot0 / sqrt(2 r (r^2 + a^2)), mdot0 = 1e-6 (CP03).
Result is linear in mdot0 (first order in tau).

Run: python3 E01T_scattering_transport.py [--quick]
Output: DATA/E01T_scattering_transport.json
"""
import json, os, sys, time, platform
import numpy as np
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "IMPLEMENTATIONS"))
from dnum import kerr as K, transport as T

QUICK = "--quick" in sys.argv
A = 0.998
MDOT = 1e-6
KB, MEC2 = 1.380649e-23, 8.1871057769e-14


def theta_of(TeK):
    return KB * TeK / MEC2


def launch(N, seed, lambertian):
    r0 = K.r_isco(A)
    beta = K.frame_velocity_circular(r0, A)
    d = np.radians(22.0)
    axis = np.array([-np.cos(d), 0.0, -np.sin(d)])
    n = K.cone_dirs(N, axis, np.radians(14.0), np.random.default_rng(seed), lambertian=lambertian)
    E, L, Q, sr, sth = K.local_to_constants(r0, np.pi / 2, A, n, beta)
    return r0, E, L, Q, sr, sth


def run_chunk(args):
    cfg, i0, i1 = args
    r0, E, L, Q, sr, sth = launch(cfg["N"], cfg["seed"], cfg["lambertian"])
    rng = np.random.default_rng(cfg["seed"] * 1000003 + i0)
    out = []
    for i in range(i0, i1):
        o = T.single_scatter_ray(r0, A, E[i], L[i], Q[i], sr[i], sth[i], cfg["flow"], MDOT, rng,
                                 h_eps=cfg["h_eps"], panels=cfg["panels"], n_scat=cfg["n_scat"],
                                 theta_e=cfg["theta_e"])
        out.append((E[i], o["f"], o["f_polar_bound"], o["tau"], o["n_escape_samples"], o["anomalous"],
                    o["escaped_direct"]))
    return out


def run(cfg, pool):
    N = cfg["N"]
    step = max(1, N // 32)
    chunks = [(cfg, i, min(N, i + step)) for i in range(0, N, step)]
    t = time.time()
    rows = [r for part in pool.map(run_chunk, chunks) for r in part]
    E = np.array([r[0] for r in rows]); f = np.array([r[1] for r in rows])
    fp = np.array([r[2] for r in rows]); tau = np.array([r[3] for r in rows])
    y = E * f
    res = dict(cfg, f_escape=float(y.sum() / E.sum()),
               f_se=float(y.std(ddof=1) / np.sqrt(N) / E.mean()),
               f_polar_bound=float((E * fp).sum() / E.sum()),
               mean_tau=float(tau.mean()), escape_samples=int(sum(r[4] for r in rows)),
               anomalous=int(sum(r[5] for r in rows)), direct_escapes=int(sum(r[6] for r in rows)),
               mean_launch_E=float(E.mean()), wall_s=time.time() - t)
    print(json.dumps({k: res[k] for k in ["flow", "theta_e", "h_eps", "panels", "seed", "lambertian",
                                         "f_escape", "f_se", "f_polar_bound", "mean_tau", "escape_samples",
                                         "wall_s"]}), flush=True)
    return res


if __name__ == "__main__":
    N = 160 if QUICK else 800
    base = dict(N=N, seed=11, lambertian=False, h_eps=1e-3, panels=24, n_scat=256, theta_e=0.0)
    cfgs = []
    for flow in ["zamo_static", "rain"]:
        cfgs.append(dict(base, flow=flow))
        cfgs.append(dict(base, flow=flow, seed=12))                      # seed control
        cfgs.append(dict(base, flow=flow, panels=48))                    # quadrature control
        cfgs.append(dict(base, flow=flow, h_eps=1e-2))                   # horizon cutoff control
        cfgs.append(dict(base, flow=flow, h_eps=1e-4))
        cfgs.append(dict(base, flow=flow, lambertian=True))              # emission-law sensitivity
    for TeK in [1e10, 5e10, 1e11]:
        cfgs.append(dict(base, flow="rain", theta_e=theta_of(TeK), Te_K=TeK))
        cfgs.append(dict(base, flow="zamo_static", theta_e=theta_of(TeK), Te_K=TeK))
    cfgs.append(dict(base, flow="rain", theta_e=theta_of(5e10), Te_K=5e10, seed=12))
    OUT = dict(experiment="E01-T", quick=QUICK, mdot0=MDOT, a=A, numpy=np.__version__,
               python=platform.python_version(), started=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
               runs=[])
    with Pool(4) as pool:
        for c in cfgs:
            OUT["runs"].append(run(c, pool))
            json.dump(OUT, open(os.path.join(ROOT, "DATA", "E01T_scattering_transport" + ("_quick" if QUICK else "") + ".json"), "w"), indent=1)
    print("done")
