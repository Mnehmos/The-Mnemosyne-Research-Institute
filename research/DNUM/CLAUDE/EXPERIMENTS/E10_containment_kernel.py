"""
CLAUDE-DNUM E10 — Spatially resolved containment sensitivity and escaping spectra
(Directive 04, items 5 and 8; tests NEON CP02 sec. 3 linear mixing and sec. 5 EUV/X-ray claim).

Same aperture, flows and O(tau) single-scattering method as E01-T (a = 0.998, prograde ISCO,
14 deg cone 22 deg retrograde of inward, mdot0 = 1e-6). Each launched ray's path nodes are kept,
so the escaping Killing fraction decomposes exactly (at O(tau)) into node contributions:

    f = sum_nodes k(node),   k = E_launch * w_node * <E_out 1_esc> / sum E_launch.

  E10-A  Radial / latitude kernels K_rain(r), K_held(r) for cold and Theta_e = 8.43 gas
         (same density; held = at rest in the ZAMO frame).  The sensitivity S(r) = K_held - K_rain
         is the leakage added if the gas in that bin is held instead of falling.
  E10-B  Explicit heterogeneous transport: rain with a held shell [r1, r2) (density factor 1 or 10),
         run directly through the transport code, compared with the kernel prediction; a second
         seed tests it statistically, not only as an identity.
  E10-C  Optical-depth fraction vs electron fraction (NEON's phi is defined per optical depth).
  E10-D  Escaping spectra: Killing-energy ratio of escaping scattered photons, convolved with a
         300 K blackbody emitted in the radiator frame; band fractions and SED peak.

Run: python3 E10_containment_kernel.py [--quick]     Output: DATA/E10_containment_kernel.json
"""
import json, os, sys, time, platform
import numpy as np
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "IMPLEMENTATIONS"))
sys.path.insert(0, HERE)
from dnum import kerr as K, transport as T
from E01T_scattering_transport import launch, theta_of, A, MDOT

QUICK = "--quick" in sys.argv
N = 120 if QUICK else 800
R_EDGES = np.array([1.0, 1.07, 1.08, 1.09, 1.1, 1.125, 1.15, 1.175, 1.2, 1.237, 20.0])   # launched rays never leave r < r_ISCO
MU_EDGES = np.array([0.0, 0.1, 0.25, 0.5, 1.0])


def run_chunk(args):
    cfg, i0, i1 = args
    r0, E, L, Q, sr, sth = launch(cfg["N"], cfg["seed"], False)
    rng = np.random.default_rng(cfg["seed"] * 1000003 + i0)
    rows = []
    for i in range(i0, i1):
        o = T.single_scatter_ray(r0, A, E[i], L[i], Q[i], sr[i], sth[i], cfg["flow"], MDOT, rng,
                                 n_scat=cfg["n_scat"], theta_e=cfg["theta_e"], return_nodes=True)
        nd = o["nodes"]
        if nd is None:
            rows.append((E[i], o["f"], None)); continue
        rows.append((E[i], o["f"], dict(r=nd["r"], mu=np.abs(np.cos(nd["th"])), k=nd["w"] * nd["gain"],
                                         wtau=nd["w"], esc_E=nd["esc_E"], esc_w=nd["esc_w"])))
    return rows


def run(cfg, pool):
    step = max(1, cfg["N"] // 32)
    chunks = [(cfg, i, min(cfg["N"], i + step)) for i in range(0, cfg["N"], step)]
    t = time.time()
    rows = [r for part in pool.map(run_chunk, chunks) for r in part]
    Es = np.array([r[0] for r in rows]); f = np.array([r[1] for r in rows])
    norm = Es.sum()
    rr, mu, kk, wt, eE, ew = [], [], [], [], [], []
    for Ei, _, nd in rows:
        if nd is None:
            continue
        rr.append(nd["r"]); mu.append(nd["mu"]); kk.append(Ei * nd["k"] / norm); wt.append(Ei * nd["wtau"] / norm)
        eE.append(Ei * nd["esc_E"]); ew.append(Ei * nd["esc_w"] / norm)
    rr, mu, kk, wt = map(np.concatenate, (rr, mu, kk, wt))
    eE, ew = np.concatenate(eE), np.concatenate(ew)
    Kr = np.histogram(rr, R_EDGES, weights=kk)[0]
    Tr = np.histogram(rr, R_EDGES, weights=wt)[0]
    K2 = np.histogram2d(rr, mu, [R_EDGES, MU_EDGES], weights=kk)[0]
    out = dict(cfg if not isinstance(cfg["flow"], dict) else dict(cfg, flow=dict(cfg["flow"])),
               f_escape=float((Es * f).sum() / norm), f_from_nodes=float(kk.sum()),
               f_se=float((Es * f).std(ddof=1) / np.sqrt(len(Es)) / Es.mean()),
               tau_weighted=float(wt.sum()), K_r=Kr.tolist(), tau_r=Tr.tolist(), K_r_mu=K2.tolist(),
               wall_s=time.time() - t)
    print(json.dumps({k: out[k] for k in ["flow", "theta_e", "seed", "f_escape", "f_from_nodes", "f_se", "tau_weighted"]},
                     default=str), flush=True)
    return out, (eE, ew)


def planck_energy_sampler(n, rng):
    """Photon energies x = h nu / kT drawn from the energy-weighted blackbody x^3/(e^x - 1)."""
    x = np.linspace(1e-6, 40, 200001)
    pdf = x ** 3 / np.expm1(x)
    cdf = np.cumsum(pdf); cdf /= cdf[-1]
    return np.interp(rng.random(n), cdf, x)


def spectrum(eE, ew, rng, T_emit=300.0, n=2_000_000):
    """eE: escaping Killing energy per unit LOCAL emitted energy (E_launch * E_out); ew: weights."""
    kT_eV = 8.617333262e-5 * T_emit
    p = ew / ew.sum()
    X = eE[rng.choice(eE.size, n, p=p)]
    e_emit = planck_energy_sampler(n, rng) * kT_eV
    e = X * e_emit                                   # observed energy at infinity, eV (power-weighted samples)
    bands = {"IR<1.65eV": (0, 1.65), "optical": (1.65, 3.1), "UV 3.1-10": (3.1, 10), "EUV 10-100": (10, 100),
             "EUV/soft 100-300": (100, 300), "soft X 0.3-2 keV": (300, 2000), "X 2-10 keV": (2000, 1e4), ">10 keV": (1e4, np.inf)}
    frac = {k: float(np.mean((e >= lo) & (e < hi))) for k, (lo, hi) in bands.items()}
    hist, edges = np.histogram(np.log10(e), bins=np.linspace(-3, 5, 81))
    mid = 0.5 * (edges[1:] + edges[:-1])
    return dict(power_fraction_by_band=frac, median_eV=float(np.median(e)), mean_X=float(np.sum(p * eE)),
                sed_peak_eV=float(10 ** mid[np.argmax(hist)]), log10_eV_hist=hist.tolist(), log10_eV_mid=mid.tolist(),
                p16_p84_eV=[float(np.percentile(e, 16)), float(np.percentile(e, 84))])


if __name__ == "__main__":
    t0 = time.time()
    th8 = theta_of(5e10)
    OUT = dict(experiment="E10", quick=QUICK, N=N, a=A, mdot0=MDOT, r_edges=R_EDGES.tolist(), mu_edges=MU_EDGES.tolist(),
               python=platform.python_version(), numpy=np.__version__,
               started=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), runs=[], spectra={})
    rng = np.random.default_rng(2026)
    base = dict(N=N, seed=11, n_scat=256)
    with Pool(4) as pool:
        for th in [0.0, th8]:
            for flow in ["rain", "zamo_static"]:
                o, (eE, ew) = run(dict(base, flow=flow, theta_e=th), pool)
                OUT["runs"].append(o)
                OUT["spectra"][f"{flow}|theta={th:.2f}"] = spectrum(eE, ew, rng)
                print("spectrum", flow, th, OUT["spectra"][f"{flow}|theta={th:.2f}"]["power_fraction_by_band"],
                      OUT["spectra"][f"{flow}|theta={th:.2f}"]["sed_peak_eV"], flush=True)
        # explicit heterogeneous transport
        for (r1, r2, D) in [(1.0, 1.1, 1.0), (1.1, 1.15, 1.0), (1.15, 1.237, 1.0), (1.1, 1.15, 10.0)]:
            for seed in [11, 12]:
                fl = dict(kind="held_shell", r1=r1, r2=r2, density_factor=D)
                o, _ = run(dict(base, flow=fl, theta_e=th8, seed=seed), pool)
                OUT["runs"].append(o)
        json.dump(OUT, open(os.path.join(ROOT, "DATA", "E10_containment_kernel" + ("_quick" if QUICK else "") + ".json"), "w"),
                  indent=1, default=float)
    OUT["wall_s"] = time.time() - t0
    json.dump(OUT, open(os.path.join(ROOT, "DATA", "E10_containment_kernel" + ("_quick" if QUICK else "") + ".json"), "w"),
              indent=1, default=float)
    print("done", OUT["wall_s"])
