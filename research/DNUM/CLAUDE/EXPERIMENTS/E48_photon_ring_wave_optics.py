"""
CLAUDE-DNUM E48 — Directive 16 item 5: is the photon ring a delay line or a memory? Wave optics via quasinormal modes.

1  Exact Schwarzschild QNMs (Leaver continued fraction, 2M = 1 units, spin s = 0, 1, 2; with Nollert-free plain
   truncation at depth 400): alpha_n = n^2 + (2 rho + 2) n + 2 rho + 1, beta_n = -[2n^2 + (8 rho + 2) n + 8 rho^2 + 4 rho
   + l(l+1) - s^2 + 1], gamma_n = n^2 + 4 rho n + 4 rho^2 - s^2, rho = -i omega. Validation: s = 2, l = 2, n = 0 must give
   M omega = 0.37367 - 0.08896 i (standard value).
2  Eikonal link: M omega ~ (l + 1/2) Omega_c - i (n + 1/2) lambda, with Omega_c = lambda = 1/(3 sqrt 3) (Schwarzschild).
   Shows that the ring is an open resonator whose ENERGY decay time is 1/lambda for every frequency (eikonal): Q = Re/(2|Im|)
   grows with frequency but the storage time does not.
3  Kerr prograde equatorial photon orbits (from E42 lyap_photon): per-orbit amplitude retention e^(-lambda T/2) and
   energy retention e^(-lambda T); orbits per energy e-fold; echo-train model.
4  Information: a pure-loss bosonic channel with transmissivity eta has classical capacity g(eta N) per mode
   (g(x) = (x+1) log2(x+1) - x log2 x; Giovannetti et al. 2004). Retrieval after k orbits: eta_k = e^(-k lambda T) * f_ret
   (f_ret = fraction of the leaked flux collected; for an open ring that is ~ detector solid angle / 4 pi of the escaping
   half). Capacity per stored mode vs delay; modes = bandwidth x delay (time-bandwidth product).
5  Plasma at Sgr A* (n_e = 1e5-1e8 cm^-3): Thomson loss per orbit; plasma frequency; dispersion delay per orbit relative to
   vacuum (group delay ~ L omega_p^2/(2 c omega^2)), at 1 mm, 2 um and 500 nm.
6  Conventional baselines (literature values, see notes): optical fibre 0.2 dB/km; superconducting microwave cavity storage
   ~ s; rare-earth AFC memory coherent storage 1 h (Ma et al. 2021, Nat. Commun., doi:10.1038/s41467-021-22706-y — verified by search).
Output: DATA/E48_photon_ring_wave_optics.json
"""
import json, os, sys, platform
import numpy as np
from scipy.optimize import fsolve

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "EXPERIMENTS"))
G, c, Msun = 6.67430e-11, 2.99792458e8, 1.98892e30
out = dict(experiment="E48", python=platform.python_version())

def leaver(w, l, s, depth=400):
    rho = -1j * w
    # explicit index arrays
    nn = np.arange(depth + 1)
    a_ = nn**2 + (2 * rho + 2) * nn + 2 * rho + 1
    b_ = -(2 * nn**2 + (8 * rho + 2) * nn + 8 * rho**2 + 4 * rho + l * (l + 1) - s * s + 1)
    g_ = nn**2 + 4 * rho * nn + 4 * rho**2 - s * s
    t = b_[depth]
    for k in range(depth - 1, -1, -1):
        t = b_[k] - a_[k] * g_[k + 1] / t
    return t
def qnm(l, s, guess):
    # 2M = 1 units in Leaver; return M omega
    f = lambda x: [leaver(x[0] + 1j * x[1], l, s).real, leaver(x[0] + 1j * x[1], l, s).imag]
    x = fsolve(f, [2 * guess.real, 2 * guess.imag], xtol=1e-12)
    return (x[0] + 1j * x[1]) / 2
Oc = 1 / (3 * np.sqrt(3))
Q = {}
for s in [2, 1, 0]:
    for l in ([2, 3, 4, 6, 10, 20] if s == 2 else [1, 2, 4, 10, 20] if s == 1 else [0, 1, 4, 10, 20]):
        if l < s: continue
        eik = (l + 0.5) * Oc - 0.5j * Oc
        w = qnm(l, s, eik)
        Q[f"s={s},l={l}"] = dict(M_omega_re=w.real, M_omega_im=w.imag, eikonal_re=eik.real, eikonal_im=eik.imag,
                                 rel_err_re=abs(w.real / eik.real - 1), rel_err_im=abs(w.imag / eik.imag - 1),
                                 quality_Q=w.real / (2 * abs(w.imag)), energy_efold_over_M=1 / (2 * abs(w.imag)))
out["qnm"] = Q
out["validation_s2_l2"] = dict(computed=[Q["s=2,l=2"]["M_omega_re"], Q["s=2,l=2"]["M_omega_im"]], standard=[0.37367, -0.08896])

# ---------------- Kerr ring retention
from E42_hardware_boundaries import lyap_photon   # reuse (module executes E42 on import; acceptable, deterministic)
ring = {}
for a in [0.0, 0.9, 0.998, 0.9999]:
    d = lyap_photon(a)
    lt = d["lambda_T_per_orbit"]
    ring[f"a={a}"] = dict(lambda_T=lt, period_tg=d["period_tg"], energy_retained_per_orbit=np.exp(-lt),
                          orbits_per_energy_efold=1 / lt)
out["kerr_ring"] = ring

# ---------------- information capacity of the echo train
def gfun(x): return (x + 1) * np.log2(x + 1) - x * np.log2(x) if x > 0 else 0.0
cap = {}
for a in [0.0, 0.9999]:
    lt = ring[f"a={a}"]["lambda_T"]
    for k in [1, 5, 20, 100]:
        for fret in [0.5, 1e-3]:
            eta = np.exp(-k * lt) * fret
            cap[f"a={a}|k={k}|f_ret={fret}"] = dict(eta=eta, bits_per_mode_N1e3=gfun(eta * 1e3), bits_per_mode_N1=gfun(eta))
out["capacity"] = cap

# ---------------- Sgr A* plasma and physical times
MS = 4.15e6 * Msun; tg = G * MS / c**3; rg = G * MS / c**2
pl = {}
for ne in [1e5, 1e6, 1e7, 1e8]:
    n = ne * 1e6
    L = 2 * np.pi * 3 * rg        # orbit length (Schwarzschild ring, order of magnitude for all spins)
    wp = 5.64e4 * np.sqrt(ne)     # rad/s
    row = dict(thomson_loss_per_orbit=n * 6.652e-29 * L, plasma_freq_Hz=wp / (2 * np.pi))
    for lam in [1e-3, 2e-6, 5e-7]:
        w = 2 * np.pi * c / lam
        row[f"dispersive_delay_per_orbit_s@{lam:g}m"] = L * wp**2 / (2 * c * w**2)
    pl[f"n_e={ne:g}"] = row
out["sgr_plasma"] = pl
out["sgr_times"] = {k: dict(period_s=v["period_tg"] * tg, energy_efold_s=v["period_tg"] * tg / v["lambda_T"])
                    for k, v in ring.items()}
out["baselines"] = dict(fibre_energy_efold_km=10 / (0.2 * np.log(10)) , fibre_energy_efold_s=10 / (0.2 * np.log(10)) * 1e3 / (c / 1.468),
                        rare_earth_AFC_coherent_storage_s=3600.0, rare_earth_ref="Ma et al. 2021 Nat. Commun. doi:10.1038/s41467-021-22706-y (verified by search, abstract level)",
                        note="Superconducting cavity storage of order 1 s (recalled, not re-verified this checkpoint).")
json.dump(out, open(os.path.join(ROOT, "DATA", "E48_photon_ring_wave_optics.json"), "w"), indent=1, default=float)
print(out["validation_s2_l2"])
for k, v in Q.items(): print(k, {x: round(y, 5) for x, y in v.items()})
print(ring); print(out["sgr_times"]); print({k: {x: f"{y:.3g}" for x, y in v.items()} for k, v in cap.items()})
print({k: {x: f"{y:.3g}" for x, y in v.items()} for k, v in pl.items()}); print(out["baselines"])
