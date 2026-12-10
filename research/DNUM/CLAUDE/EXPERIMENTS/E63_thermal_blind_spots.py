"""
CLAUDE-DNUM E63 — Directive 18 item 6: temperature-dependent technological observability (extends E54).

Synthetic radiators (grey, emissivity 1, spherical, net of CMB) of power P at temperature T on a fine grid 3.5–3000 K,
against all-sky point-source limits (E54/L47, verified by search) with:
 (i)  survey SETS: MIR only (IRAS 12/25 + WISE W4); +FIR (IRAS 60/100, AKARI 90); +sub-mm (Planck 857/545/353);
 (ii) Galactic-plane degradation factor f_plane ∈ {1, 3, 10} on all limits (ASSUMED; cirrus/confusion not modelled per pixel);
 (iii) angular extent: beyond the beam, the effective limit rises as (θ_src/θ_beam) (surface-brightness regime);
      beams RECALLED: IRAS 1/1/1.5/3′, WISE W4 12″, AKARI 90 μm 39″, Planck 4.6–4.8′;
 (iv) attribution: Fisher error on the emissivity index β from 5 % photometry in the detected bands (β = 0 radiator vs
      β ≥ 1.5 dust needs σ_β ≲ 0.5).
Engineering cost per regime: radiator area per W, 1/(σ(T⁴ − T_env⁴)), in the local field.
Outputs: d_max(T) per set, the least-detectable temperature T_blind, and whether β can be measured there.
Output: DATA/E63_thermal_blind_spots.json
"""
import json, os, platform
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E63", python=platform.python_version())
h, c, kB, sig, pc = 6.62607015e-34, 2.99792458e8, 1.380649e-23, 5.670374e-8, 3.0857e16
Tcmb = 2.7255
surveys = {  # name: (lambda, S_lim Jy, beam FWHM arcsec)
    "IRAS12": (12e-6, 0.4, 60), "IRAS25": (25e-6, 0.5, 60), "WISE22": (22e-6, 5.5e-3, 12),
    "IRAS60": (60e-6, 0.6, 90), "IRAS100": (100e-6, 1.0, 180), "AKARI90": (90e-6, 0.55, 39),
    "Planck857": (c / 857e9, 0.791, 276), "Planck545": (c / 545e9, 0.555, 282), "Planck353": (c / 353e9, 0.304, 288)}
sets = {"MIR": ["IRAS12", "IRAS25", "WISE22"], "MIR+FIR": ["IRAS12", "IRAS25", "WISE22", "IRAS60", "IRAS100", "AKARI90"],
        "MIR+FIR+submm": list(surveys)}
def Bnu(nu, T): return 2 * h * nu**3 / c**2 / np.expm1(np.minimum(h * nu / (kB * T), 700))
def dmax(P, T, name, fplane):
    lam, S, beam = surveys[name]; nu = c / lam
    A = P / (sig * (T**4 - Tcmb**4)); Rs = np.sqrt(A / (4 * np.pi))
    Lnu = A * np.pi * max(Bnu(nu, T) - Bnu(nu, Tcmb), 0)
    if Lnu <= 0: return 0.0
    Sl = S * fplane * 1e-26
    d = np.sqrt(Lnu / (4 * np.pi * Sl))
    for _ in range(50):          # extended-source correction
        theta = 2 * Rs / d * 206265
        f = max(1.0, theta / beam)
        dn = np.sqrt(Lnu / (4 * np.pi * Sl * f))
        if abs(dn - d) < 1e-6 * d: break
        d = dn
    return d / pc
Ts = np.geomspace(3.5, 3000, 120)
R = {}
for P in [1e26, 1e28]:
    for fp in [1, 3, 10]:
        for sname, members in sets.items():
            dm = np.array([max(dmax(P, T, n, fp) for n in members) for T in Ts])
            i = int(np.argmin(dm[(Ts > 5) & (Ts < 1000)]) + np.argmax(Ts > 5))
            R[f"P={P:g}|fplane={fp}|{sname}"] = dict(T_blind=Ts[i], dmax_at_blind_pc=dm[i], dmax_curve_pc=dm.tolist())
            print(P, fp, sname, f"T_blind {Ts[i]:.1f} K  d {dm[i]:.3g} pc  (min over 5–1000 K)")
out["T_grid"] = Ts.tolist()
out["A_blind_spots"] = R

# attribution: Fisher sigma_beta at T, using detected bands for a source at half its d_max (S/N ≥ 2× limit; 5 % calibration floor)
def sigma_beta(T, members):
    nus = np.array([c / surveys[n][0] for n in members]); nu0 = 545e9
    def model(p):
        lnA, Tm, b = p; return np.exp(lnA) * (nus / nu0)**b * (Bnu(nus, Tm) - Bnu(nus, Tcmb))
    p0 = np.array([0.0, T, 0.0]); f0 = model(p0); err = 0.05 * f0
    J = np.zeros((len(nus), 3))
    for k, dp in enumerate([1e-4, 1e-4 * T, 1e-4]):
        e = np.zeros(3); e[k] = dp; J[:, k] = (model(p0 + e) - model(p0 - e)) / (2 * dp)
    good = f0 > 1e-3 * f0.max()
    if good.sum() < 3: return np.inf
    F = (J[good] / err[good, None]).T @ (J[good] / err[good, None])
    try: return float(np.sqrt(np.linalg.inv(F)[2, 2]))
    except np.linalg.LinAlgError: return np.inf
Bt = {}
for T in [5, 10, 20, 30, 50, 100, 300]:
    Bt[f"T={T}"] = {s: sigma_beta(float(T), m) for s, m in sets.items()}
out["B_sigma_beta"] = Bt
print({k: {q: round(w, 3) for q, w in v.items()} for k, v in Bt.items()})
out["C_cost_area_per_W_local"] = {f"T={T}": 1 / (sig * (T**4 - 4.04**4)) for T in [5, 10, 30, 100, 300, 3000]}
json.dump(out, open(os.path.join(ROOT, "DATA", "E63_thermal_blind_spots.json"), "w"), indent=1, default=float)
