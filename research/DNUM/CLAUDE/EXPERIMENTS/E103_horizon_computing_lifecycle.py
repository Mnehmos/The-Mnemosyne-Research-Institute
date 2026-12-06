"""
CLAUDE-DNUM E103 — horizon-assisted computing: verification of the PR06.4 erasure bound and a matched lifecycle comparison
with conventional cold computing, refrigerated computing and reversible computing (Verification Order 06 item 5; Priority A).

A  Ndot <= 108 pi sigma G^2 M^2 T^3/(c^4 k ln2) (Class I capacity / Landauer). No time-dilation term: a computer at depth x
   rejecting at local T_loc = T_inf/N spends k T_loc ln2 locally = k T_inf ln2 at infinity (Tolman), whatever x.
   Refrigeration: Carnot work W = Q (T_h/T_c - 1) => energy at infinity per erasure >= k T_h ln2 (no gain from refrigerating
   to below the coldest reservoir). Hence the only physical advantage of a horizon is a reservoir colder than the sky.
B  Area efficiency (Killing power per unit radiator/enclosure area, units sigma T_inf^4): closed Class I enclosure at x:
   27/x^2 for x >= 3 (3 at the photon sphere; 0.75 at the ISCO x = 6, where orbiting swarms are first stable); conventional
   double-sided panel in a sky at T_sky: 2 (1 - (T_sky/T)^4) emissivity-weighted.
   Static enclosures at small x need p_t/sigma = 1/(2(x - 2)) (E08-C): real materials (eps ~ 1e-12 ... 1e-9) need
   x >~ 1/(2 eps), so realizable enclosures are orbiting swarms at x >= 6.
C  Matched lifecycle Monte Carlo (model): useful load fixed by its Landauer power at the CMB temperature, P0 = Ndot k T_CMB ln2.
   Energy per useful erasure eta_hw k T ln2 (eta_hw: hardware factor above Landauer; error correction included);
   reversible variant: erasures reduced by phi in [1e-4, 1e-1] at a reversible cost e_rev k T per op.
   Conventional: intergalactic sky (T_sky = 2.7255 K), double-sided panels, emissivity 0.9.
   Horizon: orbiting Class I swarm at x = 6 around M, coverage f <= 1, concentrator efficiency eta_opt, outer shield leakage
   eps_eff of the NUCLEAR radiation field u_env (all supermassive holes sit in galactic nuclei), Class I capacity only.
   Each architecture optimises its rejection temperature T on a grid (0.05-300 K).
   Explicit objective (separate ledgers kept): O = E_1Gyr/e_fuel + M_manufactured,1Gyr  (e_fuel = J/kg of acquired fuel).
Output: DATA/E103_horizon_computing_lifecycle.json
"""
import json, os, platform
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G = 6.67430e-11; c = 2.99792458e8; SB = 5.670374419e-8; kB = 1.380649e-23; Msun = 1.98892e30; Mearth = 5.9722e24
yr = 3.15576e7; TCMB = 2.7255; L = 1e9 * yr; LN2 = np.log(2)
out = dict(experiment="E103", python=platform.python_version())
rg = lambda M: G * M * Msun / c**2
# ---------------- A
M = 1e9 * Msun
out["A_bound"] = dict(coefficient=108 * np.pi * SB * G**2 / (c**4 * kB * LN2), Ndot_1e9_1K=108 * np.pi * SB * G**2 / (c**4 * kB * LN2) * M**2,
                      no_dilation="E_inf per erasure = k T_loc N ln2 = k T_inf ln2 independent of depth",
                      refrigeration="E_inf >= k T_hot ln2 (Carnot)")
# ---------------- B
out["B_area_efficiency"] = dict(classI={str(x): 27 / x**2 for x in (3, 4, 6, 10, 30)}, conventional_double_sided_T_gg_Tsky=2.0,
                                static_support_x_min={f"eps={e:g}": 2 + 1 / (2 * e) for e in (1e-12, 1e-9, 1e-3, 0.5)},
                                note="per unit enclosure area the Class I sink is worse than a double-sided panel for x > 3.67; "
                                     "its only advantage is the 0 K 'sky'")
# ---------------- C
rng = np.random.default_rng(103)
Tg = np.logspace(np.log10(0.05), np.log10(3000), 800)
ev = 1.602176634e-13            # eV/cm^3 -> J/m^3
RHO, TAU = (-2, 1), (3, 6)
def draw(n):
    return dict(eta=10**rng.uniform(0, 4, n), efuel=10**rng.uniform(np.log10(6e14), np.log10(9e15), n),
                rho=10**rng.uniform(*RHO, n), tau=10**rng.uniform(*TAU, n) * yr, eps=10**rng.uniform(-6, -2, n),
                u=10**rng.uniform(2, 5, n) * ev, opt=rng.uniform(0.7, 0.98, n), phi=10**rng.uniform(-4, -1, n),
                erev=10**rng.uniform(-3, -1, n), Tmax=rng.uniform(300, 1000, n))
def objective(P_of_T, area_of_T, d, i):
    P = P_of_T(Tg); A = np.where(Tg <= d["Tmax"][i], area_of_T(Tg, P), np.inf)
    Mman = d["rho"][i] * A * (1 + L / d["tau"][i])
    O = P * L / d["efuel"][i] + Mman
    O = np.where(np.isfinite(O) & (A > 0), O, np.inf)
    j = int(np.argmin(O))
    return O[j], Tg[j], P[j] * L / d["efuel"][i], Mman[j]
def run_block():
    rows = []
    for P0 in (1e16, 1e20, 1e24, 1e26):
        Nd = P0 / (kB * TCMB * LN2)
        for Mh in (4.3e6, 1e9):
            d = draw(n)
            r6 = 6 * rg(Mh); Asw = 4 * np.pi * r6**2
            res = dict(conv=[], hor=[], conv_rev=[], hor_rev=[])
            for i in range(n):
                for rev in (False, True):
                    epb = (lambda T: d["eta"][i] * kB * T * LN2 * (d["phi"][i] if rev else 1.0) + (d["erev"][i] * kB * T if rev else 0.0))
                    Pf = lambda T: Nd * epb(T)
                    conv_area = lambda T, P: np.where(T > TCMB * 1.0001, P / (2 * 0.9 * SB * np.clip(T**4 - TCMB**4, 1e-300, None)), np.inf)
                    def hor_area(T, P):
                        cap = d["opt"][i] * 108 * np.pi * SB * T**4 * rg(Mh)**2
                        leak = d["eps"][i] * c * d["u"][i] / 4 * Asw
                        f = P / np.clip(cap - leak, 1e-300, None)
                        return np.where((cap > leak) & (f <= 1), f * Asw, np.inf)
                    key = ("conv_rev" if rev else "conv"), ("hor_rev" if rev else "hor")
                    res[key[0]].append(objective(Pf, conv_area, d, i))
                    res[key[1]].append(objective(Pf, hor_area, d, i))
            R = {k: np.array(v) for k, v in res.items()}
            feas = np.isfinite(R["hor"][:, 0])
            best_conv = np.minimum(R["conv"][:, 0], R["conv_rev"][:, 0]); best_hor = np.minimum(R["hor"][:, 0], R["hor_rev"][:, 0])
            rows.append(dict(P0_W=P0, M_Msun=Mh, horizon_feasible_fraction=float(feas.mean()),
                             P_horizon_beats_conventional_irreversible=float(np.mean(R["hor"][:, 0] < R["conv"][:, 0])),
                             P_best_horizon_beats_best_conventional=float(np.mean(best_hor < best_conv)),
                             median_ratio_irrev=float(np.median(R["hor"][feas, 0] / R["conv"][feas, 0])) if feas.any() else None,
                             T_opt_conv_K=float(np.median(R["conv"][:, 1])), T_opt_hor_K=float(np.median(R["hor"][feas, 1])) if feas.any() else None,
                             P_reversible_conv_beats_irrev_horizon=float(np.mean(R["conv_rev"][:, 0] < R["hor"][:, 0])),
                             ledgers_median_conv=dict(fuel_kg=float(np.median(R["conv"][:, 2])), manufactured_kg=float(np.median(R["conv"][:, 3]))),
                             ledgers_median_hor=dict(fuel_kg=float(np.median(R["hor"][feas, 2])) if feas.any() else None,
                                                     manufactured_kg=float(np.median(R["hor"][feas, 3])) if feas.any() else None)))
            print(rows[-1], flush=True)

    return rows

n = 1500
rows = run_block()
RHO, TAU = (-6, -2), (6, 9.5)
rows_spec = run_block()
out["C_lifecycle"] = dict(rows=rows, rows_speculative_thin_longlived=rows_spec, speculative_ranges=dict(areal_density_kg_m2=[1e-6, 1e-2], replacement_yr=[1e6, 3e9]), n_draws=n,
    ranges=dict(eta_hw=[1, 1e4], e_fuel_J_kg=[6e14, 9e15], areal_density_kg_m2=[0.01, 10], replacement_yr=[1e3, 1e6],
                eps_eff=[1e-6, 1e-2], u_nucleus_eV_cm3=[1e2, 1e5], eta_opt=[0.7, 0.98], phi_rev=[1e-4, 1e-1], e_rev=[1e-3, 1e-1]),
    caveats=["independent draws (no copula: parameters here are not shared technologies with E97)",
             "Class I swarm at the ISCO only; static deep enclosures excluded as materially unsupportable",
             "nuclear radiation densities are order-of-magnitude assumptions (sources not recovered)",
             "hardware factor eta_hw taken temperature-independent for a matched comparison"])
# ---------------- D: analytic optimum rejection temperature
# O(T) = a T + b T^-3 (fixed erasure rate: power ∝ T, area ∝ T/T^4) => T* = (3 b/a)^(1/4), independent of load and of the
# hardware temperature (a refrigerated cryogenic computer rejecting Q T_r/T_c has the same T_r dependence).
def Tstar(rho, L_over_tau, efuel, emis_sides=1.8):
    return (3 * rho * (1 + L_over_tau) * efuel / (emis_sides * SB * L))**0.25
grid = []
for efuel, lab in ((1e7, "chemical"), (6.3e14, "fusion 0.7%"), (9e15, "accretion/spin 10%")):
    for rho in (1e-3, 0.1, 10.0):
        for Lt in (1.0, 1e3, 1e6):
            grid.append(dict(fuel=lab, e_fuel=efuel, rho=rho, L_over_tau=Lt, T_star_K=Tstar(rho, Lt, efuel),
                             T_star_horizon_swarm_K=Tstar(rho, Lt, efuel, emis_sides=0.75 * 0.9)))
thr = {lab: (TCMB**4 * 1.8 * SB * L / (3 * ef)) for ef, lab in ((1e7, "chemical"), (6.3e14, "fusion 0.7%"), (9e15, "accretion/spin 10%"))}
out["D_optimal_temperature"] = dict(formula="T* = [3 rho (1 + L/tau) e_fuel/(eps n_sides sigma L)]^(1/4)", rows=grid,
    sub_CMB_threshold_rho_eff_kg_m2=thr,
    statement="a reservoir colder than the CMB can lower lifecycle cost only if T* < T_CMB, i.e. rho(1+L/tau) below the threshold; "
              "for nuclear-grade energy that is ~1e-4 kg/m^2 of never-replaced radiator. Energy drawn from the host's spin is a "
              "host-resource, not acquired fuel: if it is treated as free, T* rises to the hardware limit.")
print(thr)
out["verdict"] = ("PR06.4's ceiling is verified. A horizon offers a reservoir colder than the sky, not a time-dilation gain. Whether it "
                  "wins over a matched intergalactic cold computer depends on scale: see C_lifecycle (probabilities per load and host).")
json.dump(out, open(os.path.join(ROOT, "DATA", "E103_horizon_computing_lifecycle.json"), "w"), indent=1, default=float)
