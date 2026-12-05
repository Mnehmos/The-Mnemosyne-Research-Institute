"""
CLAUDE-DNUM E36 — Directive 15 item 2: active-client relativistic computing.

Setting: client C has clock ratio D relative to a remote serial processor R far from the hole (dt = D dtau_C). R runs at
f ops per its own second. A job of N serial ops needs N/f of R's time. Coordinate round trip t_rt.
A  Interactive work (think time t_k in client proper time, then a dependent job): experienced cycle time for
   conventional (D=1), dilation D, fine-grained ideal suspension (duty 1/D), partial suspension (duty d) and uniform
   underclocking by D. Shows the three D-equivalent strategies give identical experienced numbers; differences are only in
   gap structure and in how the rest of the universe sees the client.
B  Client classes: which flat-space substitutes (suspension, uniform underclocking, replacement) are physically available.
C  Matched cost per kg of client for each route to D, versus flat substitutes.
D  Scientific instrument: coverage and time resolution, dilation vs sequential replacement.
E  "Free" dilation beyond the ISCO: Kerr prograde circular orbits between the marginally bound and ISCO radii have specific
   energy E < 1 (placement releases energy) but are unstable. Clock ratio D, E - 1, and the instability e-folding time
   (proper and coordinate) from the radial potential; the price of D is control, not energy.
Output: DATA/E36_active_client.json
"""
import json, os, sys, platform
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "IMPLEMENTATIONS"))
from dnum import kerr as K
G, c, Msun = 6.67430e-11, 2.99792458e8, 1.98892e30
out = dict(experiment="E36", python=platform.python_version(), numpy=np.__version__)

# ---------------- A: experienced cycle time (client proper time per think+job cycle)
def cycle(strategy, tk, tjob, trt, D=1.0, d=1.0):
    if strategy == "conventional":
        return tk + tjob + trt
    if strategy in ("dilation", "underclock", "suspension_fine"):
        # client experiences external durations divided by D; its own think time is unchanged
        return tk + (tjob + trt) / D
    if strategy == "partial_suspension":           # client awake fraction d of external time while waiting
        return tk + d * (tjob + trt)
    raise ValueError

A = {}
for tk, tjob, trt in [(60.0, 3600.0, 43200.0), (60.0, 1e6, 43200.0), (1.0, 10.0, 0.1)]:
    for D in [2.0, 10.8]:
        row = {s: cycle(s, tk, tjob, trt, D) for s in ["conventional", "dilation", "underclock", "suspension_fine"]}
        row["partial_suspension_d=0.5"] = cycle("partial_suspension", tk, tjob, trt, d=0.5)
        row["speedup_dilation_vs_conventional"] = row["conventional"] / row["dilation"]
        row["external_time_per_cycle_dilation"] = D * tk + tjob + trt
        row["external_time_per_cycle_conventional"] = tk + tjob + trt
        A[f"tk={tk:g}|tjob={tjob:g}|trt={trt:g}|D={D}"] = row
out["A_cycle_times_s"] = A
out["A_note"] = ("Dilation, uniform underclocking and fine-grained ideal suspension give identical experienced cycle times. "
                 "In every case the client's external throughput falls: each cycle costs D*tk + tjob + trt of external time.")

# ---------------- B: client classes (qualitative matrix, encoded for the report)
out["B_client_classes"] = {
    "biological observer": dict(suspend="no (no reversible whole-body suspension demonstrated)",
                                uniform_underclock="no (cooling slows reactions non-uniformly: Arrhenius)",
                                replacement="no (identity)", dilation_unique=True,
                                cost_to_external_world="output and response rate fall by D"),
    "continuous industrial system": dict(suspend="costly restart", uniform_underclock="partial (throughput falls)",
                                         replacement="n/a", dilation_unique=False,
                                         cost_to_external_world="production per external time falls by D: strictly inferior unless the product is time-sensitive only to the client"),
    "autonomous spacecraft": dict(suspend="yes (hibernation)", uniform_underclock="yes (electronics)",
                                  replacement="possible", dilation_unique=False,
                                  cost_to_external_world="reaction time falls by D (hazard response)"),
    "scientific instrument": dict(suspend="gaps in coverage", uniform_underclock="electronics yes; detector physics no",
                                  replacement="yes (sequential instruments)", dilation_unique="coverage without gaps",
                                  cost_to_external_world="time resolution degrades by D; photon rate and energy rise by D"),
    "persistent digital intelligence": dict(suspend="yes", uniform_underclock="yes (exact)", replacement="copy",
                                            dilation_unique=False,
                                            cost_to_external_world="same as underclocking; underclocking also saves power"),
}

# ---------------- C: cost per kg of client to reach D
c2 = c**2
def route_costs(D):
    r = {}
    r["SR flight (one boost, energy at infinity)"] = (D - 1) * c2
    r["SR flight, out and back (no recovery)"] = 2 * (D - 1) * c2
    r["transport to Galactic Centre at 0.01c, then Kerr circular orbit"] = 0.5 * (0.01 * c)**2
    return r
flat = {"cryogenic suspension (cool 1 kg water-like tissue to 77 K, COP 0.1; assumption)": (4.2e3 * 100 + 3.34e5 + 2.0e3 * 196) / 0.1,
        "uniform underclocking (digital)": 0.0,
        "sequential replacement per extra lifetime (manufacturing 1e8 J/kg; assumption)": 1e8}
C = {f"D={D}": route_costs(D) for D in [2.0, 10.8, 100.0, 1e4]}
out["C_route_cost_J_per_kg"] = C
out["C_flat_substitutes_J_per_kg"] = flat
out["C_transport_time_yr_8kpc_at_0.01c"] = 8e3 * 3.0857e16 / (0.01 * c) / 3.15576e7

# ---------------- D: instrument coverage
Dd = {}
for D in [2.0, 10.8, 100.0]:
    for life_yr in [10.0]:
        Dd[f"D={D}"] = dict(external_coverage_yr=D * life_yr, time_resolution_factor=D,
                            photon_rate_factor=D, photon_energy_factor=D,
                            replacements_for_same_coverage=D - 1,
                            replacement_energy_J_per_kg=(D - 1) * 1e8,
                            sr_dilation_energy_J_per_kg=(D - 1) * c2,
                            gc_transport_J_per_kg=0.5 * (0.01 * c)**2,
                            breakeven_D_for_gc_route=1 + 0.5 * (0.01 * c)**2 / 1e8)
out["D_instrument"] = Dd

# ---------------- E: free dilation beyond the ISCO (Kerr prograde, between r_mb and r_isco)
def Vr(r, a, E, L):
    Delta = r * r - 2 * r + a * a
    R = (E * (r * r + a * a) - a * L)**2 - Delta * (r * r + (L - a * E)**2)
    return R / r**4

def lyapunov(r, a):
    E, L = K.circular_E_L(r, a)
    h = 1e-4 * r
    V2 = (Vr(r + h, a, E, L) - 2 * Vr(r, a, E, L) + Vr(r - h, a, E, L)) / h**2
    lam_tau = np.sqrt(max(V2, 0) / 2)
    ut = 1 / K.clock_rate_circular(r, a)
    return lam_tau, lam_tau / ut

Etab = {}
for a in [0.9, 0.998, 0.9999]:
    rmb = 2 - a + 2 * np.sqrt(1 - a); ri = K.r_isco(a); rph = K.r_photon_circular(a)
    rows = []
    for r in np.concatenate([np.linspace(rmb * 1.0005, ri, 12)]):
        E, L = K.circular_E_L(r, a); D = 1 / K.clock_rate_circular(r, a)
        lt, lc = lyapunov(r, a)
        rows.append(dict(r=float(r), D=float(D), E_minus_1=float(E - 1), lyap_proper=float(lt), lyap_coord=float(lc),
                         efold_coord_s_SgrA=float(1 / lc * G * 4.3e6 * Msun / c**3) if lc > 0 else None))
    # where does D reach 2x the ISCO value with E < 1?
    Etab[f"a={a}"] = dict(r_mb=rmb, r_isco=ri, r_photon=rph,
                          D_isco=float(1 / K.clock_rate_circular(ri, a)),
                          D_at_r_mb=float(1 / K.clock_rate_circular(rmb * 1.0005, a)), rows=rows)
out["E_free_dilation_beyond_isco"] = Etab
# Schwarzschild check: r_mb = 4, r_isco = 6, D(4) = 1/sqrt(1 - 3/4) = 2 ; known E(4) = 1
E4, L4 = K.circular_E_L(4.0 * 1.0000001, 0.0)
out["E_check_schwarzschild_rmb"] = dict(E_at_4=float(E4), D_at_4=float(1 / K.clock_rate_circular(4.0 * 1.0000001, 0.0)))
# Schwarzschild analytic check (derived here, M = 1): V'' = 2(6 - r)/(r^3 (r - 3)), so the proper-time exponent is
# lambda_tau = sqrt((6 - r)/(r^3 (r - 3))) and the coordinate exponent is lambda_tau * sqrt(1 - 3/r).
for r in [4.5, 5.0]:
    lt, lc = lyapunov(r, 0.0)
    lt_an = np.sqrt((6 - r) / (r**3 * (r - 3)))
    out.setdefault("E_check_lyapunov", {})[str(r)] = dict(numeric_proper=float(lt), analytic_proper=float(lt_an),
                                                         numeric_coord=float(lc), analytic_coord=float(lt_an * np.sqrt(1 - 3 / r)))

json.dump(out, open(os.path.join(ROOT, "DATA", "E36_active_client.json"), "w"), indent=1, default=float)
print(json.dumps({k: out[k] for k in ["E_check_schwarzschild_rmb", "E_check_lyapunov"]}, indent=1))
for k, v in Etab.items():
    print(k, "r_mb", round(v["r_mb"], 4), "r_isco", round(v["r_isco"], 4), "D_isco", round(v["D_isco"], 2), "D_rmb", round(v["D_at_r_mb"], 2))
    for row in v["rows"][::3]:
        print("   ", {kk: (round(vv, 4) if isinstance(vv, float) else vv) for kk, vv in row.items()})
print(A["tk=60|tjob=3600|trt=43200|D=10.8"])
