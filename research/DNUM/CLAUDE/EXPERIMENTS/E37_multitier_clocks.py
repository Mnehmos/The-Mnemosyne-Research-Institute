"""
CLAUDE-DNUM E37 — Directive 15 item 3 (NEON Q-NEW-03): multilevel clock architectures.

Host: Kerr a = 0.998, M = 4.3e6 Msun (Sgr A*-like). Nodes on prograde equatorial circular orbits (stable r >= r_isco;
bound-unstable r_mb < r < r_isco under active control, E36-E). Clock ratio D(r) = u^t relative to far observers.
A  Tier placement for target D values, and radial light-travel coordinate times between tiers (principal null
   congruence, dt/dr = (r^2 + a^2)/Delta; aligned azimuths, i.e. best case).
B  Emulation test: a service needing ratio rho relative to a client at D_c. Two-node emulation puts the service far
   away (r_far) and underclocks it by D_c/rho... (digital only). A three-tier network places the service at D_s = D_c/rho.
   Compare the client-experienced round trip.
C  Autonomy demand on the fastest node when a non-scalable supervisor (human) sits at tier D_m: horizon in the fast
   node's proper time = D_m * h + t_rt(m -> far).
D  Reliability of relayed chains and a resource-allocation example (archive, habitat, compute) with non-scalable members.
Output: DATA/E37_multitier_clocks.json
"""
import json, os, sys, platform
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "IMPLEMENTATIONS"))
from dnum import kerr as K
G, c, Msun = 6.67430e-11, 2.99792458e8, 1.98892e30
a = 0.998; M = 4.3e6 * Msun; tg = G * M / c**3
rmb = 2 - a + 2 * np.sqrt(1 - a); ri = K.r_isco(a)
out = dict(experiment="E37", python=platform.python_version(), host=dict(a=a, M_Msun=4.3e6, tg_s=tg, r_mb=rmb, r_isco=ri))

Dof = lambda r: 1 / K.clock_rate_circular(r, a)
def r_for_D(D):
    return brentq(lambda r: Dof(r) - D, rmb * 1.0001, 1e7)
def t_light(r1, r2):                      # coordinate time (units of tg), one way
    f = lambda r: (r * r + a * a) / (r * r - 2 * r + a * a)
    return quad(f, min(r1, r2), max(r1, r2), limit=200)[0]
r_far = 1e3

# ---------------- A
A = {}
for D in [1.01, 1.1, 1.5, 2.0, 3.0, 5.0, 10.0, 20.0, 40.0]:
    r = r_for_D(D)
    A[f"D={D}"] = dict(r=r, stable=bool(r >= ri), t_rt_to_far_s=2 * t_light(r, r_far) * tg,
                       t_rt_to_far_client_s=2 * t_light(r, r_far) * tg / D)
out["A_tiers"] = A

# ---------------- B emulation latency
B = {}
for Dc in [10.0, 40.0]:
    rc = r_for_D(Dc)
    for rho in [1.5, 2.0, 4.0, 8.0]:
        Ds = Dc / rho; rs = r_for_D(Ds)
        three = 2 * t_light(rc, rs) * tg / Dc
        two = 2 * t_light(rc, r_far) * tg / Dc
        B[f"Dc={Dc}|rho={rho}"] = dict(r_client=rc, r_service=rs, rt_client_s_three_tier=three, rt_client_s_two_node=two,
                                       latency_gain=two / three)
out["B_emulation_latency"] = B

# ---------------- C autonomy demand on far node with a human supervisor (decision time h = 1 s, own proper time)
h = 1.0; Cc = {}
for Dc in [10.0, 40.0]:
    rc = r_for_D(Dc)
    direct = Dc * h + 2 * t_light(rc, r_far) * tg
    for Dm in [1.5, 3.0, 5.0]:
        rm = r_for_D(Dm)
        via = Dm * h + 2 * t_light(rm, r_far) * tg
        Cc[f"Dc={Dc}|Dm={Dm}"] = dict(far_autonomy_s_direct=direct, far_autonomy_s_with_mid_supervisor=via,
                                      reduction=direct / via,
                                      client_to_mid_ratio=Dc / Dm)
out["C_autonomy"] = Cc

# ---------------- D reliability and allocation
Dr = {}
for Av in [0.99, 0.999]:
    for k in [1, 2, 3, 5]:
        Dr[f"A={Av}|hops={k}"] = Av**k
out["D_chain_availability"] = Dr
# allocation example: archive wants D >= 30 (preservation of non-scalable media), habitat (biological) wants D in [5, 12]
# relative to the outside world, compute wants D = 1. Two-node systems can serve at most two of three distinct D bands.
need = {"archive": (30.0, 45.0), "habitat": (5.0, 12.0), "compute": (1.0, 1.01)}
plan = {kk: dict(D=float(np.mean(v)) if kk != "compute" else 1.0) for kk, v in need.items()}
for kk in ["archive", "habitat"]:
    plan[kk]["r"] = r_for_D(plan[kk]["D"]); plan[kk]["stable"] = bool(plan[kk]["r"] >= ri)
plan["compute"]["r"] = r_far
plan["archive_to_habitat_ratio"] = plan["archive"]["D"] / plan["habitat"]["D"]
plan["habitat_to_compute_rt_s_habitat_clock"] = 2 * t_light(plan["habitat"]["r"], r_far) * tg / plan["habitat"]["D"]
plan["archive_to_habitat_rt_s_habitat_clock"] = 2 * t_light(plan["archive"]["r"], plan["habitat"]["r"]) * tg / plan["habitat"]["D"]
out["D_allocation_example"] = plan

json.dump(out, open(os.path.join(ROOT, "DATA", "E37_multitier_clocks.json"), "w"), indent=1, default=float)
for k in ["A_tiers", "B_emulation_latency", "C_autonomy", "D_allocation_example"]:
    print(k);
    for kk, vv in out[k].items():
        print("  ", kk, {x: (round(y, 4) if isinstance(y, float) else y) for x, y in vv.items()} if isinstance(vv, dict) else vv)
