"""
CLAUDE-DNUM E31 — Directive 14 items 4, 5, 8, 11: Relativistic Computational Engineering (RCE) screens.

A  Routes to a clock ratio D = dt/dtau (client slow, reference clock at infinity) and their physical cost per kg of client
   hardware: static hover (rocket or self-supported shell), Schwarzschild circular geodesics (stable / unstable),
   near-extremal Kerr ISCO, special-relativistic flight.
B  Throughput and break-even: remote (fast) coprocessor vs (i) D local processors, (ii) an ideally suspended local client
   (duty cycle 1/D). Round-trip latency from the tortoise coordinate.
C  Channel: downlink blueshift / uplink redshift scaling of frequency, rate, received power, SNR, Shannon capacity;
   instruction starvation of the fast side; orbital Doppler swing of a Schwarzschild orbiting client.
D  Feedback control: unstable plant on the fast side, sampled and delayed control from the slow client vs an autonomous
   local controller with stale model updates (simulation).
E  Slow-clock 'preservation' services: intrinsic vs externally driven degradation per coordinate time, compared with
   cryogenic (Arrhenius) suspension.
Units: G = c = 1 and lengths in r_g = GM/c^2 unless stated; SI conversions explicit.
Output: DATA/E31_rce_clock_domains.json
"""
import json, os, platform
import numpy as np
from scipy.optimize import brentq

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G, c, Msun, kB, eV = 6.67430e-11, 2.99792458e8, 1.98892e30, 1.380649e-23, 1.602176634e-19
out = dict(experiment="E31", python=platform.python_version(), numpy=np.__version__)
rg = lambda M_sun: G * M_sun * Msun / c**2
HOSTS = {"10Msun": 10.0, "SgrA*": 4.3e6, "M87*": 6.5e9}

# ------------------------------------------------------------------ A: routes to a clock ratio D
f = lambda r: 1 - 2 / r
r_static = lambda D: 2 / (1 - 1 / D**2)                      # 1/sqrt(f) = D
a_static = lambda r: 1 / (r**2 * np.sqrt(f(r)))               # proper acceleration of a static observer (units c^2/r_g)
D_orbit = lambda r: 1 / np.sqrt(1 - 3 / r)                    # u^t of a Schwarzschild circular geodesic
E_orbit = lambda r: (1 - 2 / r) / np.sqrt(1 - 3 / r)          # specific Killing energy
r_orbit = lambda D: 3 / (1 - 1 / D**2)


def lyapunov_t(r, rel=1e-4):
    """Instability rate of a circular timelike geodesic per unit coordinate time (r < 6), from V''."""
    L2 = r**2 / (r - 3)
    V = lambda x: (1 - 2 / x) * (1 + L2 / x**2)
    h = rel * r
    Vpp = (V(r + h) - 2 * V(r) + V(r - h)) / h**2
    lam_tau = np.sqrt(max(-Vpp / 2, 0.0))
    return lam_tau / D_orbit(r)


kerr = json.load(open(os.path.join(ROOT, "DATA", "E27_audit_triage_bounds.json")))["I2_temporal_separation"]


def r_isco(a):
    z1 = 1 + (1 - a*a)**(1/3)*((1 + a)**(1/3) + (1 - a)**(1/3)); z2 = np.sqrt(3*a*a + z1*z1)
    return 3 + z2 - np.sqrt((3 - z1)*(3 + z1 + 2*z2))


def E_circ(r, a):
    x = np.sqrt(r); return (x**3 - 2*x + a)/(x**1.5*np.sqrt(x**3 - 3*x + 2*a))


routes = {}
for D in [1.2, 1.414, 2.0, 2.236, 3.0, 10.0, 100.0]:
    row = {}
    rs = r_static(D)
    row["static_r"] = rs
    row["static_accel_c2_over_rg"] = a_static(rs)
    row["static_accel_SI"] = {h: a_static(rs) * c**2 / rg(m) for h, m in HOSTS.items()}
    row["photon_rocket_hover_power_W_per_kg"] = {h: a_static(rs) * c**2 / rg(m) * c for h, m in HOSTS.items()}
    row["self_supported_shell_allowed (DEC, r>=2.5)"] = bool(rs >= 2.5)
    ro = r_orbit(D)
    row["orbit_r"] = ro
    row["orbit_stable"] = bool(ro >= 6)
    row["orbit_energy_cost_mc2 (E-1, + = must supply)"] = E_orbit(ro) - 1
    row["orbit_instability_efold_time_rg_over_c"] = (1 / lyapunov_t(ro)) if ro < 6 else None
    row["SR_flight_energy_cost_mc2 (gamma-1)"] = D - 1
    routes[f"D={D}"] = row
out["A_routes"] = routes
out["A_lyapunov_convergence (r=4, step 1e-3 vs 1e-5)"] = abs(lyapunov_t(4.0, 1e-3) / lyapunov_t(4.0, 1e-5) - 1)
out["A_kerr_isco"] = {a: dict(r_isco=v["r_isco"], D=v["dilation_isco"], E_isco=E_circ(r_isco(float(a)), float(a)),
                              energy_cost_mc2=E_circ(r_isco(float(a)), float(a)) - 1)
                      for a, v in kerr.items()}
out["A_max_D"] = {"self_supported_static_shell (DEC r>=2.5)": 1 / np.sqrt(f(2.5)),
                  "stable_Schwarzschild_orbit (ISCO)": D_orbit(6.0),
                  "stable_Kerr_ISCO_a0.998 (Thorne limit)": kerr["0.998"]["dilation_isco"]}
# lifetime operating energy of 1 kg of computing hardware, for scale (assumption: 1 kW/kg for 10 yr)
E_life = 1e3 * 10 * 3.15576e7
out["A_scale"] = {"hardware_lifetime_energy_J_per_kg (assumed 1 kW/kg, 10 yr)": E_life,
                  "c2_J_per_kg": c**2, "ratio_c2_over_lifetime_energy": c**2 / E_life}

# ------------------------------------------------------------------ B: throughput and break-even
rstar = lambda r: r + 2 * np.log(r / 2 - 1)


def t_roundtrip(r_client, r_far=1000.0):
    return 2 * (rstar(r_far) - rstar(r_client))                # radial null round trip, coordinate time, units r_g/c


B = {}
for D, r_c in [(2.0, r_static(2.0)), (10.8, None)]:
    for h, m in HOSTS.items():
        rc = r_c if r_c else kerr["0.998"]["r_isco"] + 2.0   # Kerr: use Schwarzschild tortoise as an order-of-magnitude proxy
        trt = t_roundtrip(rc) * rg(m) / c
        for Wsec in [1e-3, 1.0, 3600.0, 86400.0 * 365]:
            S = D / (1 + trt / Wsec)                          # speed-up in client proper time; one round trip per job
            B[f"D{D}|{h}|job{Wsec:g}s"] = dict(t_roundtrip_s=trt, speedup_remote=S, speedup_suspended_local=D,
                                               speedup_D_local_processors=D)
out["B_breakeven"] = B
out["B_theorem"] = ("For any job of W operations on a processor of rate R, a slow client at clock ratio D sees turnaround "
                    "(W/R + t_rt)/D of its proper time. An ideally suspended local client (duty cycle 1/D) sees W/(R D). "
                    "The remote architecture never beats ideal suspension; it equals it only as t_rt R/W -> 0.")

# ------------------------------------------------------------------ C: channel
C = {}
for D in [1.414, 2.236, 10.8]:
    for snr0 in [1.0, 100.0]:
        C[f"D{D}|SNR{snr0:g}"] = dict(
            downlink_freq_factor=D, downlink_power_per_client_time=D**2, downlink_SNR_factor_fixed_Trx=D,
            downlink_capacity_per_client_s_over_B=D * np.log2(1 + D * snr0),
            downlink_capacity_per_coord_s_over_B=np.log2(1 + D * snr0),
            uplink_capacity_per_coord_s_over_B=(1 / D) * np.log2(1 + snr0 / D),
            flat_capacity_over_B=np.log2(1 + snr0))
out["C_channel"] = C
out["C_starvation"] = ("Under direct control, a slow client issuing I_c instructions per proper second delivers I_c/D per "
                       "coordinate second; a remote side needing I_req per second is utilised at U = min(1, I_c/(D I_req)). "
                       "Full utilisation requires each instruction to carry >= D I_req/I_c units of autonomous work.")


def doppler_swing(r):
    """Range of g = E_inf/E_emit for photons reaching infinity from a Schwarzschild circular orbiter (equatorial)."""
    ut = D_orbit(r); Om = r**-1.5; bm = r / np.sqrt(f(r))
    return 1 / (ut * (1 + Om * bm)), 1 / (ut * (1 - Om * bm))


out["C_orbital_doppler"] = {str(r): dict(zip(["g_min", "g_max"], doppler_swing(r))) | {"swing": doppler_swing(r)[1] / doppler_swing(r)[0]}
                            for r in [4.0, 6.0, 10.0, 30.0, 100.0]}

# ------------------------------------------------------------------ D: feedback control simulation
rng = np.random.default_rng(14)


def spectral_radius_best(lam_h, d, Ks=np.linspace(0.0, 4.0, 801)):
    """x_{k+1} = a x_k - b K x_{k-d}; return min over K of the spectral radius (companion matrix)."""
    a = np.exp(lam_h); b = (a - 1)
    best = np.inf
    for K in Ks:
        A = np.zeros((d + 1, d + 1)); A[0, 0] = a; A[0, d] -= b * K
        A[1:, :-1] += np.eye(d)
        best = min(best, max(abs(np.linalg.eigvals(A))))
    return best


D_map = {}
for lam_h in [0.05, 0.2, 0.5, 1.0, 2.0]:
    for d in [0, 1, 2, 4, 8]:
        D_map[f"lam_h={lam_h}|delay_steps={d}"] = spectral_radius_best(lam_h, d)
out["D_direct_control_min_spectral_radius"] = D_map


def best_gain(lam_h, d, Ks=np.linspace(0.0, 4.0, 401)):
    a = np.exp(lam_h); b = a - 1; best = (np.inf, 0.0)
    for K in Ks:
        A = np.zeros((d + 1, d + 1)); A[0, 0] = a; A[0, d] -= b * K; A[1:, :-1] += np.eye(d)
        best = min(best, (max(abs(np.linalg.eigvals(A))), K))
    return best


def simulate(D, lam0=1.0, h_c=0.05, trt=0.2, T=80.0, dt=0.005, drift=0.3, mode="direct"):
    """Remote unstable plant dx = lam(t) x dt + u dt + noise (fast-side coordinate time, units 1/lam0).
    direct: the slow client samples every D*h_c, its command arrives trt later and is held (zero-order hold); the gain is
            the best discrete-time gain for (lam0*D*h_c, ceil(trt/(D*h_c))) delay steps.
    autonomous: a local loop on the fast side (period dt) uses a model of lam refreshed every D*h_c + trt by the client."""
    h = D * h_c; d = int(np.ceil(trt / h - 1e-12)); rho, K = best_gain(lam0 * h, d)
    n = int(T / dt); x = 0.1; lam = lam0; lam_model = lam0; xs = []
    next_cmd = 0.0; u = 0.0; pending = []
    for k in range(n):
        t = k * dt
        lam += drift * np.sqrt(dt) * rng.standard_normal() * 0.3
        if mode == "direct":
            if t >= next_cmd - 1e-12:
                pending.append((t + trt, -K * lam0 * x)); next_cmd = t + h
            while pending and pending[0][0] <= t + 1e-12:
                u = pending.pop(0)[1]
        else:
            if t >= next_cmd - 1e-12:
                pending.append((t + trt, lam)); next_cmd = t + h
            while pending and pending[0][0] <= t + 1e-12:
                lam_model = pending.pop(0)[1]
            u = -(lam_model + 2.0) * x
        x += (lam * x + u) * dt + 0.01 * np.sqrt(dt) * rng.standard_normal()
        if abs(x) > 1e6:
            return float("inf"), rho
        xs.append(x)
    return float(np.sqrt(np.mean(np.square(xs[n // 2:])))), rho


sim = {}
for D in [1.0, 2.0, 5.0, 10.8, 20.0, 30.0]:
    for mode in ["direct", "autonomous"]:
        res = [simulate(D, mode=mode) for _ in range(8)]
        vals = np.array([r[0] for r in res])
        sim[f"D{D}|{mode}"] = dict(rms_median=float(np.median(vals)), diverged=int(np.sum(~np.isfinite(vals))), runs=8,
                                   design_spectral_radius=float(res[0][1]) if mode == "direct" else None,
                                   lam0_times_h_plus_trt=float(D * 0.05 + 0.2))
out["D_simulation"] = sim
scan = [(D, best_gain(0.05 * D, int(np.ceil(0.2 / (0.05 * D) - 1e-12)))[0]) for D in np.arange(1.0, 40.01, 0.25)]
out["D_direct_design_threshold_D (lam0 h_c = 0.05, lam0 trt = 0.2)"] = next(D for D, r in scan if r >= 1.0)

# ------------------------------------------------------------------ E: slow-clock preservation services
def sky_fraction_static(r):
    s = np.sqrt(27 * f(r)) / r
    alpha = np.arcsin(min(s, 1.0))
    if r < 3:
        alpha = np.pi - alpha
    return 1 - (1 - np.cos(alpha)) / 2                         # fraction of the local sky NOT occupied by the shadow


E = {}
for D in [1.118, 1.414, 2.0, 2.236, 3.0, 10.0]:
    r = r_static(D)
    E[f"D={D}"] = dict(r=r, intrinsic_rate_per_coord_time=1 / D,
                       external_isotropic_photon_dose_per_coord_time=D**3 * sky_fraction_static(r),
                       sky_fraction=sky_fraction_static(r))
Ea = 1.0
E["arrhenius_1eV_300K_to_77K"] = float(np.exp(Ea * eV / kB * (1 / 77 - 1 / 300)))
E["arrhenius_0.5eV_300K_to_200K"] = float(np.exp(0.5 * eV / kB * (1 / 200 - 1 / 300)))
out["E_preservation"] = E

json.dump(out, open(os.path.join(ROOT, "DATA", "E31_rce_clock_domains.json"), "w"), indent=1, default=float)
# ------------------------------------------------------------------ console summary
print("max D:", out["A_max_D"])
for k in ["D=2.0", "D=10.0", "D=100.0"]:
    r = routes[k]; print(k, "static r", round(r["static_r"], 4), "a(SgrA*)", f"{r['static_accel_SI']['SgrA*']:.2e}",
                         "a(M87*)", f"{r['static_accel_SI']['M87*']:.2e}", "orbit r", round(r["orbit_r"], 4),
                         "E-1", round(r["orbit_energy_cost_mc2 (E-1, + = must supply)"], 4), "efold",
                         r["orbit_instability_efold_time_rg_over_c"])
print("kerr", {a: (round(v["D"], 2), round(v["energy_cost_mc2"], 4)) for a, v in out["A_kerr_isco"].items()})
for k, v in B.items():
    if "job1s" in k or "job3600s" in k: print(k, f"trt={v['t_roundtrip_s']:.3g}s S={v['speedup_remote']:.3g}")
print("doppler", {k: round(v["swing"], 3) for k, v in out["C_orbital_doppler"].items()})
print("control map", {k: round(v, 3) for k, v in D_map.items()})
print("sim", sim); print("threshold D", out["D_direct_design_threshold_D (lam0 h_c = 0.05, lam0 trt = 0.2)"])
print("preservation", json.dumps(E, indent=0, default=float))
