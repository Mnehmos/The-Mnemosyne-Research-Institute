"""
CLAUDE-DNUM E13 — Kerr constants, helical identity, coupled Penrose modes, H09 cycle ledger,
and the Kerr Class I ceiling (tests NEON CP03 sec. 3-4; part of OQ-11).

G = c = M = 1 (r_g = 1).  a = 0.998 unless stated.
  E13-A  r_+, Omega_H, r_ISCO, Omega_ISCO, Gamma = 1/u^t, e_ISCO, l_ISCO, ZAMO lapse, gamma_rain (E=1, L=0).
  E13-B  Helical identity  dE - Omega dL = Gamma * Pi  on the CP02 E08-E channels (full precision).
         Rates there are per unit LOCAL emitted energy; per unit distant time multiply by Gamma.
  E13-C  NEON coupled-mode table; orbital response of a self-powered station (rest mass decreases by the
         local emitted energy): specific angular momentum change d l per unit local energy, by channel mix.
  E13-D  H09 closed cycle: symbolic Killing-work ledger; delta_loss threshold; break-even Delta h / c^2;
         static (g) vs helical (Gamma, E - Omega L) accounting.
  E13-E  Class I ceiling for emitters with g <= 1 (e.g. static observers outside the ergoregion):
         P_I <= 4 sigma T^4 <A_shadow>, <A_shadow> = inclination-averaged capture cross-section (Bardeen).
Output: DATA/E13_kerr_coupled_modes.json
"""
import json, os, platform
import numpy as np
import sympy as sp

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E13", python=platform.python_version(), numpy=np.__version__, sympy=sp.__version__)
a = 0.998


def isco(a):
    Z1 = 1 + (1 - a * a) ** (1 / 3) * ((1 + a) ** (1 / 3) + (1 - a) ** (1 / 3))
    Z2 = np.sqrt(3 * a * a + Z1 * Z1)
    return 3 + Z2 - np.sqrt((3 - Z1) * (3 + Z1 + 2 * Z2))


def circ(r, a):
    s = np.sqrt(r)
    den = r ** 0.75 * np.sqrt(r ** 1.5 - 3 * s + 2 * a)
    E = (r ** 1.5 - 2 * s + a) / den
    L = (r * r - 2 * a * s + a * a) / den
    Om = 1 / (r ** 1.5 + a)
    ut = (r ** 1.5 + a) / den
    return E, L, Om, 1 / ut


rp = 1 + np.sqrt(1 - a * a)
OmH = a / (2 * rp)
ri = isco(a)
e, l, Om, Gam = circ(ri, a)
Sig, Del = ri ** 2, ri ** 2 - 2 * ri + a * a
A = (ri ** 2 + a * a) ** 2 - a * a * Del
alpha = np.sqrt(Sig * Del / A)
gam_rain = 1 / alpha                     # E = 1, L = 0: ZAMO energy (E - omega L)/alpha
out["E13-A"] = dict(r_plus=rp, Omega_H=OmH, r_isco=ri, Omega_isco=Om, Gamma=Gam, e_isco=e, l_isco=l, eta_acc=1 - e,
                    e_minus_Omega_l=e - Om * l, alpha_zamo=alpha, gamma_rain=gam_rain, four_gamma2=4 * gam_rain ** 2,
                    beta_rain=np.sqrt(1 - 1 / gam_rain ** 2),
                    exact_double_doppler=float((gam_rain * (1 - np.sqrt(1 - 1 / gam_rain ** 2))) ** 2) ** -1)

# ---- B: helical identity on CP02 numbers ----
e8 = json.load(open(os.path.join(ROOT, "DATA", "E08_global_throughput.json")))["E08-E"]["circular"]
B = {}
for ch in ["classI", "classII", "negE", "escaping", "captured"]:
    Pi, K, Lz = e8[f"Pi_{ch}_sr"], e8[f"Killing_{ch}"], e8[f"Lz_{ch}"]
    lhs, rhs = K - Om * Lz, e8["clock_rate"] * Pi
    B[ch] = dict(Pi=Pi, E=K, L=Lz, E_minus_OmL=lhs, Gamma_Pi=rhs, rel_resid=abs(lhs - rhs) / rhs,
                 E_minus_OmH_L=K - OmH * Lz)
out["E13-B"] = dict(channels=B, clock_rate_E08=e8["clock_rate"], Gamma_analytic=Gam,
                    note="E08 weights are per unit local emitted energy; per distant time multiply by Gamma")

# ---- C: coupled modes ----
pos = {k: B["classI"][k] + B["classII"][k] for k in ["Pi", "E", "L"]}
neg = {k: B["negE"][k] for k in ["Pi", "E", "L"]}
modes = {}
wt = neg["L"] / (neg["L"] - pos["L"])                  # zero net L into hole: w pos.L + (1-w) neg.L = 0
wm = neg["E"] / (neg["E"] - pos["E"])                  # zero net E
for name, w in [("torque_balanced", wt), ("constant_mass", wm), ("pure_penrose", 0.0), ("pure_positive", 1.0)]:
    # a radiator element of unit area devoted to group g emits g's full projected solid angle;
    # 'w' is the fraction of radiator AREA (NEON's definition)
    dE = w * pos["E"] + (1 - w) * neg["E"]
    dL = w * pos["L"] + (1 - w) * neg["L"]
    Pi = w * pos["Pi"] + (1 - w) * neg["Pi"]
    # self-powered station: d(mu) = -Pi (local energy, c = 1); station gains -dE, -dL.
    mu_dl = -dL + l * Pi            # mu * d(l) per unit (sigma T^4/pi) local emission time
    mu_de = -dE + e * Pi
    modes[name] = dict(w_plus=w, net_E_hole=dE, net_L_hole=dL, Pi=Pi, Gamma_Pi=Gam * Pi,
                       E_over_GammaPi=dE / (Gam * Pi), L_over_GammaPi=dL / (Gam * Pi),
                       station_mu_dl=mu_dl, station_mu_de=mu_de, de_minus_Omega_dl=mu_de - Om * mu_dl)
out["E13-C"] = dict(positive_group=pos, negE_group=neg, modes=modes,
                    note=("At the ISCO dl/dr = 0 and l is minimal: any mix with station_mu_dl > 0 moves the station "
                          "off the ISCO outward; station_mu_dl < 0 would plunge it. de - Omega dl = 0 confirms the "
                          "orbit stays circular to first order."))

# ---- D: H09 cycle ledger ----
g, m0, dQ, c2 = sp.symbols("g m0 dQ c2", positive=True)
W_down = (1 - g) * (m0 * c2 + dQ)
W_up = (1 - g) * m0 * c2
W_pump = g * dQ * (1 / g - 1)
net = sp.simplify(W_down - W_up - W_pump)
dh_c2 = 1e6 / 299792458.0 ** 2
thr = lambda gin, ein, x=dh_c2: x * (1 / gin - 1) / (1 - ein)
D = dict(net_killing_work_symbolic=str(net), delta_h_over_c2=dh_c2,
         delta_max_neon_mixed=thr(Gam, e), delta_max_helical=dh_c2 * (1 / Gam - 1) / (1 - Gam),
         breakeven_dh_over_c2_for_delta=dict({f"{d:g}": d * (1 - e) / (1 / Gam - 1) for d in [1e-3, 1e-2, 0.1, 0.5, 1.0]}),
         breakeven_T_proton_gas_K={f"{d:g}": (d * (1 - e) / (1 / Gam - 1)) * 0.938272e9 / (2.5 * 8.617333e-5)
                                   for d in [1e-2, 0.1]},
         note=("NEON pairs the co-rotating redshift Gamma with the Killing-energy deficit 1 - e. In consistent helical "
               "accounting (conserved E - Omega L) the carrier deficit is 1 - Gamma, which lowers the threshold by "
               "(1-e)/(1-Gamma). Both are ~1e-10."))
out["E13-D"] = D


# ---- E: Class I ceiling via shadow area ----
def shadow_area(a, th, n=40000):
    if a == 0:
        return 27 * np.pi
    # spherical photon orbit radii: prograde r1, retrograde r2
    r1 = 2 * (1 + np.cos(2 / 3 * np.arccos(-a)))
    r2 = 2 * (1 + np.cos(2 / 3 * np.arccos(a)))
    r = np.linspace(r1, r2, n)
    xi = -(r ** 3 - 3 * r ** 2 + a * a * r + a * a) / (a * (r - 1))
    eta = r ** 3 * (4 * a * a - r * (r - 3) ** 2) / (a * a * (r - 1) ** 2)
    al = -xi / np.sin(th)
    b2 = eta + a * a * np.cos(th) ** 2 - xi ** 2 / np.tan(th) ** 2
    ok = b2 >= 0
    al, be = al[ok], np.sqrt(b2[ok])
    o = np.argsort(al)
    al, be = al[o], be[o]
    return 2 * np.trapezoid(be, al)


E = {}
for aa in [0.0, 0.5, 0.9, 0.998]:
    ths = np.linspace(1e-3, np.pi / 2, 721)
    areas = np.array([shadow_area(aa, t) for t in ths])
    avg = np.trapezoid(areas * np.sin(ths), ths) / np.trapezoid(np.sin(ths), ths)
    E[f"a={aa}"] = dict(A_shadow_pole=float(areas[0]), A_shadow_equator=float(areas[-1]), A_avg=float(avg),
                        classI_ceiling_pi_units=float(4 * avg / np.pi), ratio_to_schw=float(avg / (27 * np.pi)))
out["E13-E"] = dict(rows=E, note="P_I <= (sigma T^4/pi) * 4 pi <A> = 4 sigma T^4 <A>; Schwarzschild: 108 pi sigma T^4 r_g^2")
json.dump(out, open(os.path.join(ROOT, "DATA", "E13_kerr_coupled_modes.json"), "w"), indent=1, default=float)
for k in ["E13-A", "E13-B", "E13-C", "E13-D", "E13-E"]:
    print(k, json.dumps(out[k], indent=1, default=float))
