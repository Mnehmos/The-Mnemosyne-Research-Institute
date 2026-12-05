"""
CLAUDE-DNUM E33 — Directive 12 item 11 / Directive 14 item 10 / Addendum A item 8: Fermi population model with a physical
gravitational-concealment ceiling.

A  Concealment ceiling (AN). Every watt a civilisation uses ends as heat. Heat is hidden from outside observers only if it
   is absorbed by the hole; the hole's whole thermal sink is P_conceal = 4 sigma T^4 <A_sh> (CLAUDE C07-2), i.e.
   108 pi r_g^2 sigma T^4 (Schwarzschild) or 301 r_g^2 sigma T^4 (a = 0.998). A civilisation of total power P > P_conceal
   radiates at least P - P_conceal to the sky. Radiator temperature limited to <= 3000 K (refractory solids; assumption).
B  Population model (Poisson). N civilisations currently radiating in a target galaxy; log-uniform power distribution;
   a fraction f_g adopt gravitational concealment; hosts are stellar-mass holes (most) or the single SMBH; a waste-heat
   survey detects any un-hidden power above P_det. Null-result upper bounds and a Monte-Carlo sensitivity analysis.
C  Information content of silence: posterior on log10 N with and without knowledge of the detectability.
All population parameters are assumptions, varied over wide ranges; nothing here infers civilisation abundance.
Output: DATA/E33_fermi_concealment.json
"""
import json, os, platform
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G, c, Msun, Lsun, sig = 6.67430e-11, 2.99792458e8, 1.98892e30, 3.828e26, 5.670374419e-8
out = dict(experiment="E33", python=platform.python_version(), numpy=np.__version__)
rg = lambda M: G * M * Msun / c**2
Pc = lambda M, T, kerr=False: (301.0 if kerr else 108 * np.pi) * rg(M)**2 * sig * T**4

HOSTS = {"10 Msun": 10.0, "1e5 Msun (IMBH)": 1e5, "Sgr A* 4.3e6": 4.3e6, "M87* 6.5e9": 6.5e9, "4e10 Msun (largest measured class)": 4e10}
A = {}
for h, M in HOSTS.items():
    for T in [300.0, 1000.0, 3000.0]:
        A[f"{h}|{T:g}K"] = dict(P_conceal_W=Pc(M, T), P_conceal_Lsun=Pc(M, T) / Lsun, P_conceal_kerr_W=Pc(M, T, True))
out["A_ceiling"] = A
L_gal = (1e10 * Lsun, 1e11 * Lsun)
out["A_vs_galaxy"] = {"max_concealable_fraction_of_1e10_Lsun_galaxy (4e10 Msun, 3000 K)": Pc(4e10, 3000) / L_gal[0],
                      "KardashevII_benchmark_W (1 L_sun)": Lsun,
                      "T_needed_to_hide_1_Lsun_at_SgrA*_K": (Lsun / Pc(4.3e6, 1.0))**0.25,
                      "T_needed_to_hide_1_Lsun_at_10Msun_K": (Lsun / Pc(10.0, 1.0))**0.25,
                      "Ghat_limit (Griffith et al. 2015, lit)": "no galaxy in ~1e5 WISE sample reprocesses >85% of starlight into MIR; 50 consistent with >50%"}

# ------------------------------------------------------------------ B: population model
rng = np.random.default_rng(1414)
logP_lo, logP_hi = 13.0, 37.0          # civilisation total power range [W] (assumption; Earth today ~2e13 W)


def p_detect(f_g, logPdet, Tmax=3000.0, smbh_share=1e-3, M_smbh=4.3e6, slope=0.0):
    """Probability that a randomly drawn civilisation is detected by a waste-heat survey with threshold P_det.
    Power density in log P ~ 10^(slope*logP) between logP_lo and logP_hi (slope 0 = log-uniform)."""
    x = np.linspace(logP_lo, logP_hi, 4001)
    w = 10**(slope * (x - logP_hi)); w /= np.trapezoid(w, x)
    seen_conv = np.trapezoid(w * (x >= logPdet), x)
    seen_grav = 0.0
    for share, M in [(1 - smbh_share, 10.0), (smbh_share, M_smbh)]:
        Pcon = Pc(M, Tmax)
        leak = np.log10(np.maximum(10**x - Pcon, 1e-300))         # power that cannot be hidden
        seen_grav += share * np.trapezoid(w * (leak >= logPdet), x)
    return (1 - f_g) * seen_conv + f_g * seen_grav, seen_conv, seen_grav


B = {}
for f_g in [0.0, 0.5, 0.9, 1.0]:
    for logPdet in [24.0, 26.0, 28.0, 30.0]:
        p, pc_, pg_ = p_detect(f_g, logPdet)
        B[f"f_g={f_g}|Pdet=1e{logPdet:g}W"] = dict(p_eff=p, p_conventional=pc_, p_concealed=pg_,
                                                   N95_upper=3.0 / p if p > 0 else None)
out["B_point_cases"] = B

# Monte-Carlo sensitivity: ratio of the 95 % upper bound with gravitational concealment to that without
S = []
for _ in range(4000):
    f_g = rng.uniform(0, 1); logPdet = rng.uniform(22, 32); Tmax = 10**rng.uniform(np.log10(300), np.log10(3000))
    share = 10**rng.uniform(-6, -1); Msm = 10**rng.uniform(5, 10.6); slope = rng.uniform(-0.5, 0.2)
    p_with = p_detect(f_g, logPdet, Tmax, share, Msm, slope)[0]
    p_without = p_detect(0.0, logPdet, Tmax, share, Msm, slope)[0]
    if p_with > 0:
        S.append(p_without / p_with)
S = np.array(S)
out["B_sensitivity"] = dict(samples=int(S.size), N95_ratio_with_over_without_median=float(np.median(S)),
                            p95=float(np.percentile(S, 95)), p99=float(np.percentile(S, 99)), max=float(S.max()),
                            note="ratio = how much gravitational concealment loosens the null-result upper bound on N")

W = {}
for M in [4.3e6, 6.5e9, 4e10]:
    for T in [1000.0, 3000.0]:
        for logPdet in [24.0, 28.0, 32.0]:
            pw = p_detect(1.0, logPdet, T, 1.0, M)[0]; po = p_detect(0.0, logPdet, T, 1.0, M)[0]
            W[f"all_at_SMBH M={M:g}|T={T:g}|Pdet=1e{logPdet:g}"] = dict(N95_ratio=po / pw if pw > 0 else None,
                                                                         window_decades=max(0.0, np.log10(Pc(M, T)) - logPdet))
out["B_worst_case_all_concealed_at_one_SMBH"] = W

# ------------------------------------------------------------------ C: information content of silence
logN = np.linspace(-3, 9, 2401)
prior = np.ones_like(logN) / np.trapezoid(np.ones_like(logN), logN)


def post(p_eff_samples):
    like = np.mean(np.exp(-np.outer(10**logN, p_eff_samples)), axis=1)
    q = prior * like; q /= np.trapezoid(q, logN); return q


def ub95(q):
    cdf = np.cumsum(q) * (logN[1] - logN[0]); return float(logN[np.searchsorted(cdf, 0.95)])


def kl_bits(q):
    m = q > 0; return float(np.trapezoid(q[m] * np.log2(q[m] / prior[m]), logN[m]))


Cres = {}
for label, ps in {"p_eff known = 1e-3": np.array([1e-3]),
                  "p_eff known = 1e-6": np.array([1e-6]),
                  "p_eff log-uniform 1e-9..1e-1": 10**rng.uniform(-9, -1, 4000),
                  "p_eff log-uniform 1e-12..1": 10**rng.uniform(-12, 0, 4000)}.items():
    q = post(ps)
    Cres[label] = dict(log10N_95_upper=ub95(q), information_gain_bits=kl_bits(q))
out["C_silence"] = Cres

json.dump(out, open(os.path.join(ROOT, "DATA", "E33_fermi_concealment.json"), "w"), indent=1, default=float)
for k, v in A.items(): print(k, f"{v['P_conceal_W']:.3g} W = {v['P_conceal_Lsun']:.3g} Lsun")
print(json.dumps(out["A_vs_galaxy"], indent=0, default=float))
for k, v in B.items(): print(k, {a: (f"{b:.3g}" if isinstance(b, float) else b) for a, b in v.items()})
print(out["B_sensitivity"]); [print(k, v) for k, v in W.items()]; print(Cres)
