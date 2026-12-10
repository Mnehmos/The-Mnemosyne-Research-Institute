"""
CLAUDE-DNUM E150 (single-cycle ignition, thin-wall false vacuum in the effective exterior; continues E134b) and
E151 (timescale viability criterion).  PRS13 / VO10 items 8–9.

E150 model (Israel thin wall, G = c = 1, units M = 1): de Sitter interior f_in = 1 - H^2 R^2, effective exterior
f_out = 1 - 2/R + beta/R^4 (CP25 E128 form, beta = 3M^2/(2 pi rho_c)), wall tension sigma, k = 4 pi sigma.
   Rdot^2 + V(R) = 0,   V = f_out - beta_out^2,   beta_out = (f_in - f_out - k^2 R^2)/(2 k R),  beta_in = (f_in - f_out + k^2 R^2)/(2 k R)
(standard Blau–Guendelman–Guth form; recalled, the papers are not accessible here).  sign(beta_out) is the side of the exterior
the wall's outward normal points into (+: increasing r, i.e. 'our' side in a static region).
Exact statement checked (1-D mechanics + time reversal): every wall trajectory that reaches R -> inf in the future either
(i) lies in a component [0, inf) of {V <= 0}, so it starts at R = 0, or (ii) lies in [R2, inf) with R2 > 0, so it came from
R = inf in the past (time-symmetric bounce).  No trajectory starts at a finite R > 0 from a regular state and grows without bound.
So classical ignition needs an initial singularity at R = 0 (where the effective exterior has curvature ~ beta/r^6) or past
infinity, as in Farhi–Guth, EVEN THOUGH the effective exterior violates the NEC near r_- (E146). Quantum nucleation
(Farhi–Guth–Guven / Fischler–Morgan–Polchinski) is outside this computation.
PRE-REGISTERED:
 H150a  over a grid H in [1e-3, 1e2], k in [1e-3, 1e2] (beta = 0.02 and 1e-6), every {V <= 0} component that is unbounded above
        is of type (i) or (ii); none is of a third type.  (Holds by construction of 1-D motion; the scan records which regions
        the turning point R2 occupies and the sign of beta_out there.)
 H150b  for type (ii) the turning point R2 with beta_out(R2) > 0 and R2 > r_+ exists only for parameters where the false vacuum
        is 'small' (classical Schwarzschild result: the bubble then does not inflate into our sheet). Recorded, not asserted.
E151: timescales for M in {10, 4.3e6, 1e9} Msun and rho_c in {1e70 kg/m^3 (toy), 2.11355e96 kg/m^3 (Planck)}.
Output: DATA/E150_151_ignition_timescales.json
"""
import json, os, math
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def potential(R, H, k, beta):
    fo = 1 - 2 / R + beta / R**4; fi = 1 - H * H * R * R
    bo = (fi - fo - k * k * R * R) / (2 * k * R); bi = (fi - fo + k * k * R * R) / (2 * k * R)
    return fo - bo * bo, bo, bi, fo


def horizons(beta):
    R = np.logspace(-6, 2, 400001); fo = 1 - 2 / R + beta / R**4
    idx = np.where(np.sign(fo[1:]) != np.sign(fo[:-1]))[0]
    return [float(R[i]) for i in idx]


def classify(H, k, beta, Rmin=1e-5, Rmax=1e5, n=200001):
    R = np.logspace(math.log10(Rmin), math.log10(Rmax), n)
    V, bo, bi, fo = potential(R, H, k, beta)
    allowed = V <= 0
    comps = []; i = 0
    while i < n:
        if allowed[i]:
            j = i
            while j + 1 < n and allowed[j + 1]:
                j += 1
            comps.append((i, j)); i = j + 1
        else:
            i += 1
    out = []
    for i, j in comps:
        lo_open = i == 0; hi_open = j == n - 1
        typ = "from R=0 to inf" if lo_open and hi_open else "from R=0, bounded" if lo_open else "bounce from inf (R2>0)" if hi_open else "bounded oscillation"
        out.append(dict(type=typ, R_lo=float(R[i]), R_hi=float(R[j]), beta_out_at_R_lo=float(bo[i]), f_out_at_R_lo=float(fo[i])))
    return out


def e150():
    res = []; third_type = 0
    for beta in (0.02, 1e-6):
        hz = horizons(beta)
        for H in np.logspace(-3, 2, 11):
            for k in np.logspace(-3, 2, 11):
                cs = classify(H, k, beta)
                for c in cs:
                    if c["type"] not in ("from R=0 to inf", "from R=0, bounded", "bounce from inf (R2>0)", "bounded oscillation"):
                        third_type += 1
                    if c["type"] == "bounce from inf (R2>0)":
                        R2 = c["R_lo"]
                        region = "core r<r_-" if R2 < hz[0] else ("trapped r_-<r<r_+" if R2 < hz[1] else "exterior r>r_+")
                        c["region_of_R2"] = region; c["our_side"] = bool(c["beta_out_at_R_lo"] > 0)
                res.append(dict(beta=beta, H=float(H), k=float(k), horizons=hz, components=cs))
    tally = {}
    for r in res:
        for c in r["components"]:
            key = c["type"] + ("" if "region_of_R2" not in c else " | R2 in %s | beta_out %s" % (c["region_of_R2"], "+" if c["our_side"] else "-"))
            tally[key] = tally.get(key, 0) + 1
    return dict(runs=res, tally=tally, H150a=bool(third_type == 0))


# ---------------- E151 timescales (SI) ----------------
G, c, hbar, Msun = 6.674e-11, 2.998e8, 1.0546e-34, 1.989e30
lp2 = hbar * G / c**3


def e151(M_msun, rho_c):
    M = M_msun * Msun; Mg = G * M / c**2                     # metres
    rc_g = rho_c * G / c**2                                   # 1/m^2
    beta = 3 * Mg**2 / (2 * math.pi * rc_g)
    rm = (beta / (2 * Mg))**(1 / 3)
    for _ in range(50):
        rm = (beta / (2 * Mg - rm))**(1 / 3)
    kap = 3 * Mg / rm**2 * (1 - 4 * rm / (6 * Mg))            # |f'(r_-)|/2 to first order (E146 checks the exact value)
    R0 = 5 * 2 * Mg
    T_int = math.pi * math.sqrt(R0**3 / (2 * Mg)) / c          # CP25 E127 interior period (s), dust, R0 = 5 R_s
    t_bounce = math.sqrt(3 / (8 * math.pi * G * rho_c))        # width of the rho ~ rho_c phase (proper time)
    t_hor = Mg / c
    t_cl = 1 / (kap * c)
    # semiclassical: Polyakov (2-D) energy density hbar kappa^2/(48 pi) e^{2B} reaches rho_c  =>  B_max
    Bmax = 0.5 * math.log(48 * math.pi * rc_g / (lp2 * kap**2)) if 48 * math.pi * rc_g > lp2 * kap**2 else 0.0
    t_sc = Bmax / (kap * c)
    t_H = 5120 * math.pi * G**2 * M**3 / (hbar * c**4)
    return dict(M_msun=M_msun, rho_c=rho_c, r_minus_m=rm, kappa_minus_per_m=kap,
                interior_period_s=T_int, bounce_width_s=t_bounce, horizon_light_time_s=t_hor,
                classical_efold_s=t_cl, B_max=Bmax, semiclassical_lifetime_s=t_sc, hawking_time_s=t_H,
                B_if_region_lasts_one_light_time=kap * Mg, log10_B_if_removed_by_Hawking=math.log10(kap * c * t_H),
                required_vs_allowed="needs Delta v < %.3g s; the bounce itself lasts %.3g s of proper time" % (t_sc, t_bounce))


if __name__ == "__main__":
    out = dict(experiment="E150_E151")
    r = e150(); out["E150"] = dict(tally=r["tally"], H150a=r["H150a"], sample=[x for x in r["runs"] if x["beta"] == 0.02][::17])
    print(json.dumps(r["tally"], indent=1), r["H150a"], flush=True)
    rows = [e151(M, rc) for M in (10, 4.3e6, 1e9) for rc in (1e70, 2.11355e96)]
    for x in rows:
        print({k: (("%.3g" % v) if isinstance(v, float) else v) for k, v in x.items()})
    out["E151"] = rows
    json.dump(out, open(os.path.join(ROOT, "DATA", "E150_151_ignition_timescales.json"), "w"), indent=1)
