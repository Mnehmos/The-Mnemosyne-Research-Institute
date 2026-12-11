"""Independent part of the triple test: chi2 of the Tycho-2 (1991) and century-baseline (~1905) photocentre
positions only, for given (M, f), minimising over unknown z, vz and eps; Gaia accelerations NOT used.
Uses the propagation and data of triple_fit.py."""
import numpy as np, sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import triple_fit as T
from scipy.optimize import least_squares
def resid(p, M, f, use_ac=True):
    z, vz, eps = p; out = []
    bary0 = f*T.r_obs; pmb = T.pm1 + f*T.v_obs
    pts = [(T.tyc_t[0], T.tyc[0], T.tyc_e[0], 0), (T.tyc_t[1], T.tyc[1], T.tyc_e[1], 1)]
    if use_ac: pts += [(T.T_AC, T.ac[0], T.ac_e[0], 0), (T.T_AC, T.ac[1], T.ac_e[1], 1)]
    for tt, obs, e, k in pts:
        r_t, _ = T.rel_state_at(tt, M, z, vz)
        out.append(((bary0 + pmb*(tt-2017.5) + (eps - f)*r_t[:2])[k] - obs)/e)
    out.append((eps-0.075)/0.02)
    return np.array(out)
print("| M_tot | f | chi2 (Tycho 1991 + ~1905; 5 data, 3 free) | z (mas) | vz (mas/yr) | bound? |")
print("|---|---|---|---|---|---|")
for M, f in [(2.5, 0.28), (2.5, 0.2), (3.0, 0.35), (4.0, 0.5), (7.5, 0.79), (9.0, 0.79), (12.0, 0.79)]:
    best = (np.inf, None)
    for z0 in (-2000, -800, 0, 800, 2000):
        for vz0 in (-30, 0, 30):
            r = least_squares(resid, [z0, vz0, 0.075], args=(M, f), bounds=([-2e4, -300, 0], [2e4, 300, 0.3]))
            c = (r.fun**2).sum()
            if c < best[0]: best = (c, r.x)
    z, vz, eps = best[1]
    rr = np.r_[T.r_obs, z]/T.plx; v = np.r_[T.v_obs, vz]/T.plx
    E = 0.5*v@v - T.GM*M/np.linalg.norm(rr)
    print(f"| {M} | {f} | {best[0]:.2f} | {z:.0f} | {vz:.1f} | {'yes' if E < 0 else 'no'} |", flush=True)
