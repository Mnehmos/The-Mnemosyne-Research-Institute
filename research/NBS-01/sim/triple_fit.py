"""NBS-01: dynamical test of Gaia DR4 484349582303865088 (resolved pair + inner SB2, 73 pc).

Hypothesis H: two point masses (primary side = inner SB2 'A', secondary side = everything near the visible
secondary 'B'), Keplerian. Data used:
  Gaia DR4 nss_resolved_pair (epoch 2017.5): relative position, relative proper motion, relative acceleration,
     primary acceleration, primary position/PM, pair parallax.      [archive, queried 2026-12-11]
  Tycho-2 TYC 4343-994-1 mean-epoch photocentre (1990.84 / 1991.12, +-9/8 mas) and its century-baseline
     proper motion (-0.5, 26.7) +- 1.4 mas/yr, used as an approximate ~1905 photocentre.  [archive public.tycho2]
Free: total mass M, fractional mass f = m_B/M, line-of-sight separation z, line-of-sight relative velocity vz.
Photocentre = barycentre + (eps - f) r_rel, eps = flux fraction of B (0.075 +- 0.02, from DeltaG = 2.73).
Output: chi2 profile in (M, f); the visible-star expectation is M ~ 2.5, f ~ 0.28.
"""
import numpy as np, json, sys
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
GM = 4*np.pi**2
plx = 14.18245989776631
sep, pa = 426.65195, np.radians(-16.925863254522554)
r_obs = np.array([sep*np.sin(pa), sep*np.cos(pa)])                 # mas (east, north), B - A
v_obs = np.array([-28.624935, 2.7155368]); v_err = np.array([0.0744, 0.0804])
arel = np.array([2.034716, -4.0992136]); arel_e = np.array([0.1361, 0.1351])
a1 = np.array([-1.709099658825021, 3.197172655373641]); a1_e = np.array([0.0951, 0.0969])
pm1 = np.array([11.386933950590947, 30.15878522726289])
ra1, de1 = 81.22197635172678, 67.66101878378947                   # primary at 2017.5
# Tycho-2 photocentre relative to Gaia primary (2017.5), mas
cosd = np.cos(np.radians(de1))
tyc = np.array([(81.2218507 - ra1)*cosd*3.6e6, (67.66091121 - de1)*3.6e6]); tyc_t = np.array([1990.84, 1991.12])
tyc_e = np.array([np.hypot(9.0, 3), np.hypot(8.0, 3)])
pmT = np.array([-0.5, 26.7]); T_AC = 1905.0
ac = tyc - (1991.0 - T_AC)*pmT; ac_e = np.array([150., 150.])

def rel_state_at(t, M, z, vz):
    """relative position (mas) of B-A at time t, integrating from 2017.5"""
    y0 = np.r_[r_obs/plx, z/plx, v_obs/plx, vz/plx]               # AU, AU/yr
    if np.isclose(t, 2017.5): return y0[:3]*plx, y0[3:]*plx
    f = lambda _, y: np.r_[y[3:], -GM*M*y[:3]/np.linalg.norm(y[:3])**3]
    s = solve_ivp(f, (2017.5, t), y0, rtol=1e-8, atol=1e-10)
    return s.y[:3, -1]*plx, s.y[3:, -1]*plx

def resid(p, M, f, sys_acc):
    z, vz, eps = p
    rr = np.r_[r_obs, z]/plx; d = np.linalg.norm(rr)
    a_rel_m = -GM*M*rr/d**3*plx                                      # mas/yr^2
    a1_m = -f*a_rel_m
    out = list((a_rel_m[:2]-arel)/np.hypot(arel_e, sys_acc)) + list((a1_m[:2]-a1)/np.hypot(a1_e, sys_acc))
    bary0 = f*r_obs; pmb = pm1 + f*v_obs                            # barycentre offset from primary at 2017.5
    for tt, obs, e, k in [(tyc_t[0], tyc[0], tyc_e[0], 0), (tyc_t[1], tyc[1], tyc_e[1], 1), (T_AC, ac[0], ac_e[0], 0), (T_AC, ac[1], ac_e[1], 1)]:
        r_t, _ = rel_state_at(tt, M, z, vz)
        ph = bary0 + pmb*(tt-2017.5) + (eps - f)*r_t[:2]
        out.append((ph[k]-obs)/e)
    out.append((eps-0.075)/0.02)
    return np.array(out)

def best(M, f, sys_acc):
    bestc, bp = np.inf, None
    for z0 in (-1200, 0, 1200):
        for vz0 in (-15, 15):
            try:
                r = least_squares(resid, [z0, vz0, 0.075], args=(M, f, sys_acc), bounds=([-2e4, -300, 0], [2e4, 300, 0.3]))
            except Exception:
                continue
            c = (r.fun**2).sum()
            if c < bestc: bestc, bp = c, r.x
    return bestc, bp

if __name__ == "__main__":
    print("Tycho offset from Gaia primary (mas):", tyc.round(1), " AC-epoch proxy:", ac.round(0))
    res = {}
    for sys_acc in (0.0, 0.3):
        grid = []
        for M in (2.5, 4.0, 6.0, 7.5, 9.0, 12.0):
            for f in (0.28, 0.5, 0.79, 0.9):
                c, p = best(M, f, sys_acc)
                rr = np.r_[r_obs, p[0]]/plx; d = np.linalg.norm(rr); v2 = (np.r_[v_obs, p[1]]/plx)@(np.r_[v_obs, p[1]]/plx)
                E = 0.5*v2 - GM*M/d; aorb = -GM*M/(2*E) if E < 0 else np.inf
                P = np.sqrt(aorb**3/M) if np.isfinite(aorb) else np.inf
                grid.append(dict(M=M, f=f, chi2=float(c), z_mas=float(p[0]), vz_masyr=float(p[1]), eps=float(p[2]), r3d_AU=float(d), a_AU=float(aorb), P_yr=float(P)))
        g = sorted(grid, key=lambda x: x['chi2'])
        res[str(sys_acc)] = grid
        print(f"\n== extra acceleration error {sys_acc} mas/yr^2 (in quadrature); 12 data points, 3 free + (M,f) ==")
        for x in g[:8]: print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in x.items()})
        vis = [x for x in grid if x['M'] == 2.5 and x['f'] == 0.28]
        print("visible-mass hypothesis (M=2.5, f=0.28): chi2 =", round(min(x['chi2'] for x in vis), 1))
    json.dump(res, open("triple_fit_grid.json", "w"), indent=1)
