"""NBS-01: detectability of an ISOLATED nearby BH through astrometric microlensing of background stars in
Gaia DR4-like epoch astrometry (proposed matched filter), vs. photometric microlensing.

For a lens (mass M, distance d, relative proper motion mu, parallax 1000/d mas) the time-varying part of the
deflection of each background star is what survives that star's own 5-parameter fit. We compute, on a grid
of star positions around the lens track, dchi2 = |(I-P5) w|^2 / sigma^2 with w the along-scan deflection,
integrate over the background-star surface density and magnitude distribution, and obtain the expected
summed statistic S (mean and variance, compound Poisson). Detection: S > 25 when the lens track is known
(targeted: e.g. from a radio proper-motion source) and S > 80 for a blind all-sky track search (trials
factor of order 1e15, see report). Assumptions labelled; nothing fitted to real data.
"""
import numpy as np, sys, json
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from inject_recover import epochs
from pop_sim import draw, sig_transit
rng = np.random.default_rng(11)
NSRC, SKY = 1.8e9, 41253.0                      # Gaia sources (recalled), sky deg^2
prof = lambda b: 0.4 + 6.0*np.exp(-np.abs(b)/8.0)  # latitude profile (assumption, crude)
bb = np.degrees(np.arcsin(rng.uniform(-1, 1, 400000))); NORM = (NSRC/SKY)/prof(bb).mean()
Gg = np.linspace(10, 20.7, 300); wG = 10**(0.25*Gg); wG /= wG.sum()       # background magnitude distribution
INV_S2 = float((wG/sig_transit(Gg)**2).sum()); INV_S4 = float((wG/sig_transit(Gg)**4).sum())

def stat_one(M, d, mu_masyr, bgal, geo):
    t, s, c, D5, Pa, Pd = geo
    thE = np.sqrt(8.144*M*1000/d); plx = 1000/d
    L = mu_masyr*5.5; B = min(thE**2/0.02, max(30*L, 50*thE, 2000.0))
    ys = np.concatenate([-np.geomspace(0.2*thE, B, 40)[::-1], np.geomspace(0.2*thE, B, 40)])
    xs = np.linspace(-L/2 - B, L/2 + B, 61)
    X, Y = np.meshgrid(xs, ys); X = X.ravel(); Yv = Y.ravel()
    th = rng.uniform(0, 2*np.pi); ux, uy = np.cos(th), np.sin(th)     # track direction on sky
    # source position relative to lens at time 0 (rotated frame -> sky frame)
    sx = X*ux - Yv*uy; sy = X*uy + Yv*ux
    rx = sx[:, None] - (mu_masyr*t*ux)[None, :] - plx*Pa[None, :]      # source minus lens position (mas)
    ry = sy[:, None] - (mu_masyr*t*uy)[None, :] - plx*Pd[None, :]
    r2 = rx**2 + ry**2; f = thE**2/(r2 + 2*thE**2)
    w = (f*rx)*s[None, :] + (f*ry)*c[None, :]
    Q, _ = np.linalg.qr(D5); res = w - (w @ Q) @ Q.T
    d2 = (res**2).sum(1)                                                 # dchi2 per star at sigma = 1 mas
    dy = np.gradient(ys); dx = xs[1] - xs[0]
    dA = (np.abs(dy)[:, None]*dx*np.ones((1, xs.size))).ravel()/3.6e6**2   # deg^2
    Sig = NORM*prof(bgal)
    S2 = sig_transit(Gg)**2
    lam = {}
    for thr in (25.0, 80.0):
        frac = ((d2[:, None] > thr*S2[None, :])*wG[None, :]).sum(1)      # fraction of stars above thr per cell
        lam[thr] = Sig*(frac*dA).sum()
    sub = ((d2[:, None]/S2[None, :]) * (d2[:, None] <= 25*S2[None, :]) * wG[None, :]).sum(1)
    mean_sub = Sig*(sub*dA).sum()                                          # summed weak-star statistic
    return lam, mean_sub, thE

def geom():
    t, s, c, D5 = epochs(rng)
    Pa, Pd = D5[:, 4]*0, D5[:, 4]*0
    # recover parallax factors: D5[:,4] = Pa*s + Pd*c; rebuild directly for a random ecliptic position
    lam, beta = rng.uniform(0, 2*np.pi), np.arcsin(rng.uniform(-1, 1)); lamE = 2*np.pi*t
    Pa, Pd = np.sin(lamE - lam), np.cos(lamE - lam)*np.sin(beta)
    D5 = np.column_stack([s, c, s*t, c*t, Pa*s + Pd*c])
    return t, s, c, D5, Pa, Pd

if __name__ == "__main__":
    from scipy.stats import norm
    out = {}
    for model in ["low", "fiducial", "high"]:
        for R in [3.07, 10, 15, 25, 50, 100, 200]:
            pop = draw(R, 600, model)
            pt, pb, sm = [], [], []
            for i in range(pop['d'].size):
                mu = pop['vt'][i]/(4.74*pop['d'][i])*1000
                lam, msub, thE = stat_one(pop['M'][i], pop['d'][i], mu, pop['b'][i], geom())
                # targeted (track known): >=1 star above 25, or the weak-star sum alone exceeds 25
                pt.append(1.0 if msub > 25 else 1 - np.exp(-lam[25.0]))
                # blind: >=3 stars each above 25 along one track (coherence requirement), Poisson
                L3 = lam[25.0]; pb.append(1 - np.exp(-L3)*(1 + L3 + L3**2/2))
                sm.append(lam[25.0])
            out[f"{model}|{R}"] = dict(P_targeted=float(np.mean(pt)), P_blind=float(np.mean(pb)),
                                      median_N_stars_above25=float(np.median(sm)), p10=float(np.percentile(sm, 10)), p90=float(np.percentile(sm, 90)))
            print(model, R, out[f"{model}|{R}"], flush=True)
    json.dump(dict(INV_S2=INV_S2, results=out), open("lens_sim_results.json", "w"), indent=1)
