"""NBS-01 multi-channel detectability simulator for nearby stellar-mass black holes.

For each search radius R (3.07..200 pc, plus 600 pc for a calibration against DR4), draw BHs uniformly in
the sphere and ask, channel by channel, whether present data could flag them. Every physical input below
is an ASSUMPTION with a label; 'recalled' = from memory of the literature, not re-read for NBS-01.
Run:  python3 -I pop_sim.py inject_recover.csv  > pop_sim.log
"""
import numpy as np, sys, json, csv
from scipy.interpolate import RegularGridInterpolator
rng = np.random.default_rng(7)
G_cgs, c, mp, Msun, pc, AU, yr = 6.674e-8, 2.998e10, 1.6726e-24, 1.989e33, 3.086e18, 1.496e13, 3.156e7

# ---------------- assumptions ----------------
DENSITY = {"low": 2e-5, "fiducial": 8e-5, "high": 3e-4}   # BH pc^-3 near the Sun. fiducial = 1e8 BHs (recalled)
# scaled by local/total stellar mass 0.04/5e10 (recalled); low = x4 dilution by natal-kick scale-height growth;
# high = 3-4e8 BHs (recalled upper literature values).
KICK = {"low": 30.0, "fiducial": 50.0, "high": 80.0}      # 1-D velocity dispersion vs LSR, km/s (assumption)
F_BIN = 1.0       # binary channels are evaluated CONDITIONAL on a companion (P log-uniform 1 d-1e6 d);
                  # the companion fraction is calibrated afterwards against the DR4 detections (summarise.py)
F_WD = 0.3        # of those, fraction whose companion is a white dwarf (assumption; BH21, BH27 have WDs)
LAMBDA = {"low": 0.01, "fiducial": 0.1, "high": 1.0}       # Bondi-Hoyle suppression factor (recalled range)
T_DR4, SIG_T0, G0 = 5.5, 0.37, 17.95   # per-transit AL error 0.37 mas at G=17.95 (BH27 paper, read)
ER_LIM, VLASS_LIM = 5e-14, 0.6e-3      # eRASS1 0.2-2.3 keV flux limit (recalled), VLASS 5-sigma Jy (recalled)

def sig_transit(G):
    G = np.asarray(G, float)
    return np.sqrt(0.03**2 + SIG_T0**2 * 10**(0.4*(G-G0)) * (1 + 10**(0.4*(G-19.5))) / (1 + 10**(0.4*(G0-19.5))))

# MS mass -> M_G (approximate, assumption; roughly Pecaut & Mamajek-like, recalled)
MS_M = np.array([0.08, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.5, 2.0, 3.0])
MS_G = np.array([17.0, 15.6, 13.6, 12.4, 11.0, 10.0, 8.9, 8.0, 7.1, 6.3, 5.6, 4.7, 3.9, 2.9, 1.6, 0.1])

def kroupa(n):
    out = []
    while len(out) < n:
        m = 10**rng.uniform(np.log10(0.08), np.log10(3.0), 4*n)
        w = np.where(m < 0.5, m**-0.3, 0.5**1.0 * m**-1.3); w = w / w.max()   # dN/dlogm
        out.extend(m[rng.uniform(size=m.size) < w])
    return np.array(out[:n])

def eff_table(path):
    rows = [r for r in csv.reader(open(path)) if not r[0].startswith('#')][1:]
    PT = sorted({float(r[0]) for r in rows}); A = sorted({float(r[1]) for r in rows})
    E = np.zeros((len(PT), len(A))); O = np.zeros_like(E); D = {(float(r[0]), float(r[1])): r for r in rows}
    for i, p in enumerate(PT):
        for j, a in enumerate(A): E[i, j] = float(D[(p, a)][4]); O[i, j] = float(D[(p, a)][5])
    f = lambda Z: RegularGridInterpolator((np.log10(PT), np.log10(A)), Z, bounds_error=False, fill_value=None)
    fe, fo = f(E), f(O)
    def ev(pt, al, fn):
        x = np.column_stack([np.clip(np.log10(pt), np.log10(PT[0]), np.log10(PT[-1])), np.clip(np.log10(al), np.log10(A[0]), np.log10(A[-1]))])
        v = np.clip(fn(x), 0, 1); v[al < A[0]] = 0; v[(pt > PT[-1]) & True] = np.where(al[(pt > PT[-1])] > 1e4, 1, 0) if False else v[(pt > PT[-1])] * 0
        return v
    return lambda pt, al: ev(pt, al, fe), lambda pt, al: ev(pt, al, fo)

def draw(R, n, model):
    d = R * rng.uniform(0, 1, n)**(1/3)
    u = rng.uniform(-1, 1, n); phi = rng.uniform(0, 2*np.pi, n)
    bgal = np.arcsin(u); dec_proxy = u        # isotropic sky
    M = np.clip(np.exp(rng.normal(np.log(8), 0.35, n)), 5, 30)
    s = KICK[model]
    v = rng.normal(0, s, (n, 3)) - np.array([11.1, 12.2, 7.3])   # heliocentric (Sun's peculiar motion, recalled)
    los = np.column_stack([np.cos(bgal)*np.cos(phi), np.cos(bgal)*np.sin(phi), np.sin(bgal)])
    vt = np.sqrt(np.maximum((v**2).sum(1) - (v*los).sum(1)**2, 0)); vtot = np.sqrt((v**2).sum(1))
    return dict(d=d, b=np.degrees(bgal), u=u, l=np.degrees(phi), M=M, vt=vt, v=vtot)

def binaries(P, rng, n, Rlist):
    pass

def channel_binary(pop, eff_any, eff_orb):
    n = pop['d'].size
    isbin = rng.uniform(size=n) < F_BIN
    wd = rng.uniform(size=n) < F_WD
    m2 = np.where(wd, rng.uniform(0.55, 1.2, n), kroupa(n))
    MG = np.where(wd, rng.uniform(11.5, 15.5, n), np.interp(m2, MS_M, MS_G))
    G = MG + 5*np.log10(pop['d']) - 5
    logP = rng.uniform(0, 6, n); Pd = 10**logP; Pyr = Pd/365.25
    a = (pop['M'] + m2)**(1/3) * Pyr**(2/3)                    # AU
    a_ph = a * pop['M'] / (pop['M'] + m2)                      # photocentre orbit (dark primary)
    alpha = a_ph * 1000 / pop['d']                             # mas
    rl_ok = a * (1 - 0) > 2.5 * np.where(wd, 0.01, m2**0.8) * 0.00465   # crude: no Roche overflow
    vis = isbin & rl_ok & (G < 20.5) & (G > 3)
    sig = sig_transit(G)
    pt = Pyr / T_DR4
    e_any = np.where(vis, eff_any(pt, alpha/sig), 0.0)
    e_orb = np.where(vis, eff_orb(pt, alpha/sig), 0.0)
    # RVS SB1: G_RVS<13.5 -> G < 14.3 (FGK) / 14.8 (M dwarfs); K/sigma>10, P<4 yr  (assumptions)
    K = 29.78 * pop['M'] / np.sqrt((pop['M'] + m2) * a) * np.sqrt(1 - rng.uniform(-1, 1, n)**2)  # km/s, random i
    Grvs_lim = np.where(m2 < 0.6, 14.8, 14.3); sigrv = 1.0 * 10**(0.2*np.clip(G - 10, 0, None))
    e_rv = (vis & ~wd & (G < Grvs_lim) & (K > 10*sigrv) & (Pyr < 4)).astype(float)
    # Hipparcos-Gaia PMa: G<9, |dmu| > 5 x 0.03 mas/yr; dmu ~ 2 pi alpha/P * window factor (assumption)
    x = np.pi * T_DR4 / Pyr
    win = np.abs(np.sinc(x/np.pi)) * np.minimum(1, (np.pi*25/Pyr)**1)   # smear by Gaia window; long-P loss
    dmu = 2*np.pi*alpha/Pyr * win
    e_pma = (vis & (G < 9) & (dmu > 0.15)).astype(float)
    return dict(isbin=isbin, vis=vis, e_any=e_any, e_orb=e_orb, e_rv=e_rv, e_pma=e_pma, G=G, Pyr=Pyr, alpha=alpha)

def ism(d, n):
    r = rng.uniform(size=n)
    nH = np.full(n, 0.005); T = np.full(n, 1e6)
    w1 = d < 15;  warm = w1 & (r < 0.12)
    w2 = (d >= 15) & (d < 80); warm |= w2 & (r < 0.05)
    w3 = d >= 80; cold = w3 & (r < 0.10); warm |= w3 & (r >= 0.10) & (r < 0.20)
    nH[warm] = 0.2; T[warm] = 7000; nH[cold] = 10; T[cold] = 100
    return nH, T

def channel_accretion(pop, model):
    n = pop['d'].size
    nH, T = ism(pop['d'], n)
    rho = 1.4 * mp * nH; cs = 0.152 * np.sqrt(T) * 1e5; v = pop['v'] * 1e5
    M = pop['M'] * Msun
    Mdot = LAMBDA[model] * 4*np.pi*G_cgs**2*M**2*rho / (v**2 + cs**2)**1.5
    Ledd = 1.26e38 * pop['M']; mdot = Mdot / (Ledd/(0.1*c**2))
    L = 0.1*Mdot*c**2*np.minimum(1, mdot/0.01)
    LX = 0.3*L; dcm = pop['d']*pc; FX = LX/(4*np.pi*dcm**2)
    LR = 10**(0.6*np.log10(np.maximum(LX, 1e10)) + 0.78*np.log10(pop['M']) + 7.33)   # Merloni+03 (recalled)
    S = LR/5e9/(4*np.pi*dcm**2)*1e23                                                   # Jy, flat spectrum
    mu = pop['vt']/(4.74*pop['d'])                                                      # arcsec/yr
    xray = (FX > ER_LIM) & (pop['l'] > 180)                     # eRASS1 public = one Galactic hemisphere
    radio = (S > VLASS_LIM) & (pop['u'] > -0.6)                 # VLASS dec>-40 ~ 80 % of sky (proxy)
    radio_pm = radio & (mu*6 > 1.0)                             # >1" motion over ~6 yr of VLASS epochs
    return dict(xray=xray, radio=radio, radio_pm=radio_pm, both=xray & radio_pm, FX=FX, S=S, mu=mu, cold=nH > 1)

def channel_lensing(pop, N_SRC=1.8e9):
    """Photometric microlensing (u0<1) over 10 yr of ground surveys, and astrometric deflection of background
    stars in Gaia DR4 epoch astrometry relative to their own 5-parameter fits (matched filter along the track)."""
    sky = 41253.0
    b = np.abs(pop['b'])
    sig_b = (N_SRC/sky) * 0.25 * (0.4 + 6.0*np.exp(-b/8.0)) / 1.0   # sources/deg^2 G<20.7, latitude profile
    sig_b *= (N_SRC/sky) / np.mean((N_SRC/sky)*0.25*(0.4+6.0*np.exp(-np.degrees(np.arcsin(rng.uniform(0,1,200000)))/8.0)))
    piE_mas = 1000/pop['d']                                  # pi_rel ~ pi_lens for distant sources
    thE = np.sqrt(8.144*pop['M']*piE_mas)                    # mas
    mu = pop['vt']/(4.74*pop['d'])*1000                      # mas/yr
    sigsrc_deg = sig_b * 0.3                                  # ground surveys reach ~30 % of Gaia depth (assump.)
    rate = 2*thE*mu/3.6e6**2 * sigsrc_deg                     # events/yr with u0<1
    p_photo = 1 - np.exp(-rate*10)
    # astrometric: residual chi2 of a background star after its own 5-param fit; precomputed scaling
    L = mu*T_DR4                                               # track length, mas
    return dict(p_photo=p_photo, thE=thE, mu_mas=mu, L=L, sig_b=sig_b)

if __name__ == "__main__":
    eff_any, eff_orb = eff_table(sys.argv[1])
    RLIST = [3.07, 10, 15, 25, 50, 100, 200, 600]
    N = 60000
    res = {}
    for model in ["low", "fiducial", "high"]:
        for R in RLIST:
            pop = draw(R, N, model)
            B = channel_binary(pop, eff_any, eff_orb); A = channel_accretion(pop, model); Lz = channel_lensing(pop)
            iso = np.ones(pop['d'].size, bool)   # isolated channels evaluated as if every BH were isolated
            C = dict(
                astrom_any=B['e_any'].mean(), astrom_orbit=B['e_orb'].mean(), rvs_sb1=B['e_rv'].mean(),
                hip_gaia_pma=B['e_pma'].mean(),
                binary_any=np.maximum.reduce([B['e_any'], B['e_rv'], B['e_pma']]).mean(),
                xray=(A['xray'] & iso).mean(), radio=(A['radio'] & iso).mean(), radio_pm=(A['radio_pm'] & iso).mean(),
                xray_and_radio_pm=(A['both'] & iso).mean(), photo_lens_10yr=(Lz['p_photo']).mean(),
                frac_in_cold=A['cold'].mean(), median_thetaE_mas=float(np.median(Lz['thE'])),
                median_mu_mas_yr=float(np.median(Lz['mu_mas'])))
            V = 4/3*np.pi*R**3; n = DENSITY[model]; Nexp = n*V
            C.update(N_exist=Nexp, P_ge1_exist=1-np.exp(-Nexp))

            res[f"{model}|{R}"] = {k: float(v) for k, v in C.items()}
            print(model, R, json.dumps({k: (round(v, 5) if abs(v) < 1e4 else v) for k, v in res[f'{model}|{R}'].items()}), flush=True)
    json.dump(res, open("pop_sim_results.json", "w"), indent=1)
