"""
CLAUDE-DNUM E42 — Directive 15 item 8: precise boundaries of synthetic gravitational hardware (G = c = 1 inside formulas).
A  Gravitational cavity. A static thin shell of mass M at radius R with flat interior: the interior lapse is sqrt(f(R)),
   f = 1 - 2M/R, so hardware inside has a uniform clock ratio D = 1/sqrt(f) with no tidal stress and no acceleration.
   Israel junction (flat inside, Schwarzschild outside): sigma = (1 - s)/(4 pi R), p = [R f'/(2 s) + s - 1]/(8 pi R),
   s = sqrt(f). Derived here: p/sigma = (1 - s)/(4 s), so
     - DEC (p <= sigma): s >= 1/5, D <= 5, R >= 25M/12 (agrees with the known 25/12 bound);
     - collisionless tangential gas (Einstein-cluster-like shell, p = sigma <v^2>/2, v < 1): D < 3;
     - real materials p/sigma = eps (eps = sigma_y/(rho c^2) ~ 5.6e-10): D = 1 + 4 eps.
   Shell mass for a cavity of radius R: M = R (1 - s^2)/2. Distinct from the CP02 test-shell bound (a light shell
   holding its own weight around a hole: stress/density 1/(2(x - 2)), DEC fails below 2.5 r_g, D <= 2.236).
B  Tidal boundary (free fall near a hole at r = x r_g): M_min = (c^3/G) sqrt(2 l / (x^3 a_tol)), a_tol = (sigma/rho)/l
   for self-supported hardware, or a fixed tolerance; down to nuclear-scale hardware, where Hawking irradiation of the
   required hole takes over (photon-only Hawking power ~ hbar c^6/(15360 pi G^2 M^2); lower bound).
C  Compact stars: TOV for the causal EOS p = eps - eps_s (stiffest); central and surface clock ratios along the
   sequence; maximum mass compactness (lit 0.354).
D  Photon-ring delay lines: instability per orbit lambda*T for prograde Kerr equatorial photon orbits (Schwarzschild 2 pi);
   storage per e-fold.
E  Special-relativistic analogue: ring radius for hardware at gamma with proper acceleration a_tol: R = gamma^2 v^2/a_tol.
Output: DATA/E42_hardware_boundaries.json
"""
import json, os, sys, platform
import numpy as np
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "IMPLEMENTATIONS"))
from dnum import kerr as K
G, c, Msun, hbar, MJ = 6.67430e-11, 2.99792458e8, 1.98892e30, 1.054571817e-34, 1.89813e27
out = dict(experiment="E42", python=platform.python_version())

# ---------------- A cavity
def ratio(s): return (1 - s) / (4 * s)
A = {"check_DEC_D": 5.0, "check_DEC_R_over_M": 2 / (1 - 0.2**2), "check_25_12": 25 / 12}
# numeric check of the junction formula at a few s: build f, f' and compare with closed form
chk = []
for s in [0.3, 0.5, 0.8]:
    R = 2.0 / (1 - s * s); M = 1.0; f = 1 - 2 * M / R; fp = 2 * M / R**2
    sig = (1 - np.sqrt(f)) / (4 * np.pi * R); p = (R * fp / (2 * np.sqrt(f)) + np.sqrt(f) - 1) / (8 * np.pi * R)
    chk.append(dict(s=s, p_over_sigma_numeric=p / sig, closed_form=ratio(s)))
A["junction_check"] = chk
rows = {}
for D in [1.5, 2.0, 3.0, 5.0]:
    s = 1 / D
    for Rm in [1.0, 1e3, 1e6]:
        M = Rm * (1 - s * s) / 2 * c**2 / G
        rows[f"D={D}|R={Rm:g}m"] = dict(p_over_sigma=ratio(s), shell_mass_kg=M, shell_mass_MJ=M / MJ, shell_mass_Msun=M / Msun)
A["cavities"] = rows
A["einstein_cluster_Dmax"] = 3.0
eps = 5e7 / c**2
A["real_material"] = dict(eps=eps, D_minus_1=4 * eps)
out["A_cavity"] = A

# ---------------- B tidal boundary + Hawking
B = {}
for ell, sr, label in [(1.0, 5e7, "1 m, sigma/rho 5e7"), (1e-8, 5e7, "10 nm, sigma/rho 5e7"),
                       (1e-15, 8e6 * 1.602e-19 / 1.6726e-27, "1 fm, nuclear binding 8 MeV/nucleon")]:
    for x in [1.24, 6.0]:
        atol = sr / ell
        Mmin = (c**3 / G) * np.sqrt(2 * ell / (x**3 * atol))
        rg = G * Mmin / c**2
        PH = hbar * c**6 / (15360 * np.pi * G**2 * Mmin**2)
        flux = PH / (4 * np.pi * (x * rg)**2)
        B[f"{label}|x={x}"] = dict(M_min_kg=Mmin, r_g_m=rg, hardware_over_rg=ell / rg, hawking_photon_W=PH,
                                   flux_at_hardware_W_m2=flux)
out["B_tidal_hawking"] = B

# ---------------- C TOV causal EOS (units eps_s = 1, G = c = 1)
def tov(eps_c):
    def rhs(r, y):
        m, p, nu = y
        e = p + 1.0
        if p <= 0: return [0, 0, 0]
        dp = -(e + p) * (m + 4 * np.pi * r**3 * p) / (r * (r - 2 * m))
        return [4 * np.pi * r**2 * e, dp, -2 * dp / (e + p)]
    ev = lambda r, y: y[1] - 1e-12; ev.terminal = True
    r0 = 1e-6; p0 = eps_c - 1.0
    s = solve_ivp(rhs, [r0, 50], [4 / 3 * np.pi * r0**3 * eps_c, p0, 0.0], events=ev, rtol=1e-10, atol=1e-14, max_step=0.01)
    R = s.t[-1]; M = s.y[0, -1]; nu_R = s.y[2, -1]
    # lapse: e^{nu/2}; nu(R) = ln(1 - 2M/R); nu(0) = nu(R) - (integrated increase)
    nu_surf = np.log(1 - 2 * M / R); nu0 = nu_surf - (s.y[2, -1] - s.y[2, 0])
    return M, R, np.exp(-nu_surf / 2), np.exp(-nu0 / 2)
C = []
for ec in np.geomspace(1.05, 40, 30):
    M, R, Ds, Dc = tov(ec)
    C.append(dict(eps_c=ec, M=M, R=R, compactness=M / R, D_surface=Ds, D_centre=Dc))
imax = int(np.argmax([x["M"] for x in C]))
out["C_tov_causal"] = dict(sequence=C, max_mass=C[imax], lit_max_compactness=0.354)

# ---------------- D photon-ring delay lines (prograde equatorial Kerr)
def lyap_photon(a):
    r = K.r_photon_circular(a, True)
    b = -(r**3 - 3 * r**2 + a * a * r + a * a) / (a * (r - 1)) if a > 0 else 3 * np.sqrt(3)
    # sign convention: prograde b = L/E > 0
    b = abs(b) if a > 0 else b
    def V(rr):
        Delta = rr * rr - 2 * rr + a * a
        R = ((rr * rr + a * a) - a * b)**2 - Delta * (b - a)**2
        return R / rr**4
    h = 1e-5 * r
    V2 = (V(r + h) - 2 * V(r) + V(r - h)) / h**2
    Delta = r * r - 2 * r + a * a
    dphi = (a * ((r * r + a * a) - a * b) / Delta + (b - a)) / r**2
    dt = (((r * r + a * a) * ((r * r + a * a) - a * b)) / Delta + a * (b - a * 1.0)) / r**2
    lam_aff = np.sqrt(max(V2, 0) / 2)
    return dict(r_ph=r, b=b, lambda_T_per_orbit=lam_aff * 2 * np.pi / dphi, period_tg=2 * np.pi * dt / dphi,
                V_at_r=V(r))
D = {f"a={a}": lyap_photon(a) for a in [0.0, 0.5, 0.9, 0.99, 0.998, 0.9999]}
out["D_photon_ring"] = D

# ---------------- E SR ring
E = {}
for gam in [2.0, 10.0, 29.3]:
    for atol in [100.0, 1e4]:
        v = c * np.sqrt(1 - 1 / gam**2)
        E[f"gamma={gam}|a_tol={atol:g}"] = dict(ring_radius_m=gam**2 * v**2 / atol, ring_radius_ly=gam**2 * v**2 / atol / 9.4607e15)
out["E_sr_ring"] = E

json.dump(out, open(os.path.join(ROOT, "DATA", "E42_hardware_boundaries.json"), "w"), indent=1, default=float)
print(A["junction_check"]); print({k: (round(v["shell_mass_MJ"], 3), f'{v["shell_mass_Msun"]:.3g}') for k, v in rows.items()})
for k, v in B.items(): print(k, {x: f"{y:.3g}" for x, y in v.items()})
print("TOV max", C[imax]); print("lit 0.354")
for k, v in D.items(): print(k, {x: round(y, 4) for x, y in v.items()})
print(E)
