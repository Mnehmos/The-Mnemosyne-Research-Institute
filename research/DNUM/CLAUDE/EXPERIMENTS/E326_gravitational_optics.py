#!/usr/bin/env python3
"""E326 — gravitational optics: magnification vs intensity vs intercepted energy (CP42, VO24 §5; H42-3; constraint D3).

a) Wave gain of a point-mass lens: Fresnel–Kirchhoff on-axis integral, Γ-function closed form vs direct quadrature;
   effect of a solar occulter (boundary-term asymptotics validated numerically at moderate β).
b) Radiance: flux magnification of an extended uniform source = (image solid angle)/(source solid angle), computed
   independently on the image side (lens map) and on the source side (point magnification integrated) — Liouville.
c) Geometric effective area of an aperture D on the focal line: Monte-Carlo ray shoot vs A_eff = π b D.
d) Applications (Sun, Jupiter, Earth focal distances; Alpha Cen A power; alignment tolerance; mirror comparison).
Constants recalled. Output DATA/E326_optics.json
"""
import json, math
import numpy as np
import mpmath as mp
from scipy import integrate

mp.mp.dps = 30
G_, c = 6.6743e-11, 299792458.0
AU, LY = 1.495978707e11, 9.4607e15
MSUN, RSUN, LSUN = 1.98847e30, 6.957e8, 3.828e26


def gain_closed(beta):
    return 2 * math.pi * beta / (1 - math.exp(-2 * math.pi * beta))


def I_analytic(beta, eps):  # ½ ∫0^∞ u^{-iβ} e^{-(ε - i) u} du   (a = 1)
    return 0.5 * mp.gamma(1 - 1j * beta) * mp.power(mp.mpc(eps, -1), -1 + 1j * beta)


def I_numeric(beta, eps, tmax=None):
    tmax = tmax or float(mp.log(40 / eps))
    f = lambda t: 0.5 * mp.exp((1 - 1j * beta) * t - mp.mpc(eps, -1) * mp.exp(t))
    pts = list(np.linspace(-45, tmax, 400))
    return mp.quad(f, pts)


def wave():
    rows = []
    for beta in (0.3, 1.0, 3.0):
        eps = 0.2
        ia, inum = I_analytic(beta, eps), I_numeric(beta, eps)
        Ga, Gn = float(abs(2 * ia) ** 2), float(abs(2 * inum) ** 2)
        G0 = float(abs(2 * I_analytic(beta, 1e-14)) ** 2)
        rows.append(dict(beta=beta, eps=eps, G_eps_analytic=Ga, G_eps_numeric=Gn, rel_num=abs(Gn / Ga - 1),
                         G_limit=G0, G_closed=gain_closed(beta), rel_closed=abs(G0 / gain_closed(beta) - 1)))
    ok = all(r["rel_num"] < 1e-6 and r["rel_closed"] < 1e-6 for r in rows)
    # occulter: blocked inner disc u < U (u = aρ², U/β = R²/ρ_E² = z_f/z); validate endpoint asymptotics at β = 50
    beta, U = 50.0, 12.5
    full = 0.5 * mp.gamma(1 - 1j * beta) * mp.power(mp.mpc(0, -1), -1 + 1j * beta)
    inner = mp.quad(lambda t: 0.5 * mp.exp((1 - 1j * beta) * t + 1j * mp.exp(t)), list(np.linspace(-45, math.log(U), 4000)))
    d_num = float(abs(inner) / abs(full))
    d_asym = U / ((beta - U) * math.sqrt(2 * math.pi * beta / (1 - math.exp(-2 * math.pi * beta))))
    G_occ = float(abs(2 * (full - inner)) ** 2)
    occ_val = dict(beta=beta, U=U, delta_amp_numeric=d_num, delta_amp_asymptotic=d_asym, asym_rel_err=abs(d_asym / d_num - 1),
                   G_full=gain_closed(beta), G_occulted=G_occ, dG_rel=abs(G_occ / gain_closed(beta) - 1))
    rs = 2 * G_ * MSUN / c ** 2
    beta_sun = 2 * math.pi / 1e-6 * rs
    zf = RSUN ** 2 / (2 * rs)
    sun = []
    for zAU in (560, 650, 800, 1000):
        x = zf / (zAU * AU)
        d = x / ((1 - x) * math.sqrt(2 * math.pi * beta_sun))
        sun.append(dict(z_AU=zAU, zf_over_z=x, delta_amp=d, dG_bound=2 * d + d * d))
    occ_ok = bool(occ_val["asym_rel_err"] < 0.2 and [s for s in sun if s["z_AU"] == 650][0]["dG_bound"] < 1e-3)
    return dict(rows=rows, E326a_gain=ok, occulter_validation=occ_val, sun_1um=sun, beta_sun_1um=beta_sun,
                G_sun_1um=gain_closed(1.0) if False else 2 * math.pi * beta_sun, E326a=bool(ok and occ_ok))


def radiance(thE=1.0, y=2.0, r=0.5):
    """Image-side area of an off-axis uniform disc source vs source-side ∫ μ dΩ. Equal ⇔ surface brightness conserved."""
    def theta(s):  # positive-branch inverse of s = θ − θE²/θ
        return (s + math.sqrt(s * s + 4 * thE * thE)) / 2

    def dA(phi):  # s-range where (s cosφ − y)² + (s sinφ)² < r²
        b, cc = y * math.cos(phi), y * y - r * r
        disc = b * b - cc
        if disc <= 0:
            return 0.0
        s1, s2 = b - math.sqrt(disc), b + math.sqrt(disc)
        return 0.5 * (theta(s2) ** 2 - theta(s1) ** 2)

    # dA nonzero for |sin| < r/y on the near (φ≈0) and far (φ≈π) sides
    pc = math.asin(r / y)
    img = 0.0
    for lo, hi in ((-pc, pc), (math.pi - pc, math.pi + pc)):
        # substitute φ = mid + pc·sin(w) to remove the square-root endpoint singularity
        mid = (lo + hi) / 2
        img += integrate.quad(lambda w: dA(mid + pc * math.sin(w)) * pc * math.cos(w), -math.pi / 2, math.pi / 2,
                              epsabs=0, epsrel=1e-12, limit=400)[0]

    def mu(u):
        u = u / thE
        return (u * u + 2) / (u * math.sqrt(u * u + 4))

    src = integrate.dblquad(lambda rho, ph: mu(math.hypot(y + rho * math.cos(ph), rho * math.sin(ph))) * rho,
                            0, 2 * math.pi, 0, r, epsabs=0, epsrel=1e-12)[0]
    return dict(thetaE=thE, y=y, r=r, image_area=img, source_mu_integral=src, flux_magnification=img / (math.pi * r * r),
                rel=abs(img / src - 1), E326b=bool(abs(img / src - 1) < 1e-6),
                note="image surface brightness equals source surface brightness; flux gain is purely solid-angle gain")


def eff_area(D=1.0, zAU=650.0, n=2_000_000, seed=42):
    rs = 2 * G_ * MSUN / c ** 2
    z = zAU * AU
    rhoE = math.sqrt(2 * rs * z)
    rng = np.random.default_rng(seed)
    lo, hi = rhoE - 2 * D, rhoE + 2 * D                     # sample uniformly in area over a band that contains the hit ring
    rho = np.sqrt(rng.uniform(lo ** 2, hi ** 2, n))
    x = rho - rhoE ** 2 / rho                                # radial arrival offset (geometric, point source at ∞)
    hit = np.abs(x) < D / 2
    band = math.pi * (hi ** 2 - lo ** 2)
    A_mc, se = band * hit.mean(), band * math.sqrt(hit.mean() * (1 - hit.mean()) / n)
    A_th = math.pi * rhoE * D
    A_exact = math.pi * (D / 2) * math.sqrt(D * D / 4 + 4 * rhoE ** 2)
    return dict(D=D, z_AU=zAU, b_m=rhoE, A_mc=A_mc, A_mc_se=se, A_piBD=A_th, A_exact=A_exact, rel=abs(A_mc / A_th - 1),
                gain_geom=A_th / (math.pi * D * D / 4), E326c=bool(abs(A_mc / A_th - 1) < 0.02 and rhoE > RSUN))


def applications(D=1.0, zAU=650.0):
    out = {}
    for name, M, R in (("Sun", MSUN, RSUN), ("Jupiter", 1.89813e27, 7.1492e7), ("Earth", 5.97237e24, 6.371e6)):
        rs = 2 * G_ * M / c ** 2
        out[f"z_focal_{name}_AU"] = R ** 2 / (2 * rs) / AU
    rs = 2 * G_ * MSUN / c ** 2
    z = zAU * AU
    rhoE = math.sqrt(2 * rs * z)
    thE = rhoE / z
    d = 4.37 * LY
    L = 1.519 * LSUN
    F = L / (4 * math.pi * d * d)
    th_star = 1.2234 * RSUN / d
    P_point = F * math.pi * rhoE * D                         # point-source idealisation (spot ≪ aperture): an upper bound
    spot_radius = z * th_star                                # projected stellar image at the focal line
    mu_ext = math.sqrt(1 + 4 * thE ** 2 / th_star ** 2)      # on-axis uniform disc
    P_ext = F * math.pi * D * D / 4 * mu_ext
    lam = 1e-6
    psf_r = 2.405 / (2 * math.pi / lam * thE)                # first null of J0(k θE ρ)
    out.update(alpha_cen_flux_W_m2=F, theta_star_rad=th_star, focal_spot_radius_m=spot_radius,
               P_point_source_bound_W=P_point, mu_extended=mu_ext, P_extended_W=P_ext,
               equivalent_mirror_diam_m=math.sqrt(4 * P_ext / F / math.pi), sunlight_1m2_1AU_W=LSUN / (4 * math.pi * AU ** 2),
               psf_first_null_m_1um=psf_r, exoplanet_image_m=z * 6.371e6 / (30 * 3.0857e16),
               resolution_rad_1um=lam / (2 * rhoE), A_eff_point_m2=math.pi * rhoE * D,
               equivalent_mirror_diam_point_m=2 * math.sqrt(rhoE * D), transit_650AU_at_20AU_per_yr_yr=650 / 20,
               E326d=bool(P_point < 1e3 and P_ext < 1e3))
    return out


def main():
    w = wave()
    rad = radiance()
    ea = eff_area()
    ap = applications()
    H = bool(w["E326a"] and rad["E326b"] and ea["E326c"] and ap["E326d"])
    out = dict(experiment="E326", wave=w, radiance=rad, effective_area=ea, applications=ap, H42_3=H)
    json.dump(out, open("../../DATA/E326_optics.json", "w"), indent=1, default=float)
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
