"""
CLAUDE-DNUM E26 — independent checks of the P01 CP08 review draft and of the external reviewer's requested numbers.

A. Algebra of Theorem 2 (mpmath, 50 digits): horizon-step identity, lambda_c/2 - y, quartic factorisation, the
   septic root and its spin, D(sqrt r_ISCO) sign change, a=1 closed form, 1/sqrt3 limit, a=0 r=6 value.
B. Brute-force falsification of Theorem 2 that does NOT use the critical-ray argument: for equatorial prograde
   circular emitters, sample (lambda, q) directly, test capture by the sign of the Kerr radial potential on
   (r_+, r_e), and take the largest g over captured inward rays.  Compared with g(lambda_c) on a spin grid.
C. Schwarzschild dominant-energy (DEC) restriction requested by the reviewer: Class II channels occupied only by
   shells at r >= 2.5 (turning point r_t in [2.5, 3]); single-shell maximum on r >= 2.5.
D. The 75.625 number: does a g^2 screen weight on the r = 9 rotating shell reproduce it? (not recomputed here;
   recorded as WORK's number -- we only check the logic of what it shows.)
Output: DATA/E26_p01_review_checks.json and FIGURES/CLAUDE-DNUM-CP06_P01_transition.png
"""
import json, os, platform
import numpy as np
import mpmath as mp

mp.mp.dps = 50
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E26", python=platform.python_version(), numpy=np.__version__, mpmath=mp.__version__)


def a_of_y(y): return y * (3 - y * y) / 2


def y_of_a(a):
    """prograde photon orbit y = sqrt(r_ph+), r_ph+ = 2 + 2 cos(2/3 arccos(-a))"""
    return mp.sqrt(2 + 2 * mp.cos(mp.mpf(2) / 3 * mp.acos(-a)))


def r_isco(a):
    z1 = 1 + (1 - a * a) ** (mp.mpf(1) / 3) * ((1 + a) ** (mp.mpf(1) / 3) + (1 - a) ** (mp.mpf(1) / 3))
    z2 = mp.sqrt(3 * a * a + z1 * z1)
    return 3 + z2 - mp.sqrt((3 - z1) * (3 + z1 + 2 * z2))


def g_of(x, a, lam): return mp.sqrt(x ** 3 * (x ** 3 - 3 * x + 2 * a)) / (x ** 3 + a - lam)


# ---------------- A. algebra ----------------
A = {}
chk = []
for a in [mp.mpf("0.1"), mp.mpf("0.5"), mp.mpf("0.9"), mp.mpf("0.95"), mp.mpf("0.999")]:
    y = y_of_a(a); assert abs(a_of_y(y) - a) < mp.mpf(10) ** -40
    rp = 1 + mp.sqrt(1 - a * a); OmH = a / (2 * rp); lam_c = a + y ** 3
    P_end = y ** 4 + a * a - a * (1 / OmH)                    # P(y^2; 1/Omega_H)
    id1 = P_end - (y ** 4 - rp ** 2)                          # reviewer: = y^4 - r+^2
    id2 = (lam_c / 2 - y) - y * (y * y - 1) / 4                # reviewer: = y(y^2-1)/4
    # R_c(r) = (r^2 + a^2 - a lam)^2 - Delta (lam - a)^2 at q = 0 ; claim = r (r - y^2)^2 (r + 2 y^2)
    rs = [mp.mpf(v) for v in ("1.7", "2.3", "3.9", "7.1")]
    id3 = max(abs(((r * r + a * a - a * lam_c) ** 2 - (r * r - 2 * r + a * a) * (lam_c - a) ** 2) - r * (r - y * y) ** 2 * (r + 2 * y * y)) for r in rs)
    chk.append(dict(a=float(a), horizon_identity_residual=float(abs(id1)), P_at_1overOmegaH=float(P_end),
                    lam_half_minus_y_identity_residual=float(abs(id2)), quartic_factorisation_residual=float(id3),
                    lamc_over_2_gt_y=bool(lam_c / 2 > y), lamc_le_1overOmegaH=bool(lam_c <= 1 / OmH)))
A["identities"] = chk
s = mp.mpf(1)
sep = lambda s: 4 * s ** 7 + 12 * s ** 6 + 24 * s ** 5 + 3 * s ** 4 - 16 * s ** 3 - 34 * s ** 2 - 20 * s - 9
s_star = mp.findroot(sep, 1.2)
y_star = mp.sqrt(3 * s_star ** 3 / (s_star ** 2 + s_star + 1)); a_star = a_of_y(y_star)
A["septic_root_s"] = mp.nstr(s_star, 25); A["a_star"] = mp.nstr(a_star, 25)
A["septic_real_roots"] = [mp.nstr(r, 12) for r in mp.polyroots([4, 12, 24, 3, -16, -34, -20, -9], maxsteps=200, extraprec=200) if abs(mp.im(r)) < 1e-30]
# consistency: at a_star the ISCO coincides with x = s* y
A["isco_check_x_minus_s_y"] = mp.nstr(mp.sqrt(r_isco(a_star)) - s_star * y_star, 5)


def g_isco(a):
    a = mp.mpf(a); y = y_of_a(a); x = mp.sqrt(r_isco(a)); return g_of(x, a, a + y ** 3)


A["g_isco_at_a_star"] = mp.nstr(g_isco(a_star), 20)
A["g_isco_a_star_pm"] = {d: float(g_isco(a_star + mp.mpf(d))) for d in ["-1e-6", "1e-6", "-1e-3", "1e-3"]}
A["g_isco_a0_r6"] = mp.nstr(g_of(mp.sqrt(6), 0, 3 * mp.sqrt(3)), 15)
A["g_isco_a0.5"] = mp.nstr(g_isco("0.5"), 10)
A["g_isco_a0.998"] = mp.nstr(g_isco("0.998"), 10)
A["g_isco_near_extremal"] = {e: mp.nstr(g_isco(1 - mp.mpf(e)), 12) for e in ["1e-6", "1e-12", "1e-24", "1e-36"]}
A["one_over_sqrt3"] = mp.nstr(1 / mp.sqrt(3), 12)
# extremal closed form g(2)^2 = x^3 (x+2)/(x^2+x+1)^2 and 1 - g^2 = (3x^2+2x+1)/(x^2+x+1)^2  (NEON CP06)
xs = [mp.mpf(v) for v in ("1.01", "1.5", "3", "10")]
A["extremal_closed_form_residual"] = float(max(abs(g_of(x, 1, 2) ** 2 - x ** 3 * (x + 2) / (x * x + x + 1) ** 2) for x in xs))
A["extremal_complement_residual"] = float(max(abs(1 - x ** 3 * (x + 2) / (x * x + x + 1) ** 2 - (3 * x * x + 2 * x + 1) / (x * x + x + 1) ** 2) for x in xs))
# D(x) for every stable radius: check minimum over [x_isco, 30] equals min(D(x_isco), D(lam_c/2)) sign
Dsign = {}
for a in [0.0, 0.5, 0.9, 0.95, 0.951, 0.96, 0.998]:
    a_ = mp.mpf(a); y = y_of_a(a_); lam = a_ + y ** 3; xi = mp.sqrt(r_isco(a_))
    D = lambda x: 3 * x ** 4 - 2 * lam * x ** 3 + (a_ - lam) ** 2
    grid = np.linspace(float(xi), 30, 4000)
    Dsign[str(a)] = dict(x_isco=float(xi), lamc_half=float(lam / 2), D_at_isco=float(D(xi)), min_D_grid=float(min(D(mp.mpf(v)) for v in grid)),
                         all_stable_g_le_1=bool(min(D(mp.mpf(v)) for v in grid) >= 0))
A["D_scan"] = Dsign
out["A"] = A
print("A done", A["a_star"], A["g_isco_a0_r6"])

# ---------------- B. brute-force capture supremum (no critical-ray argument) ----------------


def captured(r_e, a, lam, q, n=600):
    """inward ray from equatorial r_e reaches r_+ iff R(r) > 0 on (r_+, r_e). R in units of E^2.
    R is a quartic in r, so its interior minima are at real roots of the cubic R'(r); these are evaluated exactly
    in addition to a uniform grid (a grid alone misses the narrow dip near the photon orbit -- CP06 incident)."""
    rp = 1 + np.sqrt(1 - a * a)
    K = q + (lam - a) ** 2; c0 = a * a - a * lam
    # R = (r^2 + c0)^2 - (r^2 - 2r + a^2) K = r^4 + (2c0 - K) r^2 + 2K r + c0^2 - a^2 K
    coef = np.array([1.0, 0.0, 2 * c0 - K, 2 * K, c0 * c0 - a * a * K])
    crit = [z.real for z in np.roots(np.polyder(coef)) if abs(z.imag) < 1e-12 and rp < z.real < r_e]
    r = np.concatenate([np.linspace(rp * (1 + 1e-9), r_e, n), np.array(crit)])
    return bool(np.all(np.polyval(coef, r) > 0))


def g_bf(r_e, a, nlam=1500, nq=6):
    x = np.sqrt(r_e); num = np.sqrt(x ** 3 * (x ** 3 - 3 * x + 2 * a)); best = 0.0; best_lam = None
    # local photon directions restrict (lam, q): R(r_e) >= 0 ; scan lam from far negative to +ve
    lam_hi = (r_e * r_e + a * a) / a if a > 0 else 50.0
    for q in np.linspace(0, 3.0, nq):
        for lam in np.linspace(-15, min(lam_hi, 15) - 1e-9, nlam):
            Re = (r_e * r_e + a * a - a * lam) ** 2 - (r_e * r_e - 2 * r_e + a * a) * (q + (lam - a) ** 2)
            if Re < 0 or (x ** 3 + a - lam) <= 0:
                continue
            if captured(r_e, a, lam, q):
                g = num / (x ** 3 + a - lam)
                if g > best:
                    best, best_lam = g, lam
    return best, best_lam


B = {}
for a in [0.0, 0.5, 0.9, 0.95, 0.96, 0.998]:
    ri = float(r_isco(mp.mpf(a)))
    for r_e in [ri * 1.0005, ri * 1.3, 10.0]:
        gb, lb = g_bf(r_e, a)
        y = float(y_of_a(mp.mpf(a))); lc = a + y ** 3
        ga = float(g_of(mp.sqrt(mp.mpf(r_e)), mp.mpf(a), mp.mpf(lc)))
        B[f"{a}|{r_e:.4f}"] = dict(a=a, r=r_e, g_bruteforce=gb, lam_at_max=lb, lam_c=lc, g_lamc=ga, rel_gap=(ga - gb) / ga)
        print(f"B a={a} r={r_e:.4f}  brute {gb:.6f}  analytic {ga:.6f}", flush=True)
out["B"] = B

# ---------------- C. DEC-restricted Schwarzschild Class II ----------------
f = lambda r: 1 - 2 / r
db2 = lambda r: 2 * r * r * (3 - r) / (r - 2) ** 2            # |d(b^2)/dr_t|
P_full = mp.quad(lambda r: f(r) ** 2 * db2(r), [2, 3])         # = 1
P_dec = mp.quad(lambda r: f(r) ** 2 * db2(r), [2.5, 3])        # = 1/4
S_full = mp.quad(lambda r: f(r) ** 1.5 * db2(r), [2, 3])       # = 6 arsinh(1/sqrt2)
S_dec = mp.quad(lambda r: f(r) ** 1.5 * db2(r), [2.5, 3])
C = dict(power_integral_full=float(P_full), power_integral_dec=float(P_dec),
         classII_power_coeff_full_pi=float(4 * P_full), classII_power_coeff_dec_pi=float(4 * P_dec),
         entropy_integral_full=float(S_full), entropy_integral_check_6arsinh=float(6 * mp.asinh(1 / mp.sqrt(2))),
         classII_entropy_coeff_full_pi=float(16 / 3 * S_full), classII_entropy_coeff_dec_pi=float(16 / 3 * S_dec))
C["total_power_dec_pi"] = 108 + C["classII_power_coeff_dec_pi"]; C["total_entropy_dec_pi"] = 144 + C["classII_entropy_coeff_dec_pi"]
C["total_power_full_pi"] = 108 + C["classII_power_coeff_full_pi"]; C["total_entropy_full_pi"] = 144 + C["classII_entropy_coeff_full_pi"]
shell = lambda r: 4 * f(r) ** 2 * (r ** 3 / (r - 2) - 27)
rmax = mp.findroot(lambda r: mp.diff(shell, r), 2.3)
C["single_shell_max_r"] = float(rmax); C["single_shell_max_pi"] = float(shell(rmax))
C["single_shell_at_2.5_pi"] = float(shell(mp.mpf(2.5))); C["single_shell_decreasing_on_2.5_3"] = bool(mp.diff(shell, 2.5) < 0)
C["single_shell_entropy_at_2.5_pi"] = float(16 / 3 * f(2.5) ** 1.5 * (2.5 ** 3 / 0.5 - 27))
C["DEC_ratio_threshold"] = "sigma_t/sigma = 1/[2(r-2)] <= 1  <=>  r >= 2.5"
out["C"] = C
print("C", json.dumps(C, indent=0))

json.dump(out, open(os.path.join(ROOT, "DATA", "E26_p01_review_checks.json"), "w"), indent=1, default=str)

# ---------------- figure: dense transition curve ----------------
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
mp.mp.dps = 30
aa = np.concatenate([np.linspace(0, 0.9, 181), np.linspace(0.9, 0.999999, 400)[1:], 1 - np.logspace(-6, -14, 60)])
gg = np.array([float(g_isco(v)) for v in aa])
fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.7))
a0 = ax[0]
a0.plot(aa, gg, "-", color="#0b7285", lw=1.4, label="sup g, captured rays, prograde ISCO (581 spins)")
a0.axhline(1, color="k", lw=0.7); a0.axhline(1 / np.sqrt(3), color="#c05621", lw=0.8, ls="--", label="limit a → 1⁻: 1/√3")
a0.axvline(float(a_star), color="#6741d9", lw=0.8, ls=":", label=f"a* = {float(a_star):.8f}")
for v in B.values():
    if abs(v["r"] / float(r_isco(mp.mpf(v["a"]))) - 1.0005) < 1e-6:
        a0.plot(v["a"], v["g_bruteforce"], "o", ms=4, mfc="none", color="k")
a0.plot([], [], "o", mfc="none", color="k", ms=4, label="brute-force (λ, q) scan, r = 1.0005 r_ISCO")
a0.set_xlabel("spin a"); a0.set_ylabel("g(λ_c) at the prograde ISCO"); a0.set_ylim(0.5, 1.15)
a0.set_title("(a) captured-ray supremum vs spin", fontsize=9, loc="left"); a0.legend(fontsize=6.8, frameon=False, loc="center left", bbox_to_anchor=(0.0, 0.42))
a1 = ax[1]; om = np.logspace(0, -14, 421); go = np.array([float(g_isco(1 - mp.mpf(v))) for v in om])
a1.semilogx(om, go, "-", color="#0b7285", lw=1.4)
a1.axhline(1, color="k", lw=0.7); a1.axhline(1 / np.sqrt(3), color="#c05621", lw=0.8, ls="--")
a1.axvline(1 - float(a_star), color="#6741d9", lw=0.8, ls=":"); a1.invert_xaxis(); a1.set_ylim(0.5, 1.15)
a1.set_xlabel("1 − a (log scale; extremality to the right)"); a1.set_ylabel("g(λ_c) at the prograde ISCO")
a1.set_title("(b) approach to 1/√3 as a → 1⁻", fontsize=9, loc="left")
fig.tight_layout(); fig.savefig(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP06_P01_transition.png"), dpi=180)
print("figure written")
