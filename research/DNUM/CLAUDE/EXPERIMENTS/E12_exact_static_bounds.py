"""
CLAUDE-DNUM E12 — exact static Schwarzschild bounds (tests NEON CP03 sec. 2).

Units: r_g = GM/c^2 = 1, x = r/r_g, f = 1 - 2/x. Powers in units of pi*sigma*T^4*r_g^2, radiated
entropy rates in units of pi*sigma*T^3*r_g^2 (local emitter temperature T fixed everywhere).
Invariant ray measure dG = pi d(b^2) dOmega; a Class II ray (b^2 > 27) emitted tangentially at its
turning point x_t(b) (b^2 = x^3/(x-2), 2 < x < 3) carries Killing power  (sigma T^4/pi) f(x_t)^2 dG.

  E12-A  Class II power integral  int_2^3 f^2 |d(b^2)/dx| dx = 1  (=> 4 pi), to 40 digits.
  E12-B  Class II radiated-entropy integral J_S vs NEON closed form 3 arsinh(1/sqrt 2), to 40 digits,
         and in double precision (NEON asks for 1e-14).
  E12-C  Rest-frame (local) power: coefficient of the logarithmic horizon divergence.
  E12-D  DEC cut (x >= 2.5) and the material-limited cut.
  E12-E  Finite realizations: (i) one opaque isotropic shell, (ii) any stack of nested opaque isotropic
         shells, (iii) N angle-selective shells (each emits only into the Class II rays that turn
         between it and the next shell outward, transparent otherwise). Convergence to 4 pi with N.
         Ray-traced check of (i): Monte Carlo over emission directions with exact turning-point logic.
Output: DATA/E12_exact_static_bounds.json
"""
import json, os, platform
import numpy as np
import mpmath as mp

mp.mp.dps = 40
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E12", python=platform.python_version(), numpy=np.__version__, mpmath=mp.__version__)

f = lambda x: 1 - 2 / x
db2dx = lambda x: 2 * x ** 2 * (3 - x) / (x - 2) ** 2          # |d(b^2)/dx| on (2,3)

# ---- A: Class II power ----------------------------------------------------------------------
IA = mp.quad(lambda x: f(x) ** 2 * db2dx(x), [2, 2.5, 3])
out["E12-A"] = dict(integral=str(IA), integrand_simplified="2(3-x)", classII_power_bound_pi_units=float(4 * IA),
                    abs_err_vs_1=float(abs(IA - 1)))

# ---- B: Class II radiated entropy ------------------------------------------------------------
# entropy flux at infinity per ray ~ (4/3)(sigma/pi) T_inf^3 dG, T_inf = T sqrt(f)  -> f^{3/2}
JS = mp.quad(lambda u: 2 * mp.sqrt(u * u + 2) * (1 - u * u), [0, 1])   # int sqrt(x)(3-x)/sqrt(x-2) dx, x = 2+u^2 (removes endpoint singularity)
JS_direct = mp.quad(lambda x: f(x) ** mp.mpf(1.5) * db2dx(x) / 2, [2, 2.5, 3])
JS_closed = 3 * mp.asinh(1 / mp.sqrt(2))
JS_neon_form = 3 * mp.log((1 + mp.sqrt(3)) / mp.sqrt(2))
# entropy rate (units pi sigma T^3 r_g^2) = 4 * (4/3) * 2 * J_S   [4 pi from dOmega, pi from dG absorbed]
S_II = 4 * mp.mpf(4) / 3 * 2 * JS
from scipy.integrate import quad
JS_double = quad(lambda u: 2 * np.sqrt(u * u + 2) * (1 - u * u), 0, 1, epsabs=1e-15, epsrel=1e-15)[0]  # x = 2+u^2
out["E12-B"] = dict(J_S_quadrature=str(JS), J_S_direct_x_quadrature=str(JS_direct), J_S_closed_3asinh=str(JS_closed), J_S_neon=str(JS_neon_form),
                    rel_err_40digit=float(abs(JS - JS_closed) / JS_closed),
                    J_S_double_precision=JS_double, rel_err_double=abs(JS_double - float(JS_closed)) / float(JS_closed),
                    S_classII_pi_units=str(S_II), neon_32ln=str(32 * mp.log((1 + mp.sqrt(3)) / mp.sqrt(2))),
                    S_classI_pi_units=144.0, S_reservoir_classII_pi_units=float(3 * S_II / 4))

# ---- C: local power divergence -----------------------------------------------------------------
loc = lambda eps: mp.quad(lambda x: f(x) * db2dx(x), [2 + eps, 3])
C = {}
for e in [1e-2, 1e-4, 1e-6, 1e-8]:
    C[f"{e:g}"] = dict(P_loc=float(loc(e)), over_ln=float(loc(e) / mp.log(1 / e)), minus_4ln=float(loc(e) - 4 * mp.log(1 / e)))
out["E12-C"] = dict(rows=C, note="int f |db^2/dx| = int 2x(3-x)/(x-2): coefficient of ln(1/eps) -> 4; finite part converges")

# ---- D: energy-condition cuts -------------------------------------------------------------------
F2 = lambda a: mp.quad(lambda x: 2 * (3 - x), [a, 3])          # fraction of Class II bound with x >= a
x_graphene = 2 + 1 / (2 * 6.6e-10)                              # p/sigma = 1/(2(x-2)) <= 6.6e-10
out["E12-D"] = dict(fraction_x_ge_2p5=float(F2(2.5)), pi_units_x_ge_2p5=float(4 * F2(2.5)),
                    fraction_x_ge_2p5_entropy=float(mp.quad(lambda x: f(x) ** 1.5 * db2dx(x) / 2, [2.5, 3]) / JS),
                    excess_over_108_pct=float(100 * 4 * F2(2.5) / 108), x_min_graphene=x_graphene,
                    classII_available_at_graphene_radius=0.0)


# ---- E: finite realizations ----------------------------------------------------------------------
def single_opaque_classII(x):
    """Inner face of one opaque isotropic shell at x<3: rays with 27 < b^2 < b_t(x)^2 are Class II, weight f(x)^2."""
    bt2 = x ** 3 / (x - 2)
    return 4 * f(x) ** 2 * (bt2 - 27)      # = 4 (x-2)(x-3)^2 (x+6)/x^2


xs = np.linspace(2.0005, 2.9995, 20001)
v = np.array([float(single_opaque_classII(mp.mpf(x))) for x in xs[::50]])
xi = xs[::50][np.argmax(v)]
xopt = float(mp.findroot(lambda x: mp.diff(single_opaque_classII, x), xi))
E = dict(single_opaque=dict(x_opt=xopt, classII_pi_units=float(single_opaque_classII(mp.mpf(xopt))),
                            fraction_of_4pi=float(single_opaque_classII(mp.mpf(xopt)) / 4),
                            at_x2p5=float(single_opaque_classII(mp.mpf(2.5))),
                            total_captured_at_xopt=float(4 * xopt * (xopt - 2))))


# Monte Carlo ray-trace of the single opaque shell: local emission directions, exact Schwarzschild fate
def mc_single(x, n=2_000_000, seed=5):
    rng = np.random.default_rng(seed)
    mu = np.sqrt(rng.random(n))                 # Lambertian (projected) about the face normal
    outward = rng.random(n) < 0.5                # which face
    sina = np.sqrt(1 - mu ** 2)
    b2 = (x * sina) ** 2 / (1 - 2 / x)           # sin(alpha) = b sqrt(f)/x  (alpha from radial)
    # inward face: always captured; Class II iff b^2 > 27.  outward face (x<3): b^2<27 escapes, b^2>27 returns to shell.
    capII = (~outward) & (b2 > 27)
    # per-ray Killing weight relative to local emission = f (one redshift + one clock factor)
    # total local emission of both faces = 2 * 4 pi x^2 * (sigma T^4) -> units pi sigma T^4 r_g^2: 8 x^2
    return float(8 * x ** 2 * f(x) * capII.mean())


E["single_opaque"]["mc_check_at_xopt"] = mc_single(xopt)
E["nested_opaque_stack"] = ("Class II and total capture equal those of the innermost shell's inner face; "
                            "outer shells only replace escaping Class I channels -> sup over any opaque isotropic stack = single shell")
sel = {}
for N in [1, 2, 4, 8, 16, 64, 256, 1024]:
    # N selective shells at x_k; shell k emits the Class II rays whose turning point lies in [x_k, x_{k+1}),
    # tangential-band emissivity, transparent to all other directions.  Best placement: equal steps in 2(3-x) weight
    # is not needed for the sup; use uniform spacing on (2,3] with the outermost shell at 3.
    xk = 2 + np.arange(1, N + 1) / N
    tot = 0.0
    for k in range(N):
        lo, hi = xk[k], (xk[k + 1] if k + 1 < N else 3.0)
        if hi <= lo:
            continue
        tot += float(mp.quad(lambda x: f(mp.mpf(lo)) ** 2 * db2dx(x), [lo, hi]))
    sel[N] = dict(classII_pi_units=4 * tot, fraction_of_4pi=tot)
E["angle_selective_shells_uniform"] = sel
out["E12-E"] = E
json.dump(out, open(os.path.join(ROOT, "DATA", "E12_exact_static_bounds.json"), "w"), indent=1, default=str)
for k in ["E12-A", "E12-B", "E12-C", "E12-D", "E12-E"]:
    print(k, json.dumps(out[k], default=str, indent=1))
