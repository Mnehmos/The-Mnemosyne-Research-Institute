"""
CLAUDE-DNUM E112d — independent verification of the principal's closed-form constant-compactness counterexample (PRS08 II,
VO07A E112d / E121a). REJECTION CRITERION (principal's): any error in equilibrium, junction conditions or DEC invalidates it.

Construction (PRS08): flat cavity r < 1 | shell at r = 1 | envelope 1 < r < e^S with x = 2m/r = const, u = x, v = lam x,
z from dz/ds = 2 lam x - (x+z)^2/(2(1-x)), z(0) = z0 | shell at r = e^S | Schwarzschild with x_+ at r = e^S.
Checks, written WITHOUT the principal's code and without the E104/E112b/E112c pipeline:
 A  sympy: the closed-form z(s) solves the Riccati ODE with z(0) = z0; the closed-form I(S) has dI/dS = (x+z)/(2(1-x)), I(0) = 0.
 B  sympy, from scratch: Einstein tensor of ds^2 = -e^{2 Phi(r)} dt^2 + dr^2/(1 - x) + r^2 dOmega^2 computed from Christoffel
    symbols (no TOV formulas), with Phi(r) = I(ln r); verify 8 pi r^2 (rho, p_r, p_t) = (x, z(ln r), lam x) exactly.
 C  junctions from the extrinsic curvature of r = const, n = sqrt(f) d_r: K^th_th = sqrt(f)/r, K^t_t = sqrt(f) Phi';
    4 pi sigma = -[K^th_th], 8 pi P = [K^t_t] + [K^th_th] (Lanczos/Israel for a static shell).
 D  interval arithmetic (mpmath.iv, 60 digits): kappa, D, M_p, both shell margins sigma - |P|, envelope DEC margins
    (u - |z| on [min z, max z] -- z is monotone between z(0) and the fixed point z* = b - x, shown analytically), x < 1.
 E  compare every number reported in PRS08.
Output: DATA/E112d_closed_form_counterexample.json
"""
import json, os, platform
import sympy as sp
import mpmath as mp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E112d", python=platform.python_version())

# ---------- A: closed form ----------
s, S, x, z0, lam = sp.symbols("s S x z0 lam", positive=True)
b = sp.sqrt(4 * lam * x * (1 - x)); C = (x + z0 - b) / (x + z0 + b); E_ = sp.exp(-b * s / (1 - x))
z = b * (1 + C * E_) / (1 - C * E_) - x
ode_res = sp.diff(z, s) - (2 * lam * x - (x + z)**2 / (2 * (1 - x)))
I = b * s / (2 * (1 - x)) + sp.log((1 - C * E_) / (1 - C))
num = {x: sp.Rational(889, 1000), z0: sp.Rational(44, 100), lam: sp.Rational(99, 100)}
chk = lambda e: max(abs(complex(sp.N(e.subs(num).subs(s, sv), 40))) for sv in (0, sp.Rational(1, 50), sp.Rational(87, 1000), sp.Rational(1, 3)))
out["A_closed_form"] = dict(ode_residual_simplified=str(sp.simplify(ode_res)), ode_residual_numeric_max=float(chk(ode_res)),
                            z_at_0_minus_z0=str(sp.simplify(z.subs(s, 0) - z0)),
                            dI_minus_integrand_numeric_max=float(chk(sp.diff(I, s) - (x + z) / (2 * (1 - x)))),
                            I_at_0=str(sp.simplify(I.subs(s, 0))))

# ---------- B: Einstein tensor from scratch ----------
t, r, th, ph = sp.symbols("t r theta phi", positive=True)
Phi = I.subs(s, sp.log(r)).subs(num)
xx = num[x]
g = sp.diag(-sp.exp(2 * Phi), 1 / (1 - xx), r**2, r**2 * sp.sin(th)**2)
X = [t, r, th, ph]; gi = g.inv()
Gam = [[[sum(gi[a, d] * (sp.diff(g[d, b_], X[c]) + sp.diff(g[d, c], X[b_]) - sp.diff(g[b_, c], X[d])) for d in range(4)) / 2
          for c in range(4)] for b_ in range(4)] for a in range(4)]
def Ric(b_, c):
    return sum(sp.diff(Gam[a][b_][c], X[a]) - sp.diff(Gam[a][b_][a], X[c]) +
               sum(Gam[a][a][d] * Gam[d][b_][c] - Gam[a][c][d] * Gam[d][b_][a] for d in range(4)) for a in range(4))
R_ = sp.Matrix(4, 4, lambda i, j: Ric(i, j))
Rs = sum(gi[i, j] * R_[i, j] for i in range(4) for j in range(4))
G_mixed = lambda i: sum(gi[i, k] * (R_[k, i] - Rs * g[k, i] / 2) for k in range(4))       # G^i_i
zr = z.subs(num).subs(s, sp.log(r))
target = {"rho": (-G_mixed(0), xx), "p_r": (G_mixed(1), zr), "p_t": (G_mixed(2), num[lam] * xx)}   # times r^2 (8 pi absorbed)
B = {}
for k, (Gk, tgt) in target.items():
    expr = Gk * r**2 - tgt
    vals = [abs(sp.N(expr.subs(r, rv), 40)) for rv in (1, sp.Rational(102, 100), sp.Rational(105, 100), sp.exp(sp.Rational(87, 1000)))]
    B[k] = float(max(vals))
out["B_einstein_tensor_max_residual"] = B

# ---------- C/D: junctions and DEC in interval arithmetic ----------
mp.iv.dps = 60
def certify(xv, z0v, Sv, lamv, xpv):
    iv = mp.iv
    xv, z0v, Sv, lamv, xpv = (iv.mpf(v) for v in (xv, z0v, Sv, lamv, xpv))
    q = iv.sqrt(1 - xv); qp = iv.sqrt(1 - xpv)
    bb = iv.sqrt(4 * lamv * xv * (1 - xv)); CC = (xv + z0v - bb) / (xv + z0v + bb); ES = iv.exp(-bb * Sv / (1 - xv))
    zS = bb * (1 + CC * ES) / (1 - CC * ES) - xv
    Ienv = bb * Sv / (2 * (1 - xv)) + iv.log((1 - CC * ES) / (1 - CC))
    R2 = iv.exp(Sv)
    # inner shell r = 1: inside flat (sqrt f = 1, Phi' = 0); outside sqrt f = q, Phi' = (x + z0)/(2 (1 - x)) / r
    Kth_in, Kth_out = 1, q
    Kt_in, Kt_out = 0, q * (xv + z0v) / (2 * (1 - xv))
    sig1 = -(Kth_out - Kth_in) / (4 * iv.pi); P1 = ((Kt_out - Kt_in) + (Kth_out - Kth_in)) / (8 * iv.pi)
    # outer shell r = R2: inside envelope sqrt f = q, Phi' = (x + zS)/(2 (1 - x) R2); outside vacuum Phi' = x+/(2 R2 (1 - x+))
    Kth_i, Kth_o = q / R2, qp / R2
    Kt_i, Kt_o = q * (xv + zS) / (2 * (1 - xv) * R2), qp * xpv / (2 * (1 - xpv) * R2)
    sig2 = -(Kth_o - Kth_i) / (4 * iv.pi); P2 = ((Kt_o - Kt_i) + (Kth_o - Kth_i)) / (8 * iv.pi)
    # proper masses: shells 4 pi R^2 sigma; envelope Int 4 pi r^2 rho dr / sqrt(f) = x (R2 - 1)/(2 q)
    Mp = 4 * iv.pi * sig1 + xv * (R2 - 1) / (2 * q) + 4 * iv.pi * R2**2 * sig2
    lnD = Ienv - iv.log(qp)
    kap = Mp / lnD
    zstar = bb - xv
    return dict(kappa=kap, lnD=lnD, D=iv.exp(lnD), Mp=Mp, zS=zS, zstar=zstar, sig1=sig1, P1=P1, sig2=sig2, P2=P2,
                inner_margin=sig1 - abs(P1), outer_margin=sig2 - abs(P2), inner_ratio=P1 / sig1, outer_ratio=P2 / sig2,
                env_u_minus_absz=xv - max(abs(z0v), abs(zstar)), env_u_minus_absv=xv * (1 - lamv),
                dzds_at_z0=2 * lamv * xv - (xv + z0v)**2 / (2 * (1 - xv)), x=xv, xp_minus_x=xpv - xv)
P08 = ("0.889", "0.44", "0.087", "0.99", "0.919")
c = certify(*P08)
fmt = lambda v: [mp.nstr(v.a, 25), mp.nstr(v.b, 25)]
out["D_interval_PRS08"] = {k: fmt(v) for k, v in c.items()}
K0 = mp.iv.mpf(4) / (5 * mp.iv.log(5))
checks = dict(kappa_below_kappa0=bool((c["kappa"].b < K0.a)), inner_DEC=bool(c["inner_margin"].a > 0), outer_DEC=bool(c["outer_margin"].a > 0),
              sigma_pos=bool(c["sig1"].a > 0 and c["sig2"].a > 0), env_rho_ge_abs_pr=bool(c["env_u_minus_absz"].a > 0),
              env_rho_ge_abs_pt=bool(c["env_u_minus_absv"].a > 0), no_horizon=bool(c["x"].b < 1 and mp.iv.mpf(P08[4]).b < 1),
              z_monotone_toward_fixed_point=bool(c["dzds_at_z0"].b < 0 and c["zstar"].b < mp.iv.mpf(P08[1]).a),
              mass_increases_outward=bool(c["xp_minus_x"].a > 0))
out["D_checks"] = checks
out["D_monotonicity_argument"] = ("Riccati RHS F(z) = 2 lam x - (x+z)^2/(2(1-x)) is strictly decreasing for z > -x and vanishes at "
                                  "z* = b - x; z0 > z* gives z'(0) < 0 and z(s) decreases monotonically to z* without crossing it "
                                  "(uniqueness), so z(s) in (z*, z0] and max |z| = max(|z0|, |z*|) < x.")
# ---------- E: compare with PRS08 ----------
out["E_compare_PRS08"] = dict(kappa=[mp.nstr(c["kappa"].a, 22), "0.49507228490689804581..82"], D=[mp.nstr(c["D"].a, 8), "5.468"],
                              Mp=[mp.nstr(c["Mp"].a, 9), "0.8410805"], inner_ratio=[mp.nstr(c["inner_ratio"].a, 6), "0.99550"],
                              outer_ratio=[mp.nstr(c["outer_ratio"].a, 6), "0.99360"],
                              delta_kappa=[mp.nstr((K0 - c["kappa"]).a, 14), "0.00199566274079"])
out["verdict"] = ("VERIFIED" if all(checks.values()) and max(B.values()) < 1e-30 and out["A_closed_form"]["ode_residual_numeric_max"] < 1e-30
                  else "NOT VERIFIED")
print(json.dumps(out, indent=1, default=str))
json.dump(out, open(os.path.join(ROOT, "DATA", "E112d_closed_form_counterexample.json"), "w"), indent=1, default=str)
