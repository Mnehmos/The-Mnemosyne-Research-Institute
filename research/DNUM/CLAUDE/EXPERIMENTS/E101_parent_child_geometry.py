"""
CLAUDE-DNUM E101 — parent-child spacetime geometry: nonsingular black-hole interiors and what they can inherit
(Verification Order 05 item 9).

A  General static/Kantowski-Sachs metrics ds^2 = -f dt^2 + dr^2/f + r^2 dOmega^2, f = 1 - 2m(r)/r (valid where f < 0, r timelike):
   G^t_t = G^r_r = -2m'/r^2, G^th_th = -m''/r (sympy). With T^mu_nu = diag(A, A, B, B), any null k gives
   T k k = (B - A)(k_th k^th + k_ph k^ph), so the NEC holds iff 2m' - r m'' >= 0  <=>  d(m'/r^2)/dr <= 0 (both regions).
B  Frolov-Markov-Mukhanov (limiting curvature) matching: Schwarzschild interior (m = M) joined on a spacelike surface r = r0 to a
   de Sitter core (m = r^3/(2 l^2)): continuity of the induced metric needs r0^3 = 2 M l^2 (and l < r0 < 2M, i.e. l < 2M);
   m'/r^2 jumps from 3/(2l^2) (core) to 0 (parent) outward, so the layer satisfies the NEC (A). The child region contains a
   de Sitter horizon r = l.
C  Smooth version (Hayward-type m = M r^3/(r^3 + 2 M l^2)): NEC holds; horizons r+ ~ 2M, r- ~ l; inner (Cauchy) horizon surface
   gravity kappa- -> c/l for l << M: perturbations entering the child core are blueshifted as exp(kappa- v) (mass inflation).
D  Logic: trapped surfaces + NEC + a non-compact Cauchy surface imply null incompleteness (Penrose 1965). A nonsingular parent-child
   interior that keeps the NEC must therefore lose global hyperbolicity (Cauchy horizon) or change topology (Borde 1997, snippet).
E  Inheritance count: a stationary parent passes at most (M, J, Q); the child core curvature scale l is universal in these models;
   all further information must cross the inner horizon, where the linear transfer operator diverges unless kappa- = 0.
Output: DATA/E101_parent_child_geometry.json
"""
import json, os, platform
import numpy as np
import sympy as sp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E101", python=platform.python_version())
tt, r, th, ph = sp.symbols("t r theta phi")
m = sp.Function("m")(r)
f = 1 - 2 * m / r
g = sp.diag(-f, 1 / f, r**2, r**2 * sp.sin(th)**2)
X = [tt, r, th, ph]; ginv = g.inv()
Gam = [[[sum(ginv[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d])) for d in range(4)) / 2
         for c in range(4)] for b in range(4)] for a in range(4)]
def Ric(b, c):
    return sp.simplify(sum(sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][b][a], X[c]) +
                           sum(Gam[a][a][d] * Gam[d][b][c] - Gam[a][c][d] * Gam[d][b][a] for d in range(4)) for a in range(4)))
R = sp.Matrix(4, 4, lambda b, c: Ric(b, c))
Rs = sp.simplify(sum(ginv[a, b] * R[a, b] for a in range(4) for b in range(4)))
Gmix = sp.simplify(ginv * R - sp.eye(4) * Rs / 2)
out["A_einstein"] = dict(G_tt=str(sp.simplify(Gmix[0, 0])), G_rr=str(sp.simplify(Gmix[1, 1])), G_thth=str(sp.simplify(Gmix[2, 2])),
                         NEC="2 m' - r m'' >= 0  <=>  d(m'/r^2)/dr <= 0")
print(out["A_einstein"])
# ---------------- B: FMM matching
M, l, r0 = sp.symbols("M l r_0", positive=True)
fS = 1 - 2 * M / r0; fdS = 1 - r0**2 / l**2
sol = sp.solve(sp.Eq(fS, fdS), r0)
out["B_FMM"] = dict(r0_solutions=[str(s) for s in sol], condition="l < r0 < 2M  <=>  l < 2M",
                    layer_NEC="m'/r^2: 3/(2 l^2) inside -> 0 outside (decreasing): NEC satisfied by the transition layer",
                    child="de Sitter core with horizon at r = l; universal scale l")
# ---------------- C: Hayward-type smooth interior
def hayward(Mv, lv):
    import mpmath as mp
    mp.mp.dps = 120
    Mv, lv = mp.mpf(Mv), mp.mpf(lv)
    rts = mp.polyroots([1, -2 * Mv, 0, 2 * Mv * lv**2], maxsteps=500, extraprec=2000)
    roots = sorted(mp.re(x) for x in rts if abs(mp.im(x)) < mp.mpf(10)**-60 * Mv and mp.re(x) > 0)
    fpr = lambda x: mp.diff(lambda y: 1 - 2 * Mv * y**2 / (y**3 + 2 * Mv * lv**2), x)
    return [float(x) for x in roots], [float(abs(fpr(x)) / 2) for x in roots]
rowsC = []
c = 2.99792458e8; G = 6.67430e-11; Msun = 1.98892e30
for Mphys in [10.0, 4e6]:
    Mg = G * Mphys * Msun / c**2
    for lphys in [1.6e-35, 1.0, 1e3]:
        roots, kap = hayward(Mg, lphys)
        rowsC.append(dict(M_Msun=Mphys, l_m=lphys, horizons_m=roots, kappa_minus_per_m=kap[0] if roots else None,
                          efold_time_s=1 / (kap[0] * c) if roots else None, kappa_plus_per_m=kap[-1] if roots else None))
rr_ = sp.symbols("rr", positive=True)
mh = M * rr_**3 / (rr_**3 + 2 * M * l**2)
nec_h = sp.simplify(sp.diff(sp.diff(mh, rr_) / rr_**2, rr_))
out["C_hayward"] = dict(rows=rowsC, d_dr_mprime_over_r2=str(sp.factor(nec_h)), NEC="satisfied (derivative <= 0)",
                        kerr_inner_kappa="kappa- = (r+ - r-)/(2(r-^2 + a^2)) — finite, also a Cauchy horizon")
print(rowsC)
out["D_logic"] = ["Penrose 1965: trapped surface + NEC + non-compact Cauchy surface => null geodesic incompleteness",
                  "FMM and Hayward-type interiors satisfy the NEC (A-C) and avoid the singularity by an inner (Cauchy) horizon: they are not globally hyperbolic",
                  "Borde 1997 (snippet): regular black holes require a Cauchy horizon or topology change",
                  "Rotation (Kerr) and charge add inner horizons with finite kappa-; anisotropy is intrinsic (Kantowski-Sachs interior)",
                  "No conservation law fixes the child's energy: the matching surface is spacelike and the core is de Sitter"]
out["E_inheritance"] = dict(
    stationary_parameters=["M (sets r0 = (2 M l^2)^(1/3), i.e. where the child history begins)", "J", "Q"],
    universal=["l (core curvature scale, model input)"],
    perturbations="enter through the inner horizon with blueshift exp(kappa- v); for l << M the e-folding time is ~ l/c, so the linear "
                  "transfer operator is undefined (mass inflation) unless the interior is inner-extremal (kappa- = 0)",
    verdict="These models give geometric inheritance of at most (M, J, Q) without causal signalling back to the parent; richer inheritance "
            "is blocked by inner-horizon instability. No model here establishes a parent-child cosmology; quantum corrections are only "
            "parametrised by l.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E101_parent_child_geometry.json"), "w"), indent=1, default=float)
