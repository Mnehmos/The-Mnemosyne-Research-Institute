"""
CLAUDE-DNUM E146 — dynamical effective exterior (PRS13 / VO10 item 4).

Metric (ingoing generalised Vaidya, G = c = 1):  ds^2 = -f(v,r) dv^2 + 2 dv dr + r^2 dOmega^2,
   f = 1 - 2 m_eff(v,r)/r,  m_eff = m(v) - beta(m(v))/(2 r^3)   (Misner-Sharp mass of the effective exterior).
Variant A: beta = 3 m^2/(2 pi rho_c) (influx enters through the asymptotic mass in BOTH terms); variant B: beta fixed.

Steps
 1. sympy: Einstein tensor of the metric; the ingoing energy flux seen along the outgoing null direction
    l = d_v + (f/2) d_r is G(l,l) = 2 d_v m_eff / r^2  (to be verified symbolically, with no assumption on f(v,r)).
 2. Closed form at the inner horizon (variant A): d_v m_eff(r_-) = -m'(1 - r_-/m)  (derived: rho_bar(r_-)/rho_c = 1 - r_-/(2m)),
    i.e. an increase of the asymptotic mass is NEGATIVE effective ingoing null energy at r_- (effective NEC violated there).
    Sign-flip radius: rho_bar = rho_c/2, r_flip = (3m/(2 pi rho_c))^(1/3).  Checked at 80 digits for physical parameters.
 3. Horizon kinematics: rdot_- = -d_m f m'/d_r f; leading order rdot_-/kappa_- = r_-^3 m'/(9 m^2) (derived), checked.
 4. The principal's linearised ray equation is checked numerically in E145 (H145d); the fate of overtaken rays in E145 (H145a).
PRE-REGISTERED:
 H146a  G(l,l) - 2 d_v m_eff/r^2 simplifies to 0.  Rejected otherwise.
 H146b  variant A: d_v m_eff(r_-)/m' = -(1 - r_-/m) to 1e-60 for M in {10, 4.3e6, 1e9} Msun, rho_c in {1e70 (toy), 2.11355e96 kg/m3 (Planck)};
        variant B: d_v m_eff = m' > 0 everywhere.
 H146c  rdot_-/kappa_- = r_-^3 m'/(9 m^2) to relative O(r_-/m).
Output: DATA/E146_dynamical_exterior.json
"""
import json, os
import sympy as sp
import mpmath as mp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def einstein_check():
    v, r, th, ph = sp.symbols("v r theta phi")
    F = sp.Function("F")(v, r)                  # arbitrary f(v,r)
    x = [v, r, th, ph]
    g = sp.Matrix([[-F, 1, 0, 0], [1, 0, 0, 0], [0, 0, r**2, 0], [0, 0, 0, r**2 * sp.sin(th)**2]])
    gi = g.inv()
    Gam = [[[sp.simplify(sum(gi[a, d] * (sp.diff(g[d, b], x[c]) + sp.diff(g[d, c], x[b]) - sp.diff(g[b, c], x[d])) for d in range(4)) / 2)
             for c in range(4)] for b in range(4)] for a in range(4)]
    def Ric(b, c):
        return sp.simplify(sum(sp.diff(Gam[a][b][c], x[a]) - sp.diff(Gam[a][b][a], x[c])
                               + sum(Gam[a][a][d] * Gam[d][b][c] - Gam[a][c][d] * Gam[d][b][a] for d in range(4)) for a in range(4)))
    R = sp.Matrix(4, 4, lambda b, c: Ric(b, c))
    Rs = sp.simplify(sum(gi[a, b] * R[a, b] for a in range(4) for b in range(4)))
    G = sp.simplify(R - Rs * g / 2)
    l = [1, F / 2, 0, 0]
    Gll = sp.simplify(sum(G[a, b] * l[a] * l[b] for a in range(4) for b in range(4)))
    meff = r * (1 - F) / 2
    resid = sp.simplify(Gll - 2 * sp.diff(meff, v) / r**2)
    return dict(G_ll=str(Gll), residual=str(resid), H146a=bool(resid == 0))


def horizon_closed_forms(M_msun, rho_c, dps=90):
    mp.mp.dps = dps
    M = mp.mpf(M_msun) * mp.mpf("1476.625"); rc = mp.mpf(rho_c) * mp.mpf("7.42591549e-28")   # G=c=1, metres
    beta = 3 * M**2 / (2 * mp.pi * rc)
    f = lambda r, m: 1 - 2 * m / r + 3 * m**2 / (2 * mp.pi * rc * r**4)
    g0 = (beta / (2 * M))**(mp.mpf(1) / 3)
    rm = g0                                       # fixed point r^3 = beta/(2M - r): contraction factor ~ r/(6M) << 1
    for _ in range(60):
        rm = (beta / (2 * M - rm))**(mp.mpf(1) / 3)
    assert abs(f(rm, M)) / (2 * M / rm) < mp.mpf(10)**(-dps + 10)      # residual relative to the cancelling terms
    # d_v m_eff at r_- per unit m' (variant A): d/dm [m - 3 m^2/(4 pi rho_c r^3)]
    dmeff = 1 - 6 * M / (4 * mp.pi * rc * rm**3)
    closed = -(1 - rm / M)
    rflip = (3 * M / (2 * mp.pi * rc))**(mp.mpf(1) / 3)
    dfr = mp.diff(lambda r: f(r, M), rm); dfm = mp.diff(lambda m: f(rm, m), M)
    kap = abs(dfr) / 2; rdot_per_mdot = -dfm / dfr
    out = dict(M_msun=M_msun, rho_c=rho_c, r_minus_m=float(rm), r_minus_over_M=float(rm / M),
               dmeff_dv_over_mdot_at_r_minus=float(dmeff), closed_form=float(closed), rel_err=float(abs(dmeff / closed - 1)),
               r_flip_over_r_minus=float(rflip / rm), kappa_minus_per_m=float(kap),
               rdot_over_kappa_per_mdot=float(rdot_per_mdot / kap), closed_rdot_over_kappa=float(rm**3 / (9 * M**2)),
               rdot_rel=float(abs(rdot_per_mdot / kap / (rm**3 / (9 * M**2)) - 1)))
    mp.mp.dps = 30
    return out


if __name__ == "__main__":
    out = dict(experiment="E146")
    out["einstein"] = einstein_check(); print(out["einstein"], flush=True)
    rows = [horizon_closed_forms(M, rc) for M in (10, 4.3e6, 1e9) for rc in (1e70, 2.11355e96)]
    for x in rows:
        print(x)
    out["physical"] = rows
    out["verdict"] = dict(
        H146a=out["einstein"]["H146a"],
        H146b=bool(all(x["rel_err"] < 1e-60 for x in rows) and all(x["dmeff_dv_over_mdot_at_r_minus"] < 0 for x in rows)),
        H146b_variant_B="d_v m_eff = m' identically (beta fixed): positive ingoing null energy at every r (analytic)",
        H146c=bool(all(x["rdot_rel"] < 10 * x["r_minus_over_M"] for x in rows)),
        reading=("Variant A: raising the asymptotic mass deposits NEGATIVE effective ingoing null energy at r_- (G(l,l) < 0 for "
                 "r < r_flip ~ 2^(1/3) x the rho_bar = rho_c radius); the inner apparent horizon moves outward at "
                 "rdot_- = kappa_- r_-^3 m'/(9 m^2). E145: this sign does NOT prevent DTR mass inflation; it only selects the side "
                 "(static core, f > 0) from which outgoing rays approach the Cauchy horizon."))
    print(json.dumps(out["verdict"], indent=1))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E146_dynamical_exterior.json"), "w"), indent=1, default=str)
