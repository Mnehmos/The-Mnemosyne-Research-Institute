"""
CLAUDE-DNUM E207 POST HOC P3 (labelled). The registered E207d table compared B with N_inf from tracks whose luminosity
normalisation was set to 1 (arbitrary), so that comparison has no physical meaning and is superseded here.
Physical 1+1 normalisation (recalled: one massless boson in 1+1 at temperature T radiates P = (pi/12) T^2, hbar = c = G = 1),
T = kappa_+/(2 pi) => P = kappa_+^2/(48 pi) per channel. Near extremality kappa_+ M = a eps^{1/2}, kappa_- M = a' eps^{1/2}
(coefficients measured from the exact quartic). Then M_ext d eps/dt = -a^2 eps/(48 pi M_ext^2) (M ≈ M_ext), so
eps = eps0 exp(-t/T_d), T_d = 48 pi M_ext^3/a^2, and N_inf = ∫ kappa_- dt = 2 a' sqrt(eps0) T_d/M_ext = 96 pi a' M_ext^2 sqrt(eps0)/a^2
(Planck units). Compared with the exact budget B(eps) of E195 at rho_c = rho_P, 0.41 rho_P, 1e-20 rho_P, with n_ch = 1 channel
(more channels shrink N_inf by 1/n_ch). Valid only for eps0 << 1 (eps0 = 1e-2 used).
"""
import json, os, sys, math
sys.path.insert(0, os.path.dirname(__file__))
import E193_196_exact_extremality as X
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
P = os.path.join(ROOT, "DATA", "E207_evaporation_asymptotics.json")
d = json.load(open(P))
e = 1e-10; g = X.geom(1 + e)
a = float(g["kM_plus"]) / math.sqrt(e); ap = float(g["kM_minus"]) / math.sqrt(e)
rows = []
for rf in (1.0, 0.41, 1e-20):
    Mext = X.M_ext_kg(rf * X.rhoP) / X.mP              # Planck units
    for eps0 in (1e-2,):
        Ninf = 96 * math.pi * ap * Mext**2 * math.sqrt(eps0) / a**2
        Bmin = min(X.budget(1 + x, rf * X.rhoP)["B_exact"] for x in (1e-2, 1e-4, 1e-8, 1e-12))
        rows.append(dict(rho_over_rhoP=rf, M_ext_over_mP=Mext, a=a, a_prime=ap, eps0=eps0, N_inf=Ninf, B_min_over_eps=Bmin,
                         B_exceeds_N_inf=bool(Bmin > Ninf)))
        print(rows[-1], flush=True)
d["posthoc"]["P3_physical_1p1_normalisation"] = rows
d["verdict"]["E207d_note"] = "registered comparison used arbitrary luminosity normalisation; superseded by post-hoc P3"
d["verdict"]["posthoc_P3_reported"] = True
json.dump(d, open(P, "w"), indent=1, default=float)

# crossing: remaining blueshift N_rem(eps) = 96 pi a' M_ext^2 sqrt(eps)/a^2 vs B(eps); below eps_cross the q = 2 (1+1) model
# leaves less blueshift to accumulate than the budget (window survives in that toy law). Exact B via mpmath budget is limited
# to eps >= 1e-14 by root precision; below that B is extrapolated as B(1e-14) + (1/2) ln(1e-14/eps) (fitted slope reported).
from scipy.optimize import brentq
cross = []
for r in rows:
    rf, Mext = r["rho_over_rhoP"], r["M_ext_over_mP"]
    Nrem = lambda eps: 96 * math.pi * ap * Mext**2 * math.sqrt(eps) / a**2
    B12, B14 = X.budget(1 + 1e-12, rf * X.rhoP)["B_exact"], X.budget(1 + 1e-14, rf * X.rhoP)["B_exact"]
    slope = (B14 - B12) / math.log(100)
    Bx = lambda eps: B14 + slope * math.log(1e-14 / eps)
    le = brentq(lambda l: math.log(Nrem(math.exp(l))) - math.log(Bx(math.exp(l))), math.log(1e-300), math.log(1.0))
    cross.append(dict(rho_over_rhoP=rf, B_slope_per_ln_inv_eps=slope, eps_cross=math.exp(le), B_at_cross=Bx(math.exp(le))))
    print(cross[-1], flush=True)
d["posthoc"]["P3_crossing"] = cross
d["posthoc"]["P3_reading"] = ("For the reduced-dimensional q = 2 law, the remaining blueshift falls as eps^{1/2} while B grows logarithmically, "
    "so below eps_cross the toy window survives evaporation; eps_cross is Planckian-small at macroscopic M_ext and lies "
    "where semiclassical near-extremal thermodynamics is not trusted (recalled: Preskill et al. 1991; Iliesiu–Turiaci 2020). "
    "For every 4-D species law (q >= 4) the blueshift diverges and no crossing exists.")
json.dump(d, open(P, "w"), indent=1, default=float)
