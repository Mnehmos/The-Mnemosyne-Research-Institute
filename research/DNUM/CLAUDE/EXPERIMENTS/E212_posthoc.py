"""CLAUDE-DNUM E212 POST HOC (labelled; registered E212a/E212b failures kept). Both failures are double-precision
cancellation: S_cap terms scale as 1/(kappa Lambda) (~1e4 for row 1 of E212a; ~1e9 at kappa = 1e-8 in E212b) while B is O(1e-3)
or O(0.1). Re-evaluate the same formulas in 60-digit mpmath with the same parameters and the same criteria."""
import json, os, mpmath as mp
mp.mp.dps = 60
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
P = os.path.join(ROOT, "DATA", "E212_origin_reproduction_asymmetry.json"); d = json.load(open(P))
PI2 = mp.pi**2
def S_cap(L, r, s, k):
    return -6 * PI2 * r**2 / k if L == 0 else -(4 * PI2 / (k * L)) * (1 - s * (1 - L * r**2)**mp.mpf(1.5))
def Bfun(VA, VB, sig, r, sA, k):
    return 2 * PI2 * sig * r**3 + S_cap(k * VB / 3, r, 1, k) - S_cap(k * VA / 3, r, sA, k)
def bounce(VA, VB, sig, k=mp.mpf(1)):
    VA, VB, sig = mp.mpf(VA), mp.mpf(VB), mp.mpf(sig); eps = VA - VB
    inv = k * VA / 3 + (eps / (3 * sig) - k * sig / 4)**2; sA = 1 if eps / (3 * sig) - k * sig / 4 >= 0 else -1
    r = 1 / mp.sqrt(inv); return r, Bfun(VA, VB, sig, r, sA, k), sA
rows = []
for g in d["E212a_grid"]:
    r, B, sA = bounce(g["VA"], g["VB"], g["sig"]); h = r * mp.mpf(10)**-20
    dB = (Bfun(mp.mpf(g["VA"]), mp.mpf(g["VB"]), mp.mpf(g["sig"]), r + h, sA, 1) - Bfun(mp.mpf(g["VA"]), mp.mpf(g["VB"]), mp.mpf(g["sig"]), r - h, sA, 1)) / (2 * h)
    rows.append(dict(VA=g["VA"], VB=g["VB"], sig=g["sig"], B=float(B), rel_dB=float(abs(dB) / (abs(B) / r))))
k = mp.mpf("1e-8"); r, B, _ = bounce(1.0, 0.5, 0.1, k); B0 = 27 * PI2 * mp.mpf("0.1")**4 / (2 * mp.mpf("0.5")**3)
flat = dict(B=float(B), B0=float(B0), ratio_minus_1=float(B / B0 - 1))
d["posthoc_mp"] = dict(E212a=rows, E212b=flat)
d["verdict"]["E212a_note"] = "FAILED as registered: double-precision cancellation in row 1 (B ~ 1e-3 vs terms ~ 1e4)"
d["verdict"]["E212b_note"] = "FAILED as registered: double-precision cancellation at kappa = 1e-8 (terms ~ 1e9) gave B = -262"
d["verdict"]["posthoc_E212a_mp"] = bool(all(x["rel_dB"] < 1e-7 for x in rows))
d["verdict"]["posthoc_E212b_mp"] = bool(abs(flat["ratio_minus_1"]) < 1e-5)
json.dump(d, open(P, "w"), indent=1, default=float); print(rows[0], flat, d["verdict"])
