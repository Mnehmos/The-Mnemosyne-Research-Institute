"""E26c: checks of NEON CP06 closed forms (delay-stability law, near-extremal scalings, spin-specialisation ratio, pump law)."""
import json, os, mpmath as mp
mp.mp.dps = 40
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
def r_isco(a):
    z1 = 1 + (1 - a*a)**(mp.mpf(1)/3)*((1 + a)**(mp.mpf(1)/3) + (1 - a)**(mp.mpf(1)/3)); z2 = mp.sqrt(3*a*a + z1*z1)
    return 3 + z2 - mp.sqrt((3 - z1)*(3 + z1 + 2*z2))
y_of_a = lambda a: mp.sqrt(2 + 2*mp.cos(mp.mpf(2)/3*mp.acos(-a)))
out = {}
crit = lambda K: mp.acos(-1/mp.mpf(K))/mp.sqrt(K*K - 1)
out["delay_crit_K4"] = float(crit(4))
# check root: tau=1, s=i w on the boundary satisfies i w + 1 + K e^{-i w td} = 0
K = mp.mpf(4); w = mp.sqrt(K*K - 1); td = crit(4)
out["char_eq_residual_at_boundary"] = float(abs(1j*w + 1 + K*mp.e**(-1j*w*td)))
# just beyond: dominant root real part changes sign (solve near i w)
for f in [0.99, 1.01]:
    s = mp.findroot(lambda s: s + 1 + K*mp.e**(-s*td*f), 1j*w)
    out[f"Re_root_td_x{f}"] = float(mp.re(s))
sc = {}
for e in ["1e-6", "1e-9", "1e-12"]:
    eps = mp.mpf(e); a = 1 - eps
    sc[e] = dict(x_isco_minus1_over_eps13=float((mp.sqrt(r_isco(a)) - 1)/eps**(mp.mpf(1)/3)), target=float(2**(-mp.mpf(1)/3)),
                 y_minus1_over_sqrt=float((y_of_a(a) - 1)/mp.sqrt(2*eps/3)))
out["near_extremal"] = sc
out["spin_specialisation_ratio"] = 0.2269/0.1343
out["pump_exponent"] = 3/0.8
json.dump(out, open(os.path.join(ROOT, "DATA", "E26c_neon_cp06_checks.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
