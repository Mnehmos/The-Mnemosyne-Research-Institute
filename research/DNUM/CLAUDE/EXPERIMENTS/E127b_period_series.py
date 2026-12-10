"""
CLAUDE-DNUM E127b — analytic bounce correction to the effective-interior period (PRS12 / VO09 item 3; principal's H31).

Natural normalisation (G = c = 1, time in units of A): a_dot^2 = 1/a - b/a^4 - 1, b = B/A^4 (dust, effective rho/rho_c term).
  T_hat(b) = 2 int_{a_min}^{a_max} a^2 da / sqrt(a^3 - a^4 - b),   T_hat(0) = pi.

COMPETING HYPOTHESES / REJECTION CRITERIA (registered before running):
 H31   (principal) T/T0 = 1 + C eps^(5/6) + O(eps), C = B(-5/6,-1/2)/(3 pi) = 0.8246010787299046.
 H31s  (this layer, derived below) the exact convergent dual series
         T_hat(b) = pi + sum_{n>=1, 3 not | n} (2/3) [(1/2)_n / n!] B(-1/2 - n/3, 1/2 - n) b^(1/2 + n/3),   b < 27/256,
       i.e. no integer powers of b, no b^(1/2) and no b^(3/2) term; the first terms are b^(5/6), b^(7/6), b^(11/6), b^(13/6).
 H31n  normalisation: the O(eps) term reported by the principal (coefficient ~1) and by E127 (fit 1.07) is a change of
       variables (eps vs b, T0 vs pi A), not dynamics.
 Rejection: H31s rejected if |T_hat - series| > 1e-40 at 60-digit quadrature for any b in {1e-3 ... 1e-30}; H31 rejected if the
 n = 1 coefficient differs from C; H31n rejected if no exact change of variables reproduces the principal's six C_eff values
 to 1e-12.
Derivation (dual series / Mellin–Barnes). Outer expansion of (a^3(1-a) - b)^(-1/2) in b gives terms
  b^k c_k int_0^1 a^(1/2-3k) (1-a)^(-1/2-k) da = b^k c_k B(3/2-3k, 1/2-k),  c_k = (1/2)_k/k!,
  and 1/Gamma(2-4k) = 0 for k >= 1: every outer correction vanishes.
Inner region a = b^(1/3) u: integrand = b^(1/2) u^2 (u^3 - 1 - b^(1/3) u^4)^(-1/2); expanding in b^(1/3) and substituting
  v = u^-3 gives (1/3) int_0^1 v^(-3/2-n/3) (1-v)^(-1/2-n) dv = (1/3) B(-1/2-n/3, 1/2-n) (finite-part = analytic continuation),
  zero when Gamma(-4n/3) has a pole (3 | n). The sum of the two regularised series is the integral (no overlap terms because
  the exponent sets {k} and {1/2+n/3} never coincide, so no logarithms). n = 1: (2/3)(1/2)(1/3)B(-5/6,-1/2) = pi C.
  Radius of convergence: term ratio -> (4^(4/3)/3) b^(1/3), i.e. b < 27/256, exactly where a_min and a_max merge (a = 3/4).
Output: DATA/E127b_period_series.json
"""
import json, os
import mpmath as mp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
mp.mp.dps = 70


def roots(b):
    amin = mp.findroot(lambda a: a**3 - a**4 - b, b**(mp.mpf(1) / 3) * (1 + b**(mp.mpf(1) / 3)))
    amax = mp.findroot(lambda a: a**3 - a**4 - b, 1 - b)
    return amin, amax


def T_hat(b):
    """quadrature with exact factorisation: a^4 - a^3 + b = (a - amin)(a - amax)(a^2 + s a + r); a = amin + (amax-amin)(1-cos th)/2"""
    b = mp.mpf(b); amin, amax = roots(b)
    s = amin + amax - 1                                   # coefficient matching of a^3
    r = b / (amin * amax)                                 # constant term
    q = lambda a: a * a + s * a + r
    h = (amax - amin) / 2
    a_of = lambda th: amin + h * (1 - mp.cos(th))
    f = lambda th: a_of(th)**2 / mp.sqrt(q(a_of(th)))
    # breakpoints where a - amin ~ amin 10^k (the integrand varies on the scale amin near th = 0)
    pts = [mp.mpf(0)]
    k = -2
    while amin * mp.mpf(10)**k < h:
        pts.append(2 * mp.asin(mp.sqrt(amin * mp.mpf(10)**k / (2 * h)))); k += 1
    pts += [mp.pi / 2, mp.pi]
    pts = sorted(set(pts))
    return 2 * mp.quad(f, pts)


def coeff(n):
    if n % 3 == 0:
        return mp.mpf(0)
    cn = mp.rf(mp.mpf(1) / 2, n) / mp.factorial(n)
    Bv = mp.gamma(-mp.mpf(1) / 2 - mp.mpf(n) / 3) * mp.gamma(mp.mpf(1) / 2 - n) * mp.rgamma(-mp.mpf(4 * n) / 3)
    return mp.mpf(2) / 3 * cn * Bv


def series(b, nmax=None):
    b = mp.mpf(b)
    if nmax is None:
        nmax = int(mp.ceil(80 / max(-mp.log10(b) / 3 - mp.log10(4**(mp.mpf(4) / 3) / 3), mp.mpf("0.05")))) + 5
    return mp.pi + mp.fsum(coeff(n) * b**(mp.mpf(1) / 2 + mp.mpf(n) / 3) for n in range(1, nmax + 1))


C_PRINCIPAL = mp.beta(-mp.mpf(5) / 6, -mp.mpf(1) / 2) / (3 * mp.pi)

PRINCIPAL_TABLE = {6: "0.912528374852123", 9: "0.855016366905292", 12: "0.834480329673369",
                   18: "0.825599871239318", 24: "0.824701066654999", 30: "0.824611078609156"}


def conventions(b):
    """T/T0 and eps under candidate conventions"""
    T = T_hat(b); amin, amax = roots(mp.mpf(b))
    eps_turn = b / amax**3                                # rho(a_max)/rho_c (physical, density at rest)
    return {"N1_natural(eps=b,T0=pi*A)": (b, T / mp.pi),
            "Pa(eps=b,T0=pi*a_max)": (b, T / (mp.pi * amax)),
            "Pb(eps=rho_rest/rho_c,T0=pi*A)": (eps_turn, T / mp.pi),
            "E127(eps=rho_rest/rho_c,T0=pi*sqrt(R0^3/2M))": (eps_turn, T / (mp.pi * (1 - eps_turn)**mp.mpf(1.5)))}


if __name__ == "__main__":
    out = dict(experiment="E127b", C_principal=str(C_PRINCIPAL), C_series_n1=str(coeff(1) / mp.pi),
               C_agree=float(abs(coeff(1) / mp.pi - C_PRINCIPAL)))
    out["coefficients_over_pi"] = {f"b^({mp.mpf(1)/2 + mp.mpf(n)/3})" if False else f"n={n}": mp.nstr(coeff(n) / mp.pi, 20) for n in range(1, 9)}
    out["outer_terms_vanish"] = {f"k={k}": str(mp.rgamma(2 - 4 * k)) for k in (1, 2, 3)}
    chk = []
    for e in (3, 6, 9, 12, 18, 24, 30):
        b = mp.mpf(10)**-e
        T = T_hat(b); S = series(b)
        chk.append(dict(b=f"1e-{e}", T_quad=mp.nstr(T, 45), series_minus_quad=mp.nstr(S - T, 5),
                        C_eff_natural=mp.nstr((T / mp.pi - 1) / b**(mp.mpf(5) / 6), 18)))
        print(e, chk[-1]["series_minus_quad"], chk[-1]["C_eff_natural"], flush=True)
    out["series_vs_quadrature"] = chk
    # convergence near the radius 27/256
    for bb in ("0.05", "0.1"):
        b = mp.mpf(bb); out[f"series_vs_quad_b={bb}"] = mp.nstr(series(b, 400) - T_hat(b), 5)
    # identify the principal's convention
    rows = {}
    for name in conventions(mp.mpf(10)**-6):
        rows[name] = []
    for e, val in PRINCIPAL_TABLE.items():
        b = mp.mpf(10)**-e
        for name, (eps, ratio) in conventions(b).items():
            ce = (ratio - 1) / eps**(mp.mpf(5) / 6)
            rows[name].append(dict(e=e, C_eff=mp.nstr(ce, 16), diff_vs_principal=mp.nstr(ce - mp.mpf(val), 3)))
    out["principal_table_by_convention"] = rows
    # E127 (CP25) physical-convention expansion: T/T0 = (1-eps)^(-3/2) * T_hat(b)/pi, b = eps (1-eps)^3 a-priori; first terms
    out["physical_convention_expansion"] = "T/T0 = 1 + C eps^(5/6) + (3/2) eps + C7 eps^(7/6) + O(eps^(11/6)) ... (see C26)"
    print(json.dumps({k: out[k] for k in ("C_principal", "C_series_n1", "coefficients_over_pi", "principal_table_by_convention")}, indent=1))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E127b_period_series.json"), "w"), indent=1)
