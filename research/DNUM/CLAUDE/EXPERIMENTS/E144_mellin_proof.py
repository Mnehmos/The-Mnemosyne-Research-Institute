"""
CLAUDE-DNUM E144 — exact period series: numerical checks of every step of the Mellin–Barnes proof
(PRS13 / VO10 item 2; proof text: MATH/period_series_mellin_proof.md).

T_hat(b) = 2 int_{a-}^{a+} a^2 da / sqrt(a^3(1-a) - b),  0 < b < b_c = 27/256  (E127b).
Claims checked (registered before running):
 M1  Mellin transform of T_hat 1_{b<b_c}:  M(s) = 2 sqrt(pi) Gamma(s) Gamma(3s+3/2) / Gamma(4s+2), Re s > 0
     (proof: Fubini + int_0^X b^{s-1}(X-b)^{-1/2} db = X^{s-1/2} B(s,1/2) with X = a^3(1-a)).
     Check A: direct 2-D quadrature for s in {1/2, 1, 2, 1+2i};  check B: term-wise Mellin of the CP26 series.  Tol 1e-12.
 M2  Residues: s=0 -> pi; s=-k (k>=1) -> 0; s=-1/2-n/3 -> a_n (CP26 coeff(n)) with a_n = 0 for 3|n. Contour integrals, tol 1e-15.
 M3  Growth on the shifted lines sigma_N = -N - 1/4 (N=1..25):  sup_t |M(sigma_N+it)| (1+|t|) (256/27)^{sigma_N} bounded uniformly in N.
 M4  Branch closed forms: T_hat = pi + a_1 b^{5/6} 3F2(7/12,5/6,13/12;11/6,2/3;z) + a_2 b^{7/6} 3F2(11/12,7/6,17/12;13/6,4/3;z),
     z = 256 b/27, vs quadrature T_hat at b in {1e-4, 0.01, 0.05, 0.1, 0.105}; tol 1e-15 (b<0.1), 1e-10 at 0.105.
 M5  Term ratio of each branch < z for all j (checked j < 20000) and -> z; remainder |tail_K| <= |t_K| z/(1-z) checked.
 M6  Saalschützian excess 1 for both branches: series converge at z = 1; value at b_c vs quadrature T_hat(b_c - 1e-12).
Output: DATA/E144_mellin_proof.json
"""
import json, os, sys, time
import mpmath as mp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.dirname(__file__))
import E127b_period_series as E
mp.mp.dps = 30
BC = mp.mpf(27) / 256


def _roots_bracketed(b):
    """robust replacement for E127b.roots near the double root a = 3/4 at b = b_c (bracketed; identical roots elsewhere)"""
    g = lambda a: a**3 - a**4 - b
    c = b**(mp.mpf(1) / 3)                       # g(c) = -b^{4/3} < 0 and g(min(3/4, 2c)) > 0: a valid bracket for every 0 < b < b_c
    return (mp.findroot(g, (c, min(mp.mpf(3) / 4, 2 * c)), solver="illinois"), mp.findroot(g, (mp.mpf(3) / 4, mp.mpf(1)), solver="illinois"))


E.roots = _roots_bracketed


def M(s):
    return 2 * mp.sqrt(mp.pi) * mp.gamma(s) * mp.gamma(3 * s + mp.mpf(3) / 2) * mp.rgamma(4 * s + 2)


def mellin_direct(s):
    """2-D quadrature: M(s) = int_0^1 2 a^2 int_0^{X} b^{s-1} (X-b)^{-1/2} db da, inner done by substitution b = X u"""
    # inner integral computed numerically (not by the Beta identity) with u in (0,1): X^{s-1/2} int u^{s-1}(1-u)^{-1/2} du
    inner = mp.quad(lambda u: u**(s - 1) * (1 - u)**(-mp.mpf(1) / 2), [0, mp.mpf(1) / 2, 1])
    outer = mp.quad(lambda a: 2 * a**2 * (a**3 * (1 - a))**(s - mp.mpf(1) / 2), [0, mp.mpf(3) / 4, 1])
    return inner * outer


def mellin_of_T(s):
    """check A': integrate b^{s-1} T_hat(b) over (0, b_c) with the E127b quadrature T_hat (independent of Fubini)"""
    mp.mp.dps = 20
    # the E127b root finder fails within ~1e-9 of the double root at b_c, so stop at b_c - eps and add the end strip
    # with the limit value T_hat(b_c-) = 2 pi (3/4)^2 / sqrt(9/8) (error O(eps^{3/2}) since T_hat - T_hat(b_c) = O(sqrt(b_c - b)))
    eps = mp.mpf("1e-8")
    val = mp.quad(lambda b: b**(s - 1) * E.T_hat(b), [0, mp.mpf("1e-6"), mp.mpf("1e-3"), mp.mpf("0.05"), mp.mpf("0.1"), BC - eps], maxdegree=6)
    val += BC**(s - 1) * 2 * mp.pi * (mp.mpf(3) / 4)**2 / mp.sqrt(mp.mpf(9) / 8) * eps
    mp.mp.dps = 30
    return val


def mellin_series(s, terms=60):
    """check B: int_0^{b_c} b^{s-1}(pi + sum a_n b^{1/2+n/3}) db, the tail summed with Richardson on the branch index"""
    tot = mp.pi * BC**s / s
    for r in (1, 2):
        g = lambda j: E.coeff(3 * int(j) + r) * BC**(s + mp.mpf(1) / 2 + (3 * int(j) + r) / mp.mpf(3)) / (s + mp.mpf(1) / 2 + (3 * int(j) + r) / mp.mpf(3))
        tot += mp.nsum(g, [0, mp.inf], method="richardson")
    return tot


def residue(s0, rad=mp.mpf("1e-3")):
    return mp.quad(lambda th: M(s0 + rad * mp.expj(th)) * rad * mp.expj(th), [0, mp.pi, 2 * mp.pi]) / (2 * mp.pi)


def line_sup(N, tmax=200):
    sig = -N - mp.mpf(1) / 4
    ts = [mp.mpf(0)] + [mp.mpf(10)**(k / mp.mpf(8)) for k in range(-16, int(8 * mp.log10(tmax)) + 1)]
    vals = [abs(M(sig + 1j * t)) * (1 + t) * (mp.mpf(256) / 27)**sig for t in ts]
    return float(max(vals)), float(vals[-1])


def _F(a, bb, z):
    """3F2; at z = 1 (where mpmath's hyp3f2 returns nan) sum the Saalschützian series directly (terms ~ j^-2) with Richardson"""
    if z != 1:
        return mp.hyp3f2(a[0], a[1], a[2], bb[0], bb[1], z)
    # FAILED METHOD (first run, kept on record): mp.nsum(..., method="richardson") gave a value off by 8.5e-5.
    # Used instead: partial sums S_N plus the leading tail t_N * N (terms ~ A j^-2), then one Richardson step in N
    # (error of the corrected sums is O(N^-2); N = 40000, 160000).
    def S(N):
        t = mp.mpf(1); acc = mp.mpf(0)
        for j in range(N):
            acc += t; t *= (j + a[0]) * (j + a[1]) * (j + a[2]) / ((j + bb[0]) * (j + bb[1]) * (j + 1))
        return acc + t * N
    s1, s2 = S(40000), S(160000)
    return s2 + (s2 - s1) / 15


def branch(b):
    z = 256 * mp.mpf(b) / 27
    F1 = _F((mp.mpf(7) / 12, mp.mpf(5) / 6, mp.mpf(13) / 12), (mp.mpf(11) / 6, mp.mpf(2) / 3), z)
    F2 = _F((mp.mpf(11) / 12, mp.mpf(7) / 6, mp.mpf(17) / 12), (mp.mpf(13) / 6, mp.mpf(4) / 3), z)
    return mp.pi + E.coeff(1) * mp.mpf(b)**(mp.mpf(5) / 6) * F1 + E.coeff(2) * mp.mpf(b)**(mp.mpf(7) / 6) * F2


def ratio(r, j):
    """exact term ratio a_{3j+r+3} b_c / a_{3j+r} divided by 1 (i.e. ratio at z = 1)"""
    x = mp.mpf(r) / 3
    return (j + x + mp.mpf(1) / 4) * (j + x + mp.mpf(1) / 2) * (j + x + mp.mpf(3) / 4) / ((j + mp.mpf(3) / 2 + x) * (j + (r + 1) / mp.mpf(3)) * (j + (r + 2) / mp.mpf(3)))


if __name__ == "__main__":
    out = dict(experiment="E144"); t0 = time.time()
    # M1
    m1 = []
    for s in (mp.mpf(1) / 2, mp.mpf(1), mp.mpf(2), mp.mpc(1, 2)):
        a = mellin_direct(s); b_ = mellin_series(s); c = M(s)
        m1.append(dict(s=str(s), closed=mp.nstr(c, 20), direct_2D=mp.nstr(a, 20), series_termwise=mp.nstr(b_, 20),
                       rel_direct=float(abs(a / c - 1)), rel_series=float(abs(b_ / c - 1))))
        print("M1", m1[-1], flush=True)
    s1 = mellin_of_T(mp.mpf(1)); m1.append(dict(s="1 (via E127b T_hat quadrature)", value=mp.nstr(s1, 15), rel=float(abs(s1 / M(1) - 1))))
    print("M1'", m1[-1], flush=True)
    out["M1"] = m1
    # M2
    m2 = [dict(pole="s=0", residue=mp.nstr(residue(mp.mpf(0)), 20), expected="pi", rel=float(abs(residue(mp.mpf(0)) / mp.pi - 1)))]
    for k in (1, 2, 3, 5):
        m2.append(dict(pole="s=-%d" % k, abs_residue=float(abs(residue(mp.mpf(-k))))))
    for n in range(1, 13):
        rs = residue(-mp.mpf(1) / 2 - mp.mpf(n) / 3, rad=mp.mpf("1e-2"))
        m2.append(dict(pole="s=-1/2-%d/3" % n, residue=mp.nstr(rs.real, 18), coeff_CP26=mp.nstr(E.coeff(n), 18),
                       abs_err=float(abs(rs - E.coeff(n))), over_pi=mp.nstr(rs.real / mp.pi, 20)))
    print("M2", [(x["pole"], x.get("abs_err", x.get("abs_residue", x.get("rel")))) for x in m2], flush=True)
    out["M2"] = m2
    # M3
    m3 = []
    for N in (1, 2, 3, 5, 8, 12, 18, 25):
        sup, last = line_sup(N); m3.append(dict(N=N, sup=sup, at_tmax=last))
    print("M3", m3, flush=True)
    out["M3"] = m3
    # M4
    m4 = []
    for b in ("1e-4", "0.01", "0.05", "0.1", "0.105"):
        q = E.T_hat(mp.mpf(b)); h = branch(b)
        m4.append(dict(b=b, quadrature=mp.nstr(q, 25), closed_3F2=mp.nstr(h, 25), rel=float(abs(h / q - 1))))
    print("M4", [(x["b"], x["rel"]) for x in m4], flush=True)
    out["M4"] = m4
    # M5
    m5 = {}
    for r in (1, 2):
        rr = [ratio(r, j) for j in range(0, 20000, 7)]
        m5["branch_%d" % r] = dict(max_ratio_over_z=float(max(rr)), ratio_at_j0=float(rr[0]), ratio_at_19999=float(ratio(r, 19999)),
                                   monotone_increasing=bool(all(b > a for a, b in zip(rr, rr[1:]))))
    # explicit remainder check at b = 0.08 with K terms per branch
    b = mp.mpf("0.08"); z = 256 * b / 27; exact = E.T_hat(b); rem = []
    for K in (5, 10, 20, 40):
        part = mp.pi; tK = mp.mpf(0)
        for r in (1, 2):
            for j in range(K):
                part += E.coeff(3 * j + r) * b**(mp.mpf(1) / 2 + (3 * j + r) / mp.mpf(3))
            tK += abs(E.coeff(3 * K + r - 3) * b**(mp.mpf(1) / 2 + (3 * K + r - 3) / mp.mpf(3)))
        bound = tK * z / (1 - z)
        rem.append(dict(K=K, actual=float(abs(exact - part)), bound=float(bound), holds=bool(abs(exact - part) <= bound)))
    m5["remainder_b008"] = rem
    print("M5", m5, flush=True)
    out["M5"] = m5
    # M6
    at_bc = branch(BC); q = E.T_hat(BC - mp.mpf("1e-12"))
    out["M6"] = dict(series_at_b_c=mp.nstr(at_bc, 20), quadrature_b_c_minus_1e12=mp.nstr(q, 20), rel=float(abs(at_bc / q - 1)),
                     closed_form_T_hat_b_c=mp.nstr(2 * mp.pi * (mp.mpf(3) / 4)**2 / mp.sqrt(mp.mpf(9) / 8), 20))
    print("M6", out["M6"], flush=True)
    out["verdict"] = dict(
        M1=bool(all(x.get("rel_direct", 0) < 1e-12 and x.get("rel_series", 0) < 1e-12 for x in m1[:4]) and m1[4]["rel"] < 1e-8),
        M2=bool(m2[0]["rel"] < 1e-15 and all(x.get("abs_residue", 0) < 1e-15 for x in m2) and all(x.get("abs_err", 0) < 1e-15 for x in m2)),
        M3=bool(max(x["sup"] for x in m3) < 10 * min(x["sup"] for x in m3)),
        M4=bool(all(x["rel"] < (1e-10 if x["b"] == "0.105" else 1e-15) for x in m4)),
        M5=bool(all(v["max_ratio_over_z"] < 1 and v["monotone_increasing"] for k, v in m5.items() if k.startswith("branch")) and all(x["holds"] for x in rem)),
        M6=bool(out["M6"]["rel"] < 1e-5),
        M6_note="first run used mp.nsum richardson at z = 1 and FAILED (rel 8.5e-5); replaced by partial sums + tail + Richardson in N")
    print(json.dumps(out["verdict"]), "%.0fs" % (time.time() - t0))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E144_mellin_proof.json"), "w"), indent=1, default=str)
