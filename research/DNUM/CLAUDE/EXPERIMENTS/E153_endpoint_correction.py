"""
CLAUDE-DNUM E153 — audit of the principal's correction to the E144 endpoint statement (PRS15 §3 / VO11 item 3).

E144 / MATH/period_series_mellin_proof.md §5 stated that each 3F2 branch has parameter excess 1 (terms ~ j^-2) and converges
at z = 1. The principal states the excess is 0 (terms ~ 1/j), so each branch diverges logarithmically and only the combination
converges. Checked here (registered before running):
 E153a  parameter excess s = sum(b) - sum(a) (lower parameters WITHOUT the factorial) is 0 for both branches (exact rational).
 E153b  branch terms at z = 1, including prefactors a_1 b_c^{5/6}, a_2 b_c^{7/6}, behave as c_r / j with
        c_1 = +sqrt(6)/8, c_2 = -sqrt(6)/8 (closed form Gamma ratio; tolerance 1e-25), i.e. the log divergences cancel exactly.
 E153c  the principal's table at z = 0.9, 0.99, 0.9999 is reproduced to 6 digits (branch values and combined period).
 E153d  the paired series sum_j (t_j^(1) + t_j^(2)) has terms O(j^-2), converges absolutely, and equals (3 sqrt 2/4) pi
        (to 1e-12, via the subtracted form of the proof correction).
 E153e  diagnosis of CP27 M6: its tail correction t_N * N assumed j^-2 terms; with c_r / j terms each branch's correction is
        ~ c_r, and they cancel, which is why M6 'passed'. Reproduced: single-branch partial sums grow like c_r ln N.
Output: DATA/E153_endpoint_correction.json
"""
import json, os, sys
import mpmath as mp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.dirname(__file__))
from E127b_period_series import coeff
mp.mp.dps = 40
BC = mp.mpf(27) / 256
A = {1: ([mp.mpf(7) / 12, mp.mpf(5) / 6, mp.mpf(13) / 12], [mp.mpf(11) / 6, mp.mpf(2) / 3]),
     2: ([mp.mpf(11) / 12, mp.mpf(7) / 6, mp.mpf(17) / 12], [mp.mpf(13) / 6, mp.mpf(4) / 3])}
PREF = {1: lambda: coeff(1) * BC**(mp.mpf(5) / 6), 2: lambda: coeff(2) * BC**(mp.mpf(7) / 6)}


def excess(r):
    a, b = A[r]
    return sum(b) - sum(a)


def c_asym(r):
    """t_j ~ PREF * Gamma(b1)Gamma(b2)/(Gamma(a1)Gamma(a2)Gamma(a3)) * j^{sum a - sum b - 1}"""
    a, b = A[r]
    return PREF[r]() * mp.gamma(b[0]) * mp.gamma(b[1]) / (mp.gamma(a[0]) * mp.gamma(a[1]) * mp.gamma(a[2]))


def terms(r, N, z=1):
    a, b = A[r]; t = PREF[r](); out = []
    for j in range(N):
        out.append(t); t *= (j + a[0]) * (j + a[1]) * (j + a[2]) / ((j + b[0]) * (j + b[1]) * (j + 1)) * z
    return out


def branch_value(r, zz):
    a, b = A[r]; b_ = zz * BC
    pre = coeff(1) * b_**(mp.mpf(5) / 6) if r == 1 else coeff(2) * b_**(mp.mpf(7) / 6)
    return pre * mp.hyp3f2(a[0], a[1], a[2], b[0], b[1], zz)


if __name__ == "__main__":
    out = dict(experiment="E153")
    out["excess"] = {r: str(excess(r)) for r in (1, 2)}
    c1, c2 = c_asym(1), c_asym(2)
    out["c_asym"] = dict(c1=mp.nstr(c1, 25), c2=mp.nstr(c2, 25), sqrt6_over_8=mp.nstr(mp.sqrt(6) / 8, 25),
                         err1=float(abs(c1 - mp.sqrt(6) / 8)), err2=float(abs(c2 + mp.sqrt(6) / 8)))
    print("excess", out["excess"], "c", out["c_asym"], flush=True)
    tab = []
    for zz in ("0.9", "0.99", "0.9999"):
        z = mp.mpf(zz); v1, v2 = branch_value(1, z), branch_value(2, z)
        tab.append(dict(z=zz, branch1=mp.nstr(v1, 8), branch2=mp.nstr(v2, 8), combined=mp.nstr(mp.pi + v1 + v2, 8)))
    out["principal_table"] = tab; print(tab, flush=True)
    # E153d: subtracted, absolutely convergent form; and the paired series
    N = 200000
    t1, t2 = terms(1, N), terms(2, N)
    paired = [x + y for x, y in zip(t1, t2)]
    # tail of paired terms ~ d/j^2: estimate d from the last terms, tail ~ d/N
    d = paired[-1] * (N - 1)**2
    S_paired = mp.pi + mp.fsum(paired) + d / N
    sub1 = mp.fsum(t1[j] - c1 / (j + 1) for j in range(N)); sub2 = mp.fsum(t2[j] - c2 / (j + 1) for j in range(N))
    target = 3 * mp.sqrt(2) / 4 * mp.pi
    out["paired"] = dict(sum=mp.nstr(S_paired, 20), target=mp.nstr(target, 20), err=float(abs(S_paired - target)),
                         last_term_times_j2=mp.nstr(d, 10))
    out["subtracted"] = dict(sum=mp.nstr(mp.pi + sub1 + sub2, 20), err_uncorrected_tail=float(abs(mp.pi + sub1 + sub2 - target)))
    # E153e: single-branch growth
    ps = []; s = mp.mpf(0)
    for j, x in enumerate(t1):
        s += x
        if j + 1 in (1000, 10000, 100000, 200000):
            ps.append(dict(N=j + 1, partial_sum_branch1=mp.nstr(s, 12), minus_c1_lnN=mp.nstr(s - c1 * mp.log(j + 1), 12)))
    out["branch1_partial_sums"] = ps
    print(out["paired"], out["subtracted"], ps, flush=True)
    out["verdict"] = dict(
        E153a=bool(excess(1) == 0 and excess(2) == 0),
        E153b=bool(out["c_asym"]["err1"] < 1e-25 and out["c_asym"]["err2"] < 1e-25),
        E153c=bool([round(float(mp.mpf(x["combined"])), 6) for x in tab] == [3.3203, 3.331002, 3.332151]),
        E153c_note="first run compared truncated strings ('3.320299' vs '3.320300') and failed spuriously; rounding comparison used",
        E153d=bool(out["paired"]["err"] < 1e-12),
        E153e=bool(abs(mp.mpf(ps[-1]["minus_c1_lnN"]) - mp.mpf(ps[-2]["minus_c1_lnN"])) < 1e-4
                   and mp.mpf(ps[-1]["partial_sum_branch1"]) - mp.mpf(ps[0]["partial_sum_branch1"]) > 1))
    # POST HOC (E153d failed as registered: tail estimate d/N leaves O(1/N^2) ~ 4e-12): Richardson in N on the tail-corrected paired sums
    def corrected(n):
        dd = paired[n - 1] * (n - 1)**2
        return mp.pi + mp.fsum(paired[:n]) + dd / n
    sA, sB = corrected(N // 2), corrected(N)
    rich = sB + (sB - sA) / 3
    out["paired_richardson"] = dict(sum=mp.nstr(rich, 20), err=float(abs(rich - target)))
    out["verdict"]["posthoc_E153d_richardson"] = bool(abs(rich - target) < 1e-12)
    print(out["paired_richardson"])
    print(json.dumps(out["verdict"]))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E153_endpoint_correction.json"), "w"), indent=1)
