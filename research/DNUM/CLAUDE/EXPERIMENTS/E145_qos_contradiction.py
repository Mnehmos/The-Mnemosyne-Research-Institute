"""
CLAUDE-DNUM E145 — resolve the contradiction between CP26 E128b ("variant A: no mass inflation") and Cao et al. 2024
(EPJC, doi 10.1140/epjc/s10052-024-12832-4; eqs 3.19-3.24 vary M in both terms and still find mass inflation).
PRS13 / VO10 item 3.  The paper itself is NOT accessible from this session (network policy, 403); we use the principal's
summary of it provisionally and reproduce the mechanism independently.

Model: identical to E128b (ingoing generalised Vaidya f(r; m1(v)) plus a thin outgoing null shell r_s(v), Ori-type DTR).
E128b integrated  d ln|f2|/dv = (d_v f1)/f1   (*)  and STOPPED when f1 changed sign (inner apparent horizon overtook the shell).
That stop is a coordinate/formulation artefact, not a physical end of the evolution: (*) is singular where f1 = 0.

Exact regular reformulation (derived here).  Put q = f2/f1.  Along the shell df1/dv = d_v f1 + (d_r f1) f1/2, so (*) gives
     d ln q / dv = - (d_r f)(r_s(v), m1(v)) / 2                                                         (**)
which is regular through f1 = 0.  f2 = q f1 is then the metric function behind the shell, and q = exp(-1/2 int d_r f dv) is
exactly the inverse of the separation factor of neighbouring outgoing rays (link to E148).  Near r_-:  d_r f = -2 kappa_-,
so q ~ e^{kappa_- v} WHATEVER the sign of the horizon velocity.  Linearised tracking (principal's equation, both sides):
   region II  (f<0):  delta  = r - r_-  :  d delta/dv  = -kappa_- delta - rdot_-
   region III (f>0):  delta' = r_- - r  :  d delta'/dv = rdot_- - kappa_- delta'
A ray tracks at |delta| -> |rdot_-|/kappa_- on the side TOWARDS WHICH r_- moves; there f1 -> 2 rdot_-, and
f2 = q f1 ~ 2 rdot_- e^{kappa_- v}: mass inflation in every variant, with rate kappa_-, as long as rdot_- e^{kappa_- v} -> inf.

PRE-REGISTERED (written before running):
 H145a (formulation artefact) integrating (**) through the overtaking event, the variant-A shell continues on the
       static-core side (f1 > 0), tracks r_- and |f2| grows like e^{kappa_- v} (m2 diverges).  Rejected if |f2| stays
       bounded (< 1e3) to v0 + 40/kappa_-.
 H145b (CP26 numbers stand) before the overtaking event (**) reproduces E128b's f2 values (relative difference < 1e-8).
 H145c (side independence) a shell started on the static-core side (r_s < r_-) inflates in RN, A and B alike, and the
       late-time rate d ln|f2|/dv -> kappa_- within 2 %.
 H145d (principal's equation) for steady influx (p = 0) the numerically integrated delta(v) agrees with the linearised
       solution delta(v) = (delta0 + rdot/kappa) e^{-kappa (v-v0)} - rdot/kappa to O(delta^2) (relative 5 %).
Toy scale as E128b: kappa_-/kappa_+ ~ 10 (the conclusion concerns a sign and a rate, both scale-free).
Output: DATA/E145_qos_contradiction.json
"""
import json, os, sys
import mpmath as mp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
mp.mp.dps = 40


def model(kind, beta0=mp.mpf("0.02"), Q2=mp.mpf("0.5")):
    """f, d_r f, d_m f (analytic) for the three E128b exteriors"""
    if kind == "RN":
        return (lambda r, m: 1 - 2 * m / r + Q2 / r**2, lambda r, m: 2 * m / r**2 - 2 * Q2 / r**3, lambda r, m: -2 / r)
    if kind == "A":
        k = beta0
        return (lambda r, m: 1 - 2 * m / r + k * m**2 / r**4, lambda r, m: 2 * m / r**2 - 4 * k * m**2 / r**5,
                lambda r, m: -2 / r + 2 * k * m / r**4)
    if kind == "B":
        return (lambda r, m: 1 - 2 * m / r + beta0 / r**4, lambda r, m: 2 * m / r**2 - 4 * beta0 / r**5, lambda r, m: -2 / r)


def inner_root(f, m, kind, beta0=mp.mpf("0.02"), Q2=mp.mpf("0.5")):
    g = (beta0 * m / 2)**(mp.mpf(1) / 3) if kind == "A" else ((beta0 / 2)**(mp.mpf(1) / 3) if kind == "B" else m - mp.sqrt(m * m - Q2))
    return mp.findroot(lambda r: f(r, m), (g / 2, min(g * mp.mpf(1.5), mp.mpf("0.99"))), solver="anderson")


def run(kind, side, p=12, delta=mp.mpf("1e-4"), v0=mp.mpf(1), mu=mp.mpf("1e-3"), steps=6000, offset=mp.mpf("1e-2"), span=40):
    f, fr, fm = model(kind)
    m1 = (lambda v: 1 + delta * (v0 / (p - 1)) * (1 - (v / v0)**(1 - p))) if p != 0 else (lambda v: 1 + delta * (v - v0))
    m1p = (lambda v: delta * (v / v0)**(-p)) if p != 0 else (lambda v: delta)
    rm0 = inner_root(f, 1, kind); kap = abs(fr(rm0, 1)) / 2
    v_end = v0 + span / kap
    rm_end = inner_root(f, m1(v_end), kind)
    if side == "II":                     # E128b placement: outside r_- of both initial and final mass
        rs = max(rm0, rm_end) * (1 + offset)
    else:                                # static-core side: inside r_- of both initial and final mass
        rs = min(rm0, rm_end) * (1 - offset)
    f1 = f(rs, 1); f2 = f(rs, 1 - mu); lnq = mp.log(abs(f2 / f1)); sq = mp.sign(f2 / f1)
    h = (v_end - v0) / steps; v = v0; rows = []; overtake_v = None; s_prev = mp.sign(f1)
    rdot0 = -fm(rm0, 1) * m1p(v0) / fr(rm0, 1)              # horizon velocity at v0 (implicit function theorem)
    lin = dict(delta0=(rs - rm0) if side == "II" else (rm0 - rs), rdot=rdot0, kappa=kap)

    def deriv(v, rs, lnq):
        m = m1(v)
        return f(rs, m) / 2, -fr(rs, m) / 2
    for i in range(steps + 1):
        m = m1(v); f1 = f(rs, m); f2 = sq * mp.exp(lnq) * f1
        if s_prev != mp.sign(f1) and overtake_v is None:
            overtake_v = v
        s_prev = mp.sign(f1)
        if i % (steps // 40) == 0:
            rmv = inner_root(f, m, kind)
            rows.append(dict(v=float(v), kappa_minus_dv=float(kap * (v - v0)), r_s_minus_r_minus=mp.nstr(rs - rmv, 8),
                             f1=mp.nstr(f1, 8), q=mp.nstr(sq * mp.exp(lnq), 8), f2=mp.nstr(f2, 8), ln_abs_f2=float(mp.log(abs(f2))),
                             rdot_minus=mp.nstr(-fm(rmv, m) * m1p(v) / fr(rmv, m), 6)))
        if i == steps:
            break
        k1 = deriv(v, rs, lnq); k2 = deriv(v + h / 2, rs + h / 2 * k1[0], lnq + h / 2 * k1[1])
        k3 = deriv(v + h / 2, rs + h / 2 * k2[0], lnq + h / 2 * k2[1]); k4 = deriv(v + h, rs + h * k3[0], lnq + h * k3[1])
        rs += h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); lnq += h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]); v += h
    late = rows[-8:]
    rate = (late[-1]["ln_abs_f2"] - late[0]["ln_abs_f2"]) / (late[-1]["v"] - late[0]["v"])
    return dict(kind=kind, side=side, p=p, kappa_minus=float(kap), r_minus=float(rm0), d_m_f_at_r_minus=float(fm(rm0, 1)),
                horizon_moves="outward" if rdot0 > 0 else "inward", overtaken_at_v=None if overtake_v is None else float(overtake_v),
                final_side="III (f>0)" if rows[-1]["f1"][0] != "-" else "II (f<0)", final_abs_f2=float(abs(mp.mpf(rows[-1]["f2"]))),
                late_rate_over_kappa=float(rate / kap), linear=dict((k, float(x)) for k, x in lin.items()), rows=rows)


def e128b_cross_check(kind="A", p=12):
    """H145b: replay E128b's ln|f2| integration (*) up to the overtaking event and compare with q f1 from (**)"""
    path = os.path.join(ROOT, "DATA", "E128b_inner_horizon.json")
    old = [r for r in json.load(open(path))["runs"] if r["kind"] == kind and r["p"] == p][0]
    new = run(kind, "II", p=p)
    out = []
    for a in [x for x in old["rows"] if "event" not in x]:
        b = min(new["rows"], key=lambda y: abs(y["v"] - a["v"]))
        if abs(b["v"] - a["v"]) < 1e-9 * max(1, a["v"]):
            out.append(dict(v=a["v"], f2_E128b=a["f2"], f2_E145=b["f2"], rel=float(abs(mp.mpf(a["f2"]) / mp.mpf(b["f2"]) - 1))))
    return out


def principal_linear(kind="A", side="II", delta0=mp.mpf("1e-3"), deltaflux=mp.mpf("1e-4")):
    """H145d: steady influx; integrate the exact ray equation for delta(v) and compare with the linearised solution"""
    f, fr, fm = model(kind)
    v0 = mp.mpf(1); m1 = lambda v: 1 + deltaflux * (v - v0)
    rm0 = inner_root(f, 1, kind); kap = abs(fr(rm0, 1)) / 2; rdot = -fm(rm0, 1) * deltaflux / fr(rm0, 1)
    sgn = 1 if side == "II" else -1
    rs = rm0 + sgn * delta0; v = v0; h = mp.mpf("0.01") / kap; rows = []
    for i in range(1201):
        if i % 100 == 0:
            rmv = inner_root(f, m1(v), kind); d_num = sgn * (rs - rmv); t = kap * (v - v0)
            if side == "II":
                d_lin = (delta0 + rdot / kap) * mp.e**(-t) - rdot / kap
            else:
                d_lin = (delta0 - rdot / kap) * mp.e**(-t) + rdot / kap
            rows.append(dict(kappa_dv=float(t), delta_numeric=float(d_num), delta_linear=float(d_lin),
                             rel=float(abs(d_num - d_lin) / max(abs(d_lin), abs(d_num), mp.mpf("1e-30")))))
        g = lambda v, r: f(r, m1(v)) / 2
        k1 = g(v, rs); k2 = g(v + h / 2, rs + h / 2 * k1); k3 = g(v + h / 2, rs + h / 2 * k2); k4 = g(v + h, rs + h * k3)
        rs += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); v += h
    t_cross = mp.log((delta0 + rdot / kap) / (rdot / kap)) if (side == "II" and rdot > 0) else None
    return dict(kind=kind, side=side, rdot_over_kappa=float(rdot / kap), delta0=float(delta0),
                predicted_crossing_kappa_dv=None if t_cross is None else float(t_cross), rows=rows)


def principal_example():
    """principal's widget: dimensionless velocity 0.12 (rdot/kappa in units of delta0) -> crossing at kappa t = 2.234?"""
    u = mp.mpf("0.12")                      # rdot/(kappa delta0)
    return dict(u=0.12, crossing_kappa_t=float(mp.log((1 + u) / u)))


if __name__ == "__main__":
    out = dict(experiment="E145", note="Cao et al. 2024 not accessible (network 403); principal's summary used provisionally.")
    res = []
    for kind in ("RN", "A", "B"):
        for side in ("II", "III"):
            for p in (12, 0):
                r = run(kind, side, p=p); res.append(r)
                print(kind, side, p, r["horizon_moves"], "overtaken", r["overtaken_at_v"], "final", r["final_side"],
                      "|f2| %.3e" % r["final_abs_f2"], "rate/kappa %.4f" % r["late_rate_over_kappa"], flush=True)
    out["runs"] = res
    out["E128b_cross_check"] = e128b_cross_check()
    out["principal_linear"] = [principal_linear(k, s) for k in ("A", "B") for s in ("II", "III")]
    out["principal_example"] = principal_example()
    A = [r for r in res if r["kind"] == "A"]
    out["verdict"] = dict(
        H145a=bool(all(r["final_abs_f2"] > 1e3 for r in A)),
        H145a_A_regionII_overtaken=bool(all(r["overtaken_at_v"] is not None for r in A if r["side"] == "II")),
        H145b=bool(len(out["E128b_cross_check"]) > 3 and max(x["rel"] for x in out["E128b_cross_check"]) < 1e-8),
        H145c=bool(all(r["final_abs_f2"] > 1e3 and abs(r["late_rate_over_kappa"] - 1) < 0.02 for r in res if r["side"] == "III")),
        all_runs_inflate=bool(all(r["final_abs_f2"] > 1e3 for r in res)),
        H145d=bool(all(all(x["rel"] < 0.05 for x in pl["rows"] if x["kappa_dv"] < (pl["predicted_crossing_kappa_dv"] or 1e9) - 0.3)
                       for pl in out["principal_linear"])))
    # POST-HOC (added after the first run; labelled as such):
    # (i) E128b stored f2 to 6 significant digits (mp.nstr(.,6)), so the registered 1e-8 tolerance of H145b was unattainable;
    #     agreement at the storage precision (< 5e-6) is recorded separately; H145b as registered FAILED.
    # (ii) H145c's 2 % rate criterion failed for the p = 12 tail: with rdot_- ∝ v^-p the predicted rate of ln|f2| is
    #      kappa_- + d ln|rdot_-|/dv = kappa_- - p/v; its average over the late window is compared below (tolerance 2 %).
    import math
    post = []
    for r in res:
        late = r["rows"][-8:]; v0_, v1_ = late[0]["v"], late[-1]["v"]; k = r["kappa_minus"]
        pred = (k - (r["p"] * math.log(v1_ / v0_) / (v1_ - v0_) if r["p"] else 0)) / k
        post.append(dict(kind=r["kind"], side=r["side"], p=r["p"], rate_over_kappa=r["late_rate_over_kappa"], predicted=pred,
                         rel=abs(r["late_rate_over_kappa"] / pred - 1)))
    out["posthoc_rate_check"] = post
    out["verdict"]["posthoc_E128b_agreement_at_storage_precision"] = bool(max(x["rel"] for x in out["E128b_cross_check"]) < 5e-6)
    out["verdict"]["posthoc_rate_matches_kappa_minus_p_over_v"] = bool(all(x["rel"] < 0.02 for x in post))
    print(json.dumps(out["verdict"], indent=1)); print(out["principal_example"])
    print([(x["kind"], x["side"], x["p"], round(x["rel"], 4)) for x in post])
    for pl in out["principal_linear"]:
        print(pl["kind"], pl["side"], pl["rdot_over_kappa"], pl["predicted_crossing_kappa_dv"], [round(x["rel"], 4) for x in pl["rows"]])
    print([round(x["rel"], 12) for x in out["E128b_cross_check"]])
    json.dump(out, open(os.path.join(ROOT, "DATA", "E145_qos_contradiction.json"), "w"), indent=1, default=str)
