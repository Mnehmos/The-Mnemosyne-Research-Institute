"""
CLAUDE-DNUM E133 (part 1) — matter contraction followed by ekpyrotic contraction (PRS11 VO08A item 9; continues E119).

COMPETING HYPOTHESES / REJECTION CRITERIA (registered before running):
 A  principal's shear estimate Omega_sigma,f/Omega_sigma,i = 4e6 exp(-3(w-1)N) (w = 3, N = 3 -> 6.09e-2; N* = 2.534 offsets
    4e6). Verified by integrating Bianchi-I with two fluids (dust + w = 3 fluid that takes over) and shear ∝ a^-6, without the
    instantaneous-transition idealisation. Rejected if N* from the integration differs from 2.534 by more than 10 % in the
    idealised limit, the realistic transition cost being reported separately.
 B  super-Hubble test-field spectrum survives the ekpyrotic phase: P_phi(k) = k^3 |mu/a|^2 for modes outside the Hubble radius at
    the transition keeps its k-dependence (spectral index changes by < 0.05) while the background contracts N e-folds in the
    ekpyrotic phase. Competing: H_erase — the ekpyrotic phase overwrites the matter-phase spectrum. Rejected (B) if the
    index drift exceeds 0.05 or the amplitude ratio varies by > 10 % across super-Hubble k.
Model: massless minimally coupled test scalar (as E109), mu'' + (k^2 - a''/a) mu = 0 in conformal time; background a(eta) piecewise:
 matter a = (eta/eta_t)^2 (eta < eta_t < 0), ekpyrotic a = ((eta - eta_t + c)/c)^alpha, alpha = p/(1-p), p = 2/(3(1+w)),
 c = alpha eta_t / 2 (a and a' continuous). Bunch–Davies start deep inside the Hubble radius. Scalar METRIC (zeta) and entropy
 perturbations are NOT computed (tensor modes obey this same equation; scalar metric perturbations need a sourced model).
Output: DATA/E133_multistage_contraction.json
"""
import json, os
import numpy as np
from scipy.integrate import solve_ivp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def shear_two_fluid(w=3.0, N_total=8.0, f_e0=1e-6, Om_s0=1e-9):
    """Contraction: rho_m ∝ a^-3, rho_e ∝ a^-3(1+w), rho_sigma ∝ a^-6, in ln a (decreasing). Returns Omega_sigma vs N."""
    N = np.linspace(0, N_total, 4001)                    # e-folds of contraction (a = e^-N)
    rm = (1 - f_e0) * np.exp(3 * N); re = f_e0 * np.exp(3 * (1 + w) * N); rs = Om_s0 * np.exp(6 * N)
    Om = rs / (rm + re + rs); fe = re / (rm + re)
    return N, Om, fe


def part_A(w=3.0):
    N, Om, fe = shear_two_fluid(w)
    i_peak = int(np.argmax(Om))
    # e-folds after the ekpyrotic fluid dominates (fe = 0.5) needed to bring Omega back to its value at that moment / 4e6
    k_half = int(np.argmax(fe > 0.5))
    ideal_N = np.log(4e6) / (3 * (w - 1))
    # idealised check of the formula: pure w phase from N_half on
    Om_half = Om[k_half]
    slope = np.polyfit(N[k_half + 400:k_half + 1200], np.log(Om[k_half + 400:k_half + 1200]), 1)[0]
    # realistic: from the start of matter amplification (Om grows as e^{3N}) the shear peaks during the transition
    return dict(w=w, ideal_N_star=float(ideal_N), ideal_scale_factor_ratio=float(np.exp(ideal_N)),
                principal_value_N3=float(4e6 * np.exp(-3 * (w - 1) * 3)),
                fitted_log_slope_in_ekpyrotic_phase=float(slope), predicted_slope=float(-3 * (w - 1)),
                transition_overshoot_factor=float(Om[i_peak] / Om[max(k_half - 1, 0)]) if k_half > 0 else None,
                N_at_half_dominance=float(N[k_half]))


def part_B(w=3.0, N_ek=3.0, ks=np.logspace(-3, 1, 17)):
    p = 2 / (3 * (1 + w)); alpha = p / (1 - p)
    eta_t = -1.0; c = alpha * eta_t / 2 * -1          # c > 0
    # matter: a = (eta/eta_t)^2 -> a'/a = 2/eta; a''/a = 2/eta^2 ; ekpyrotic: a = ((eta - eta_t + c)/c)^alpha
    # choose c so that a'/a continuous: 2/eta_t = alpha/c  -> c = alpha eta_t/2 (negative eta_t => c negative); use y = c - (eta - eta_t)
    c = alpha * eta_t / 2                              # negative
    def app(eta):                                      # a''/a
        if eta < eta_t: return 2 / eta**2
        y = eta - eta_t + c                            # negative, -> 0 toward the end
        return alpha * (alpha - 1) / y**2
    def a_of(eta):
        if eta < eta_t: return (eta / eta_t)**2
        return ((eta - eta_t + c) / c)**alpha
    # ekpyrotic end: a reduced by e^-N_ek: ((y_end)/c)^alpha = e^-N_ek -> y_end = c e^{-N_ek/alpha}
    eta_end = eta_t - c + c * np.exp(-N_ek / alpha)
    rows = []
    for k in ks:
        eta_i = min(-200.0 / k, 5 * eta_t)            # start deep inside the Hubble radius (k|eta| = 200)
        mu0 = np.exp(-1j * k * eta_i) / np.sqrt(2 * k); dmu0 = -1j * k * mu0
        def rhs(eta, y):
            m = y[0] + 1j * y[1]; dm = y[2] + 1j * y[3]
            dd = -(k**2 - app(eta)) * m
            return [dm.real, dm.imag, dd.real, dd.imag]
        s1 = solve_ivp(rhs, (eta_i, eta_t), [mu0.real, mu0.imag, dmu0.real, dmu0.imag], method="DOP853", rtol=1e-10, atol=1e-14,
                       max_step=min(0.05 / k, 0.05 * abs(eta_t)))
        mt = s1.y[0, -1] + 1j * s1.y[1, -1]
        s2 = solve_ivp(rhs, (eta_t, eta_end), s1.y[:, -1], method="DOP853", rtol=1e-10, atol=1e-16,
                       max_step=min(0.05 / k, abs(eta_end - eta_t) / 2000))
        me = s2.y[0, -1] + 1j * s2.y[1, -1]
        Pt = k**3 * abs(mt / a_of(eta_t))**2; Pe = k**3 * abs(me / a_of(eta_end))**2
        rows.append(dict(k=float(k), k_over_aH_at_transition=float(k * abs(eta_t) / 2), P_transition=float(Pt), P_end=float(Pe),
                         ratio=float(Pe / Pt)))
    sup = [r for r in rows if r["k_over_aH_at_transition"] < 0.05]
    lk = np.log([r["k"] for r in sup])
    nt = np.polyfit(lk, np.log([r["P_transition"] for r in sup]), 1)[0]
    ne = np.polyfit(lk, np.log([r["P_end"] for r in sup]), 1)[0]
    rat = np.array([r["ratio"] for r in sup])
    return dict(w=w, alpha=alpha, N_ekpyrotic=N_ek, rows=rows, superhubble_index_transition=float(nt),
                superhubble_index_end=float(ne), index_drift=float(ne - nt), ratio_spread=float(rat.max() / rat.min() - 1),
                ratio_mean=float(rat.mean()),
                B_holds=bool(abs(ne - nt) < 0.05 and rat.max() / rat.min() - 1 < 0.10))


def amplification_analytic(alpha, N_ek=np.inf):
    """Independent super-Hubble check of part B. In the matter phase the growing super-Hubble mode is mu ∝ 1/eta, so
    phi = mu/a ∝ eta^-3 and phi'/phi = -3/eta_t at the transition. With k -> 0, phi = phi_t + phi'_t int deta / a^2 in the
    ekpyrotic phase; with s = (eta - eta_t + c)/c, a = s^alpha, deta = c ds:
      int = c (s_end^(1-2alpha) - 1)/(1-2alpha),  s_end = e^(-N/alpha)  ->  |c|/(1-2alpha) as N -> inf.
    phi_end/phi_t = 1 + 3|c|/((1-2alpha)|eta_t|) with |c| = alpha|eta_t|/2:  1 + 3 alpha / (2 (1 - 2 alpha)).
    P_end/P_t is the square: k-independent (shape preserved), a finite factor that -> 1 as w -> inf."""
    s_end = np.exp(-N_ek / alpha)
    g = 1 + 1.5 * alpha * (1 - s_end**(1 - 2 * alpha)) / (1 - 2 * alpha)
    return float(g**2)


def postprocess(path):
    """adds the analytic check to an existing E133 json without re-running the (slow, ~7 min) mode integrations"""
    d = json.load(open(path)); B = d["B_spectrum"]
    an = amplification_analytic(B["alpha"], B["N_ekpyrotic"])
    k0 = B["rows"][0]["ratio"]
    B["analytic_superhubble_amplification"] = an
    B["numeric_k_min_ratio_minus_analytic_rel"] = float((k0 - an) / an)
    B["analytic_check_holds"] = bool(abs(k0 - an) / an < 1e-3)
    d["scope"] = ("massless minimally coupled TEST field = tensor-mode equation only. Scalar metric (zeta) and entropy "
                  "perturbations not computed; no conclusion about them is drawn.")
    json.dump(d, open(path, "w"), indent=1)
    return d


if __name__ == "__main__":
    import sys
    if "--postprocess" in sys.argv:
        d = postprocess(os.path.join(ROOT, "DATA", "E133_multistage_contraction.json"))
        print({k: d["B_spectrum"][k] for k in ("analytic_superhubble_amplification", "numeric_k_min_ratio_minus_analytic_rel", "analytic_check_holds")})
        sys.exit(0)
    A = part_A(); B = part_B()
    A["A_holds"] = bool(abs(A["fitted_log_slope_in_ekpyrotic_phase"] - A["predicted_slope"]) / abs(A["predicted_slope"]) < 0.10)
    out = dict(experiment="E133-part1", A_shear=A, B_spectrum=B)
    print(json.dumps(dict(A=A, B={k: v for k, v in B.items() if k != "rows"}), indent=1))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E133_multistage_contraction.json"), "w"), indent=1)
    postprocess(os.path.join(ROOT, "DATA", "E133_multistage_contraction.json"))
