"""
CLAUDE-DNUM E199 — vacuum transitions with more statistics, inequivalent vacua and self-consistent expansion (VO15 E199).

Builds on E188 (same field, units and kink counter; imported). Scope and honesty labels:
 * Field: classical real scalar s, V = -mu^2 s^2/2 + lam s^4/4 (+ asymmetric terms in part C), density coupling n s^2/(2 Mc2).
 * 'Gravity' here = (i) a self-consistent homogeneous FLRW expansion a(t) driven by dust + the mean field energy (part D),
   with planar-symmetric field configurations (fields depend on one comoving coordinate); (ii) thin-wall junction
   classification of bubbles of inequivalent vacua (part E, analytic, E185 formulas). No inhomogeneous metric
   perturbations, no 3+1 numerical relativity, no tunnelling. Literature (Kibble 1976, Zurek 1985, Kibble–Volovik 1997,
   Dziarmaga–Rams 2010 (abstract-level search snippet: defects strongly reduced when the critical front moves slower than a
   threshold velocity set by xi_hat/tau_hat), Vilenkin 1983 / Ipser–Sikivie 1984, Blau–Guendelman–Guth 1987): NOT read.
PRE-REGISTERED (before running):
 E199a  homogeneous quench, 5 seeds, L = 2000, tau_Q in {4, 8, 16, 32, 64, 128}: kink number decreases monotonically in
        the mean; the exponent fitted on the PRE-REGISTERED interval tau_Q in [16, 128] lies in [0.20, 0.45] (mean-field
        1/3 underdamped, 1/4 overdamped).
 E199b  resolution: dx = 0.05 vs 0.1 at tau_Q = 16 (3 seeds each): mean kink counts agree within 20 %.
 E199c  critical front speed: relativistic mean-field KZ (z = 1) predicts v_c = xi_hat/tau_hat ~ c independent of tau_Q.
        For tau_Q in {8, 32} (L = 1000, 2 seeds): kinks at V = 0.5 <= 5 % of the homogeneous count at that tau_Q, and at
        V = 2 >= 20 %.
 E199d  inequivalent vacua (degenerate energies, different masses: V = lam/4 (s^2 - v^2)^2 (1 + eta tanh(s/v)), eta = 0.3,
        masses m_±^2 = 2 lam v^2 (1 ± eta tanh 1)): report the fraction of space in each vacuum after settling (no prediction of the
        sign); with an energy bias eps s (eps = 2e-3) the lower-energy vacuum's fraction INCREASES between t_settle and
        t_settle + 400 in every seed (pressure-driven walls).
 E199e  self-consistent expansion: dust n ∝ a^-3 plus mean field energy drive H(t); the transition happens when n drops
        through n_t; the effective quench time is tau_eff = 1/(3 H(t_c)). Prediction: comoving kink counts agree with the
        prescribed-density homogeneous results at tau_Q = tau_eff within a factor 2 (interpolated in log tau).
 E199f  junction classification (analytic): for an interior vacuum energy V_in, exterior V_out and wall tension sigma, the
        bubble can be a separate region (beta_o < 0 at large R, E185) only if H_out^2 < H_in^2 + kappa^2 with
        kappa = 4 pi G sigma; a true-vacuum bubble (V_in < V_out) with sigma below the critical value
        sigma_c with kappa_c^2 = H_out^2 - H_in^2 is an ordinary bubble expanding into the parent.
Output: DATA/E199_gravitating_vacuum_transitions.json
"""
import json, os, math, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from E188_vacuum_transitions import lap, count_kinks, MU, LAM, MC2, NT, VEV

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
rng = np.random.default_rng(199)


def run(tau_Q=8.0, V=None, Lx=2000.0, dx=0.1, cfl=0.25, t_settle=60.0, cap=4.0, eta=0.0, eps=0.0, t_extra=0.0, frac_times=()):
    x = np.arange(-Lx / 2, Lx / 2 + dx / 2, dx); dt = cfl * dx
    t0 = 20.0
    tc = np.full_like(x, t0) if V is None else t0 + np.abs(x) / V
    tend = tc.max() + 4 * tau_Q + t_settle + t_extra
    nf = lambda t: NT * np.exp(np.clip(-(t - tc) / tau_Q, -30, cap))
    s = 1e-6 * rng.normal(size=x.size); v = 1e-6 * rng.normal(size=x.size)
    # dV/ds for V = lam/4 (s^2 - v^2)^2 (1 + eta s/v) + eps s ; with eta = eps = 0 this is E188's -mu^2 s + lam s^3 (+ const)
    def dV(s):
        base = LAM * s * (s * s - VEV**2)
        if eta:                         # bounded asymmetric factor (1 + eta tanh(s/v)): degenerate minima at ±v
            th = np.tanh(s / VEV)
            base = base * (1 + eta * th) + (LAM / 4) * (s * s - VEV**2)**2 * eta * (1 - th * th) / VEV
        return base + eps
    acc = lambda s, t: lap(s, dx) - dV(s) - nf(t) * s / MC2
    t = 0.0; a = acc(s, t); fr = []
    marks = sorted(frac_times)
    while t < tend:
        v += 0.5 * dt * a; s += dt * v; t += dt; a = acc(s, t); v += 0.5 * dt * a
        while marks and t >= tc.max() + 4 * tau_Q + marks[0]:
            fr.append(float(np.mean(s > 0))); marks.pop(0)
    return count_kinks(s, dx), fr


def run_frw(Hc, Lx=2000.0, dx=0.1, cfl=0.25, G8=1e-5, t_settle=60.0, cap=4.0):
    """Planar field in flat FLRW; comoving x. n = n_i (a_i/a)^3, dust energy rho_d = n * m_d with m_d chosen so that
    H = Hc when n = n_t (ignoring the field). H^2 = rho_d * k + G8 * <rho_s>,  G8 = 8 pi G/3 in field units."""
    x = np.arange(-Lx / 2, Lx / 2 + dx / 2, dx)
    a = 1.0; n0 = NT * math.exp(cap)
    kd = Hc**2 / NT                               # H^2 contribution per unit n
    s = 1e-6 * rng.normal(size=x.size); v = 1e-6 * rng.normal(size=x.size)
    Vsh = MU**4 / (4 * LAM)                       # vacuum energy shift: broken vacuum has V = 0
    def rho_s(s, v, a):
        sx = np.gradient(s, dx) / a
        return float(np.mean(0.5 * v * v + 0.5 * sx * sx - 0.5 * MU**2 * s * s + 0.25 * LAM * s**4 + Vsh))
    t = 0.0; tcross = None; Hcross = None; Hmax_rel = 0.0; t_after = None
    while True:
        n = n0 / a**3
        H = math.sqrt(max(kd * n + G8 * rho_s(s, v, a), 0.0))
        Hmax_rel = max(Hmax_rel, G8 * rho_s(s, v, a) / max(kd * n, 1e-300))
        dt = cfl * dx * a
        if tcross is None and n <= NT:
            tcross, Hcross = t, H; t_after = t + 4 / (3 * H) + t_settle
        if t_after is not None and t >= t_after:
            break
        acc = (lap(s, dx) / a**2 - 3 * H * v - (-MU**2 * s + LAM * s**3) - n * s / MC2)
        v += dt * acc; s += dt * v; a *= math.exp(H * dt); t += dt       # semi-implicit Euler (symplectic for H = 0)
    return dict(Hc=Hc, H_at_crossing=Hcross, tau_eff=1 / (3 * Hcross), kinks=count_kinks(s, dx), a_final=a,
                max_field_to_dust_energy=Hmax_rel)


def junction(Hout, Hin, kap):
    """E185: asymptotic beta_o sign at large R is sign(Hout^2 - Hin^2 - kap^2)."""
    return dict(H_out=Hout, H_in=Hin, kappa=kap, separate_region_possible=bool(Hout**2 < Hin**2 + kap**2),
                kind="ordinary bubble expanding into parent" if Hout**2 > Hin**2 + kap**2 else "obstructed: beta_o < 0 at large R")


if __name__ == "__main__":
    out = dict(experiment="E199"); T0 = time.time()
    A = []
    for tq in (4, 8, 16, 32, 64, 128):
        ks = [run(tq)[0] for _ in range(5)]
        A.append(dict(tau_Q=tq, kinks=ks, mean=float(np.mean(ks)), sem=float(np.std(ks, ddof=1) / math.sqrt(5))))
        print("A", A[-1], round(time.time() - T0), flush=True)
    out["A"] = A
    sel = [r for r in A if 16 <= r["tau_Q"] <= 128]
    out["A_fit_exponent_16_128"] = float(-np.polyfit(np.log([r["tau_Q"] for r in sel]), np.log([r["mean"] for r in sel]), 1)[0])
    out["A_fit_exponent_all"] = float(-np.polyfit(np.log([r["tau_Q"] for r in A]), np.log([r["mean"] for r in A]), 1)[0])
    Bres = dict(dx01=[run(16)[0] for _ in range(3)], dx005=[run(16, dx=0.05)[0] for _ in range(3)])
    out["B_resolution"] = Bres; print("B", Bres, round(time.time() - T0), flush=True)
    Cr = []
    for tq in (8, 32):
        hom = [run(tq, Lx=1000.0)[0] for _ in range(2)]
        row = dict(tau_Q=tq, homogeneous=hom, by_V={})
        for V in (0.5, 0.8, 1.25, 2.0, 4.0):
            row["by_V"][str(V)] = [run(tq, V=V, Lx=1000.0)[0] for _ in range(2)]
        Cr.append(row); print("C", row, round(time.time() - T0), flush=True)
    out["C_critical_speed"] = Cr
    D = dict(eta03=[run(8, eta=0.3, frac_times=(0.0, 400.0), t_extra=400.0) for _ in range(3)],
             bias=[run(8, eps=2e-3, frac_times=(0.0, 400.0), t_extra=400.0) for _ in range(3)])
    out["D_inequivalent"] = D; print("D", D, round(time.time() - T0), flush=True)
    E = [run_frw(Hc) for Hc in (1 / 12, 1 / 24, 1 / 48) for _ in range(2)]
    out["E_frw"] = E; print("E", E, round(time.time() - T0), flush=True)
    # interpolate prescribed-density means at tau_eff
    lt = np.log([r["tau_Q"] for r in A]); lm = np.log([r["mean"] for r in A])
    for e in E:
        e["prescribed_mean_at_tau_eff"] = float(np.exp(np.interp(math.log(e["tau_eff"]), lt, lm)))
        e["ratio"] = e["kinks"] / e["prescribed_mean_at_tau_eff"] if e["prescribed_mean_at_tau_eff"] > 0 else None
    G = 1.0
    out["F_junction"] = [junction(1.0, 0.5, 0.5), junction(1.0, 0.5, 1.0), junction(0.5, 1.0, 0.2), junction(1.0, 0.0, 0.5)]
    m = [r["mean"] for r in A]
    hom = {r["tau_Q"]: float(np.mean(r["homogeneous"])) for r in Cr}
    v = dict(
        E199a=bool(all(m[i] >= m[i + 1] for i in range(len(m) - 1)) and 0.20 <= out["A_fit_exponent_16_128"] <= 0.45),
        E199b=bool(abs(np.mean(Bres["dx005"]) / np.mean(Bres["dx01"]) - 1) <= 0.2),
        E199c=bool(all(np.mean(r["by_V"]["0.5"]) <= 0.05 * hom[r["tau_Q"]] and np.mean(r["by_V"]["2.0"]) >= 0.2 * hom[r["tau_Q"]] for r in Cr)),
        E199d_bias=bool(all(fr[1] < fr[0] for _, fr in D["bias"])),     # eps > 0 lowers V at s < 0: s<0 fraction grows
        E199e=bool(all(e["ratio"] is not None and 0.5 <= e["ratio"] <= 2.0 for e in E)),
        E199f=bool(out["F_junction"][0]["separate_region_possible"] is False and out["F_junction"][1]["separate_region_possible"] is True))
    out["verdict"] = v; out["runtime_s"] = time.time() - T0
    print(json.dumps(v))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E199_gravitating_vacuum_transitions.json"), "w"), indent=1, default=float)
