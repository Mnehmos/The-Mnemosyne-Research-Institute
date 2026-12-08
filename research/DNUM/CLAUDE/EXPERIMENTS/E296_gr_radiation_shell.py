"""
CLAUDE-DNUM E296 — self-consistent general-relativistic radiation-supported shell (CP40; registered in
CLAUDE/VALIDATION/CP40_preregistration.md, commit fc7c8f1, before this run).
Units G = c = 1, radiation constant a_r = 1: ρ = T⁴, p = ρ/3, s = (4/3)T³. Interior: TOV with optional vacuum energy ρ_v.
Shell: static Israel junction to Schwarzschild (Λ_out = 0):
    σ_s = [√(1 − 2m/R) − √f]/(4πR),   𝒫 = ([K^τ_τ] + [K^θ_θ])/(8π),
    K^τ_τ(−) = Φ'√(1 − 2m/R), K^τ_τ(+) = f'/(2√f) = M/(R²√f), K^θ_θ = √(1−2m/R)/R (−), √f/R (+).
Shell classes: membrane / scalar thin wall (σ_s = σ, 𝒫 = −σ); engineered material (σ_s = μ, 𝒫 = −τ, τ/μ ≤ 1e-9).
Tests E296a–i as registered. Output: DATA/E296_gr_radiation_shell.json
"""
import json, os, math, sys, time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
R0 = 1e-6; PI = math.pi


def rhs(r, y, rv):
    m, pr, Phi, S = y
    rho = 3 * pr + rv; p = pr - rv
    dPhi = (m + 4 * PI * r**3 * p) / (r * (r - 2 * m))
    T = (3 * max(pr, 0.0))**0.25
    return [4 * PI * r * r * rho, -4 * pr * dPhi, dPhi, (4.0 / 3.0) * T**3 * 4 * PI * r * r / math.sqrt(1 - 2 * m / r)]


def interior(rhoc, rmax, rv=0.0, dense=True, rtol=1e-12):
    pc = rhoc / 3.0; rho0 = rhoc + rv; T0 = rhoc**0.25
    y0 = [4 * PI / 3 * rho0 * R0**3, pc, 0.0, (4.0 / 3.0) * T0**3 * 4 * PI / 3 * R0**3]
    return solve_ivp(rhs, (R0, rmax), y0, method="DOP853", rtol=rtol, atol=1e-300, dense_output=dense, args=(rv,))


def state(sol, R, rv=0.0):
    m, pr, Phi, S = sol.sol(R) if hasattr(sol, "sol") and sol.sol is not None else sol.y[:, -1]
    p = pr - rv; dPhi = (m + 4 * PI * R**3 * p) / (R * (R - 2 * m))
    return dict(m=m, pr=pr, Phi=Phi, S=S, dPhi=dPhi)


def junction(st, R, sig_s):
    """given interior state and surface energy density, return exterior M, √f and surface pressure 𝒫 (None if no exterior)"""
    gm = math.sqrt(1 - 2 * st["m"] / R); sf = gm - 4 * PI * R * sig_s
    if sf <= 0: return None
    f = sf * sf; M = R * (1 - f) / 2
    Ktt_p = M / (R * R * sf); Ktt_m = st["dPhi"] * gm; Kth_p = sf / R; Kth_m = gm / R
    P = ((Ktt_p - Ktt_m) + (Kth_p - Kth_m)) / (8 * PI)
    return dict(M=M, sf=sf, f=f, P=P)


def F_membrane(sol, R, sig, rv=0.0):
    j = junction(state(sol, R, rv), R, sig)
    return None if j is None else j["P"] + sig


def roots_membrane(sol, sig, Rmax, rv=0.0, n=4000):
    Rs = np.geomspace(1e-4, Rmax, n); vals = []
    for R in Rs:
        v = F_membrane(sol, R, sig, rv); vals.append(np.nan if v is None else v)
    vals = np.array(vals); out = []
    for i in range(n - 1):
        if np.isfinite(vals[i]) and np.isfinite(vals[i + 1]) and vals[i] * vals[i + 1] < 0:
            out.append(brentq(lambda R: F_membrane(sol, R, sig, rv), Rs[i], Rs[i + 1], xtol=1e-15, rtol=1e-15, maxiter=200))
    return out


# ---------- method 2: M(R; S) at fixed entropy, interior hydrostatic at each R ----------
def M_of_R_fixedS(R, S0, sig, rv=0.0, guess=1.0):
    def S_of(rhoc):
        so = interior(rhoc, R, rv, dense=False); return so.y[3, -1]
    lo, hi = guess / 4, guess * 4
    while S_of(lo) > S0: lo /= 4
    while S_of(hi) < S0: hi *= 4
    rhoc = brentq(lambda q: S_of(q) - S0, lo, hi, xtol=1e-16, rtol=1e-15, maxiter=200)
    so = interior(rhoc, R, rv, dense=False); m, pr, Phi, S = so.y[:, -1]
    p = pr - rv; st = dict(m=m, pr=pr, Phi=Phi, S=S, dPhi=(m + 4 * PI * R**3 * p) / (R * (R - 2 * m)))
    j = junction(st, R, sig)
    return (None if j is None else j["M"]), rhoc


def M_scaled(R, S0, sig, base, x0):
    """method 2 for ρ_v = 0 using the exact homology of the radiation TOV: S(ρ_c, R) = (R/x)^{3/2} S_1(x), m = (R/x) m_1(x),
    x = R√ρ_c, from the ρ_c = 1 solution. Uses only the σ-junction (energy constraint), never the pressure junction."""
    g = lambda x: 1.5 * math.log(R / x) + math.log(base.sol(x)[3]) - math.log(S0)
    xs = np.geomspace(x0 / 3, min(x0 * 3, 59.0), 241); gv = np.array([g(q) for q in xs])
    ks = [i for i in range(len(xs) - 1) if gv[i] * gv[i + 1] <= 0]
    if not ks: raise ValueError("no entropy root near the equilibrium branch")
    i = min(ks, key=lambda i: abs(math.log(xs[i] / x0)))
    x = brentq(g, xs[i], xs[i + 1], xtol=1e-15, rtol=1e-15, maxiter=200)
    m1, pr1, Phi1, S1 = base.sol(x); lam = R / x
    st = dict(m=lam * m1, pr=pr1 / lam**2, Phi=Phi1, S=S0, dPhi=0.0)
    j = junction(st, R, sig)
    return j["M"]


def d_dR(fun, R, h):
    """Richardson-extrapolated central first and second derivatives"""
    def c1(h): return (fun(R + h) - fun(R - h)) / (2 * h)
    def c2(h): return (fun(R + h) - 2 * fun(R) + fun(R - h)) / (h * h)
    return (4 * c1(h / 2) - c1(h)) / 3, (4 * c2(h / 2) - c2(h)) / 3


def mp_check(sig, R1):
    import mpmath as mp
    mp.mp.dps = 30
    r0 = mp.mpf("1e-6")
    def f(r, y):
        m, pr, Phi = y; p = pr; dP = (m + 4 * mp.pi * r**3 * p) / (r * (r - 2 * m))
        return [4 * mp.pi * r * r * 3 * pr, -4 * pr * dP, dP]
    sol = mp.odefun(f, r0, [4 * mp.pi / 3 * r0**3, mp.mpf(1) / 3, mp.mpf(0)], tol=mp.mpf(10)**-25, degree=20)
    def F(R):
        m, pr, Phi = sol(R); gm = mp.sqrt(1 - 2 * m / R); sf = gm - 4 * mp.pi * R * sig
        M = R * (1 - sf * sf) / 2; dP = (m + 4 * mp.pi * R**3 * pr) / (R * (R - 2 * m))
        P = ((M / (R * R * sf) - dP * gm) + (sf / R - gm / R)) / (8 * mp.pi); return P + sig
    Rm = mp.findroot(F, mp.mpf(R1), tol=mp.mpf(10)**-25)
    m, pr, Phi = sol(Rm); gm = mp.sqrt(1 - 2 * m / Rm); sf = gm - 4 * mp.pi * Rm * sig; M = Rm * (1 - sf * sf) / 2
    return float(Rm), float(M)


if __name__ == "__main__":
    t0 = time.time(); out = dict(experiment="E296", units="G=c=1, a_r=1, rho_c=1 (scaling: r->lam r, rho->rho/lam^2, sigma->sigma/lam)")
    base = interior(1.0, 60.0)
    # Tolman check along the base interior (E296f part 1)
    rr = np.geomspace(1e-3, 60.0, 400); Y = base.sol(rr); Tl = (3 * Y[1])**0.25 * np.exp(Y[2]); out["E296f_tolman_maxdev"] = float(np.max(np.abs(Tl / Tl[0] - 1)))
    # asymptotic compactness of the unbounded radiation sphere (diagnostic; recalled 3/7 for the singular solution)
    out["interior_2m_over_r_at_r60"] = float(2 * Y[0][-1] / rr[-1])
    xs = np.geomspace(0.01, 60.0, 3000); Yx = base.sol(xs); cm = 2 * Yx[0] / xs; ix = int(np.argmax(cm))
    out["box_turning_point"] = dict(x=float(xs[ix]), two_m_over_R=float(cm[ix]))           # max of m/R at fixed R (SWZ-type)
    print("tolman", out["E296f_tolman_maxdev"], "box turning", out["box_turning_point"], flush=True)

    # ---------- E296a / b / c / d / e(membrane) / f(first law) ----------
    sigs = np.geomspace(1e-4, 0.3, 60); fam = []
    for sg in sigs:
        rts = roots_membrane(base, float(sg), 60.0)
        for R in rts:
            st = state(base, R); j = junction(st, R, float(sg))
            # principal's formula R = (a/8πσ)^{1/3} evaluated with a = E_rad R, E_rad = interior mass-energy m(R)
            a_act = st["m"] * R; R_pr = (a_act / (8 * PI * sg))**(1 / 3)
            Tinf = (3 * st["pr"])**0.25 * j["sf"]     # T_local(R) √f(R) (interior Φ normalised so e^{Φ(R)} = √f)
            fam.append(dict(sigma=float(sg), R=R, M=j["M"], m_int=st["m"], S=st["S"], compact=2 * j["M"] / R, T_inf=Tinf, pR=st["pr"],
                            R_principal_formula=R_pr, rel_vs_principal=abs(R - R_pr) / R))
    out["family"] = fam
    weak = [z for z in fam if z["compact"] < 1e-3]
    out["E296a_flat_limit_maxrel"] = float(max(z["rel_vs_principal"] for z in weak)) if weak else None
    out["E296a_exist_sigma_range"] = [float(min(z["sigma"] for z in fam)), float(max(z["sigma"] for z in fam))]
    out["E296a"] = bool(weak and out["E296a_flat_limit_maxrel"] < 0.01)
    print("E296a", out["E296a"], out["E296a_flat_limit_maxrel"], len(fam), "equilibria", flush=True)

    # method 2 + stability on a subset (every 3rd σ, all roots)
    chk = []
    for z in fam:
        S0, sg, Req = z["S"], z["sigma"], z["R"]
        fun = lambda R, S0=S0, sg=sg, Req=Req: M_scaled(R, S0, sg, base, Req)
        def dM(R): return d_dR(fun, R, 2e-3 * Req)[0]
        try:
            lo, hi = Req * 0.97, Req * 1.03
            R2 = brentq(dM, lo, hi, xtol=1e-14 * Req, rtol=1e-13) if dM(lo) * dM(hi) < 0 else None
        except Exception as ex:
            R2 = None
        try:
            d1, d2 = d_dR(fun, Req, 2e-3 * Req)
        except ValueError:
            d1 = d2 = float("nan")
        # interior turning point at fixed R: d m(R; ρ_c)/dρ_c > 0 ?
        q_ = lambda x: base.sol(x)[0] / x; dm_drhoc = (q_(Req * 1.0005) - q_(Req * 0.9995)) / (Req * 1e-3)   # sign of ∂m/∂ρ_c at fixed R
        R2w = None; d1n = None
        if R2 is None:   # POST HOC (labelled): wider bracket and normalised slope at R_eq, after run 3 showed unbracketed upper-branch rows
            try:
                lo, hi = Req * 0.8, Req * 1.2
                R2w = brentq(dM, lo, hi, xtol=1e-14 * Req, rtol=1e-13) if dM(lo) * dM(hi) < 0 else None
            except Exception:
                R2w = None
            d1n = (d1 * Req / z["M"]) if np.isfinite(d1) else None
        chk.append(dict(sigma=sg, R1=Req, R2=R2, posthoc_R2_wide=R2w, posthoc_dMdR_norm_at_Req=d1n, rel=(abs(R2 - Req) / Req if R2 else None), dMdR=d1, d2MdR2=d2, dm_drhoc=dm_drhoc,
                        stable=bool(np.isfinite(d2) and d2 > 0 and dm_drhoc > 0), compact=z["compact"]))
        print("m2", round(sg, 6), Req, R2, chk[-1]["rel"], d2, dm_drhoc, z["compact"], flush=True)
    out["E296b_rows"] = chk; out["E296b"] = bool(all(c["rel"] is not None and c["rel"] < 1e-6 for c in chk))
    stab = [c for c in chk if c["stable"]]
    out["E296c_stable_max_compact"] = float(max(c["compact"] for c in stab)) if stab else None
    out["E296c"] = bool(any(c["compact"] >= 0.01 for c in stab))
    out["E296d"] = dict(max_compact_all=float(max(z["compact"] for z in fam)), max_compact_stable_checked=out["E296c_stable_max_compact"])
    # first law along the fixed-σ0 family: physical M = λM_b, S = λ^{3/2}S_b, T∞ = λ^{-1/2}T_b with λ = σ_b/σ0 (σ0 = 1)
    fl = []
    for i in range(1, len(fam) - 1):
        a, b, c = fam[i - 1], fam[i], fam[i + 1]
        if not (a["R"] < b["R"] < c["R"]) or abs(np.log(c["sigma"] / a["sigma"])) > 0.5: continue
        Mp = lambda z: z["M"] * z["sigma"]; Sp = lambda z: z["S"] * z["sigma"]**1.5; Tp = lambda z: z["T_inf"] / math.sqrt(z["sigma"])
        dM_ = Mp(c) - Mp(a); dS_ = Sp(c) - Sp(a)
        if abs(dS_) < 1e-300: continue
        fl.append(dict(sigma=b["sigma"], dM_over_TdS=dM_ / (Tp(b) * dS_)))
    out["E296f_first_law_rows"] = fl
    # finite differences over a 3-point stencil on a log grid have O(h²) error; registered check uses a dedicated fine stencil below
    def fam_at(sg):
        rts = roots_membrane(base, sg, 60.0, n=1500); R = rts[0]; st = state(base, R); j = junction(st, R, sg)
        return dict(M=j["M"] * sg, S=st["S"] * sg**1.5, T=(3 * st["pr"])**0.25 * j["sf"] / math.sqrt(sg))
    fl2 = []
    for sg in (1e-3, 1e-2, 0.015):   # σ inside the existence range (run 3 crashed at 0.05, outside it)
        res = []
        for h in (1e-3, 5e-4):
            a, b, c = fam_at(sg * (1 - h)), fam_at(sg), fam_at(sg * (1 + h)); res.append((c["M"] - a["M"]) / (b["T"] * (c["S"] - a["S"])) - 1)
        fl2.append(dict(sigma=sg, resid_h=res[0], resid_h2=res[1]))
    out["E296f_first_law"] = fl2; out["E296f"] = bool(out["E296f_tolman_maxdev"] < 1e-9 and all(abs(r["resid_h2"]) < 1e-5 for r in fl2))
    print("first law", fl2, flush=True)

    # ---------- E296e energy conditions ----------
    out["E296e_membrane"] = dict(WEC=True, NEC="saturated (σ + 𝒫 = 0)", SEC=False, DEC=True, note="σ_s = σ > 0, 𝒫 = −σ")
    eng = []
    for x in (0.01, 0.1, 0.3, 1.0, 2.0):
        st = state(base, x); gm = math.sqrt(1 - 2 * st["m"] / x)
        mus = np.linspace(0, gm / (4 * PI * x) * 0.999, 4000); taus = []
        for mu in mus:
            j = junction(st, x, mu); taus.append(-j["P"] if j else np.nan)
        taus = np.array(taus); i0 = int(np.nanargmin(np.abs(taus)))
        # zero-tension branch (gravitationally confined)
        try:
            k = np.nonzero(np.sign(taus[:-1]) != np.sign(taus[1:]))[0][0]
            mu0 = brentq(lambda mu: -junction(st, x, mu)["P"], mus[k], mus[k + 1]); j0 = junction(st, x, mu0)
            zt = dict(mu0=mu0, compact=2 * j0["M"] / x, M_shell_over_M=(j0["M"] - st["m"]) / j0["M"])
        except Exception:
            zt = None
        mu_need = None
        for mu, ta in zip(mus, taus):
            if np.isfinite(ta) and ta <= 1e-9 * mu and mu > 0: mu_need = float(mu); break
        eng.append(dict(x=x, interior_compact=2 * st["m"] / x, tau_at_mu0_limit=float(taus[1]), zero_tension=zt, mu_needed_tau_over_mu_1e9=mu_need))
    out["E296e_engineered"] = eng; print("engineered", eng, flush=True)

    # ---------- E296g leakage (quasi-static along the fixed-σ0 family; σ0 = 1 units) ----------
    lk = []
    # lower branch only (first root at each σ), ordered by σ — run 4 paired members of different branches (invalid, preserved)
    low = []
    for z in fam:
        if not low or z["sigma"] != low[-1]["sigma"]: low.append(z)
    for i in range(len(low) - 1):
        a, b = low[i], low[i + 1]
        Mp = lambda z: z["M"] * z["sigma"]; Rp = lambda z: z["R"] * z["sigma"]   # physical R = λR_b with λ = σ_b (σ0 = 1)
        Tloc = (3 * b["pR"])**0.25 / math.sqrt(b["sigma"])                           # physical local T at R
        f_b = 1 - b["compact"]; Lunit = (Tloc**4 / 4) * 4 * PI * Rp(b)**2 * f_b      # luminosity per unit emissivity ε
        dMdt = -Lunit; dt = (Mp(b) - Mp(a)) / dMdt; dRdt = (Rp(b) - Rp(a)) / dt
        Erad = None
        lk.append(dict(compact=b["compact"], R=Rp(b), dRdt_per_eps=dRdt))
    out["E296g_rows_coarse_firstorder_diagnostic"] = lk[::4]
    # registered track (run 6): symmetric fine stencil along the lower branch, physical units σ0 = 1:
    #   M_p = σ_b M_b, R_p = σ_b R_b, T_p = T_b/√σ_b;  dR/dt = (dR_p/dσ_b)/(dM_p/dσ_b) · (−L∞/ε),  L∞/ε = (T_p⁴/4)4πR_p² f
    def low_at(sg):
        R = roots_membrane(base, sg, 60.0, n=1500)[0]; st = state(base, R); j = junction(st, R, sg)
        return dict(Mp=j["M"] * sg, Rp=R * sg, Tp=(3 * st["pr"])**0.25 / math.sqrt(sg), f=j["f"], Erad_p=st["m"] * sg, compact=2 * j["M"] / R)
    lk = []
    for sg in np.geomspace(1e-4, 0.017, 25):
        h = 1e-4; a, b, c = low_at(sg * (1 - h)), low_at(sg), low_at(sg * (1 + h))
        Lunit = (b["Tp"]**4 / 4) * 4 * PI * b["Rp"]**2 * b["f"]
        dRdt = (c["Rp"] - a["Rp"]) / (c["Mp"] - a["Mp"]) * (-Lunit)
        lk.append(dict(sigma=float(sg), compact=b["compact"], R=b["Rp"], dRdt_per_eps=dRdt, tau_leak_eps_over_R=b["Erad_p"] / Lunit / b["Rp"]))
    out["E296g_rows"] = lk
    weakl = [z for z in lk if z["compact"] < 1e-3]
    out["E296g_tau_eps_over_R_weak"] = float(np.median([z["tau_leak_eps_over_R"] for z in weakl])) if weakl else None
    out["E296g_tau_pass"] = bool(weakl and abs(out["E296g_tau_eps_over_R_weak"] / (4 / 3) - 1) < 0.01)
    out["E296g_dRdt_weak"] = float(np.median([z["dRdt_per_eps"] for z in weakl])) if weakl else None
    out["E296g_pred"] = -0.25; out["E296g_tau_over_Rc_pred"] = "4/(3ε)"
    out["E296g"] = bool(weakl and abs(out["E296g_dRdt_weak"] / -0.25 - 1) < 0.01 and out["E296g_tau_pass"])
    out["E296g_direction"] = "leakage lowers S and M; R shrinks along the family; compactness falls, so no horizon forms in the membrane family" \
        if weakl and out["E296g_dRdt_weak"] < 0 else "see rows"
    print("leak", out["E296g_dRdt_weak"], out["E296g"], flush=True)

    # ---------- E296h vacuum-energy branches ----------
    vb = []
    for rv in (-1e-3, 0.0, 1e-3):
        sol = interior(1.0, 4000.0, rv) if rv < 0 else interior(1.0, 60.0, rv)
        for sg in (1e-3, 1e-2, 0.05):
            rts = roots_membrane(sol, sg, 3999.0 if rv < 0 else 59.0, rv, n=6000)
            # flat cubic at the same interior (uniform ρ_r = 1, a(R) = E_rad R): U'(R) = 8πσR + 4π ρ_v R² − a/R² with a = (4π/3)R⁴ ⇒ fixed-ρ_c balance
            # p_r − (−ρ_v)... at fixed ρ_c the junction balance reduces to p_r − ρ_v = 2σ/R (Laplace with vacuum pressure −ρ_v)
            flat = []
            g = lambda R: (1.0 / 3.0 - rv) - 2 * sg / R
            Rg = np.geomspace(1e-4, 3999.0, 20000); gv = g(Rg)
            for i in range(len(Rg) - 1):
                if gv[i] * gv[i + 1] < 0: flat.append(brentq(g, Rg[i], Rg[i + 1]))
            vb.append(dict(rho_v=rv, sigma=sg, roots=rts, flat_roots=flat))
            print("vac", rv, sg, rts, flat, flush=True)
    out["E296h_fixed_rhoc"] = vb
    # fixed-entropy energy landscape M(R; S) for ρ_v = −1e-3 (interior true vacuum, runaway expansion) at σ = 1e-2
    land = []
    # GR existence limit: a static exterior needs 4πRσ < √(1 − 2m/R), so R < 1/(4πσ); the flat barrier 2σ/|ρ_v| lies inside it only if
    # 8πσ² < |ρ_v|. σ = 2e-3 (barrier ≈ 4, limit ≈ 40) added POST HOC after run 4 showed σ = 1e-2 has its barrier beyond the limit.
    out["E296h_existence_limit_note"] = "static shell needs R < 1/(4πσ); flat barrier R_b = 2σ/|ρ_v| inside it iff 8πσ² < |ρ_v|"
    sg = 2e-3; rv = -1e-3; sol = interior(1.0, 60.0, rv); R1 = roots_membrane(sol, sg, 59.0, rv)[0]; S0 = state(sol, R1, rv)["S"]
    for R in np.geomspace(R1 * 0.5, min(R1 * 2000, 0.95 / (4 * PI * sg)), 60):
        try:
            M, q = M_of_R_fixedS(float(R), S0, sg, rv)
        except Exception:
            M, q = None, None
        land.append((float(R), M, q))
    out["E296h_landscape_rv_neg"] = dict(sigma=sg, rho_v=rv, R_eq=R1, S=S0, rows=land)
    Ms = [m for _, m, _ in land if m is not None]
    # refine the barrier (local max of M) and compare with the flat cubic U'(R) = 8πσR + 4πρ_v R² − a/R², a = (3S/4)^{4/3}(4π/3)^{-1/3}
    ok = [(R, m) for R, m, _ in land if m is not None]; ib = int(np.argmax([m for _, m in ok]))
    a_fl = (0.75 * S0)**(4 / 3) * (4 * PI / 3)**(-1 / 3)
    Up = lambda R: 8 * PI * sg * R + 4 * PI * rv * R * R - a_fl / R**2
    Rg = np.geomspace(1e-4, 1e4, 200000); uv = Up(Rg); cub = [brentq(Up, Rg[i], Rg[i + 1]) for i in range(len(Rg) - 1) if uv[i] * uv[i + 1] < 0]
    Rb = None
    if 0 < ib < len(ok) - 1:
        fM = lambda R: M_of_R_fixedS(R, S0, sg, rv)[0]
        dM = lambda R: (fM(R * (1 + 1e-4)) - fM(R * (1 - 1e-4))) / (2e-4 * R)
        try: Rb = brentq(dM, ok[ib - 1][0], ok[ib + 1][0], rtol=1e-8)
        except Exception: Rb = None
    out["E296h_barrier"] = dict(R_min_GR=R1, R_barrier_GR=Rb, flat_cubic_roots=cub,
                                rel_min=abs(cub[0] / R1 - 1) if cub else None, rel_barrier=(abs(cub[-1] / Rb - 1) if (cub and Rb) else None))
    print("barrier", out["E296h_barrier"], flush=True)
    out["E296h_note"] = "M(R;S) rises from the stable radiation minimum then turns over at large R (barrier) when ρ_v < 0" if len(Ms) > 3 and Ms[-1] < max(Ms) else "no turnover within scanned R"
    print(out["E296h_note"], flush=True)

    # ---------- E296i nonspherical (flat): area increment at fixed volume ----------
    xg, wg = np.polynomial.legendre.leggauss(200)
    from scipy.special import eval_legendre
    ni = []
    for l in (2, 3, 4):
        Y = math.sqrt((2 * l + 1) / (4 * PI)) * eval_legendre(l, xg)
        dP = np.gradient(eval_legendre(l, xg), xg)   # placeholder replaced by exact derivative below
        # exact dP_l/dx via recurrence
        Pl = eval_legendre(l, xg); Plm1 = eval_legendre(l - 1, xg); dP = l * (xg * Pl - Plm1) / (xg * xg - 1)
        dY = math.sqrt((2 * l + 1) / (4 * PI)) * dP
        def area(eps):
            def vol(c0): r = 1 + eps * Y + c0; return 2 * PI * np.sum(wg * r**3 / 3)
            c0 = brentq(lambda c: vol(c) - 4 * PI / 3, -0.5, 0.5, xtol=1e-16)
            r = 1 + eps * Y + c0; rth = eps * dY * (-np.sqrt(1 - xg * xg))       # dr/dθ = dr/dx · dx/dθ, x = cos θ
            return 2 * PI * np.sum(wg * r * np.sqrt(r * r + rth * rth)) - 4 * PI
        es = np.array([4e-3, 2e-3, 1e-3, 5e-4]); dA = np.array([area(e_) for e_ in es])
        co = np.polyfit(es, dA / es**2, 2)[-1]
        ni.append(dict(l=l, coef=co, pred=0.5 * (l - 1) * (l + 2), rel=abs(co / (0.5 * (l - 1) * (l + 2)) - 1)))
    out["E296i"] = ni; out["E296i_pass"] = bool(all(r["rel"] < 1e-6 for r in ni)); print("E296i", ni, flush=True)

    # ---------- precision check ----------
    z = min(fam, key=lambda q: abs(q["sigma"] - 0.01))
    Rm, Mm = mp_check(z["sigma"], z["R"]); out["mp_check"] = dict(sigma=z["sigma"], R=z["R"], R_mp=Rm, M=z["M"], M_mp=Mm,
                                                                  relR=abs(Rm / z["R"] - 1), relM=abs(Mm / z["M"] - 1))
    out["mp_pass"] = bool(out["mp_check"]["relR"] < 1e-9 and out["mp_check"]["relM"] < 1e-9); print("mp", out["mp_check"], flush=True)

    # registered definition (CP40 prereg, E296c): H40-4 T iff a stable equilibrium exists with 2M/R ≥ 0.01; also report whether those
    # stable rows are confirmed by BOTH methods (E296b agreement < 1e-6 on that row)
    out["H40_4"] = bool(out["E296c"])
    both = [c for c in chk if c["stable"] and c["compact"] >= 0.01 and c["rel"] is not None and c["rel"] < 1e-6]
    out["H40_4_rows_confirmed_by_both_methods"] = len(both); out["H40_4_max_compact_confirmed_both"] = float(max(c["compact"] for c in both)) if both else None
    out["wall_s"] = time.time() - t0
    json.dump(out, open(os.path.join(ROOT, "DATA", "E296_gr_radiation_shell.json"), "w"), indent=1, default=float)
    print({k: out[k] for k in ("E296a", "E296b", "E296c", "E296d", "E296f", "E296g", "E296i_pass", "mp_pass", "H40_4", "H40_4_rows_confirmed_by_both_methods", "H40_4_max_compact_confirmed_both")}, flush=True)
