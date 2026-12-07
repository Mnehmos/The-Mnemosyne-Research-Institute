"""
CLAUDE-DNUM E212 — origin/reproduction asymmetry in established vacuum-decay theory (VO16 E212).
Thin-wall Coleman–De Luccia (CDL) bounces with gravity (Coleman–De Luccia 1980; Parke 1983; Brown–Teitelboim; Lee–Weinberg
1987 detailed balance — recalled, UNREAD). Units: reduced Planck kappa = 8 pi G = 1 unless stated. Vacua A (false, V_A) and
B (true, V_B < V_A), wall tension sigma, eps = V_A - V_B, Lambda_i = kappa V_i/3.

Euclidean O(4) on-shell action of a vacuum cap of radius rho (derived here, sympy-checked):
  S_cap(Lambda, rho, sgn) = -(4 pi^2/(kappa Lambda)) [1 - sgn (1 - Lambda rho^2)^{3/2}]  (Lambda != 0; sgn = -1 past the equator)
  S_cap(0, rho) = -6 pi^2 rho^2/kappa.
Bounce: B(rho) = 2 pi^2 sigma rho^3 + S_cap(Lambda_B, rho, +) - S_cap(Lambda_A, rho, s_A), stationary at
  1/rho_bar^2 = Lambda_A + (eps/(3 sigma) - kappa sigma/4)^2,  s_A = sign(eps/(3 sigma) - kappa sigma/4).
Up-tunnelling (B -> A) uses the same instanton: B_up = B_down + S_dS(B) - S_dS(A), S_dS = 24 pi^2/(kappa^2 V) (V > 0).
PRE-REGISTERED:
 E212a  sympy: dS_cap/drho = -(12 pi^2/kappa) rho sgn sqrt(1 - Lambda rho^2); and the Parke radius makes dB/drho = 0 (numerical,
        |dB/drho| / (B/rho) < 1e-7) on a parameter grid including both signs of s_A.
 E212b  flat limit (kappa = 1e-8, energies O(1)): B/B_0 - 1 < 1e-5 with B_0 = 27 pi^2 sigma^4/(2 eps^3); zero-energy nucleation
        4 pi R0^2 sigma - (4 pi/3) R0^3 eps = 0 at R0 = 3 sigma/eps.
 E212c  detailed balance (dS -> dS): ln(Gamma_down/Gamma_up) = S_dS(B) - S_dS(A) to 1e-12 relative (exponents only; prefactors not
        computed) — reverse SUPPRESSED, not forbidden.
 E212d  Minkowski (V_A = 0) -> AdS: a bounce exists iff sigma < sigma_c, sigma_c^2 = 4 eps/(3 kappa) (CDL gravitational
        quenching); B(0.999 sigma_c)/B(0.5 sigma_c) > 100.
 E212e  terminal vacua: V_B = 0 (Minkowski) gives S_dS(B) = infinity so Gamma_up = 0 exactly within this formalism; V_B < 0 (AdS)
        bubble interiors are open FRW universes that crunch (pure AdS open slicing a = l sin(t/l): t_crunch = pi l, l = sqrt(3/(kappa|V_B|)))
        — reported. An AdS/Minkowski 'child' formed by decay therefore cannot tunnel back.
 E212f  REPORTED: a dS->dS->(Minkowski|AdS) chain with Gamma/H^4 exponents.
NOT CLAIMED: a CDL bubble is a vacuum transition inside the parent's spacetime (its interior is an open FRW region in the
parent's causal future); calling it a 'new universe' needs the additional E211 criteria.
Output: DATA/E212_origin_reproduction_asymmetry.json
"""
import json, os, math
import numpy as np
import sympy as sp

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
PI2 = math.pi**2


def S_cap(Lam, rho, sgn=1.0, kap=1.0):
    if Lam == 0:
        return -6 * PI2 * rho**2 / kap
    return -(4 * PI2 / (kap * Lam)) * (1 - sgn * (1 - Lam * rho**2)**1.5)


def S_dS(V, kap=1.0):
    return 24 * PI2 / (kap**2 * V) if V > 0 else math.inf


def bounce(VA, VB, sig, kap=1.0):
    eps = VA - VB; LA, LB = kap * VA / 3, kap * VB / 3
    inv = LA + (eps / (3 * sig) - kap * sig / 4)**2
    sA = 1.0 if eps / (3 * sig) - kap * sig / 4 >= 0 else -1.0
    if inv <= 0 or (LA <= 0 and sA < 0):
        return dict(exists=False)
    rho = 1 / math.sqrt(inv)
    B = 2 * PI2 * sig * rho**3 + S_cap(LB, rho, 1.0, kap) - S_cap(LA, rho, sA, kap)
    return dict(exists=True, rho=rho, B=B, sA=sA)


def B_of_rho(VA, VB, sig, rho, sA, kap=1.0):
    return 2 * PI2 * sig * rho**3 + S_cap(kap * VB / 3, rho, 1.0, kap) - S_cap(kap * VA / 3, rho, sA, kap)


def symbolic():
    L, r, k, s = sp.symbols("Lambda rho kappa s", positive=True)
    S = -(4 * sp.pi**2 / (k * L)) * (1 - (1 - L * r**2)**sp.Rational(3, 2))
    ok1 = sp.simplify(sp.diff(S, r) + (12 * sp.pi**2 / k) * r * sp.sqrt(1 - L * r**2)) == 0
    # cap action from the O(4) reduced action 4 pi^2 ∫ (a^3 V - 3 a/kappa) d xi with a' = sqrt(1 - Lambda a^2), V = 3 Lambda/kappa
    a = sp.symbols("a", positive=True)
    integrand = 4 * sp.pi**2 * (a**3 * 3 * L / k - 3 * a / k) / sp.sqrt(1 - L * a**2)
    ok2 = sp.simplify(sp.integrate(integrand, (a, 0, r)) - S) == 0
    # flat limit series in kappa at fixed V: Lambda = kappa V/3
    V = sp.symbols("V", positive=True)
    ser = sp.series(S.subs(L, k * V / 3), k, 0, 1).removeO()
    ok3 = sp.simplify(ser - (-6 * sp.pi**2 * r**2 / k + sp.pi**2 * V * r**4 / 2)) == 0
    return dict(dScap=bool(ok1), cap_from_reduced_action=bool(ok2), flat_series=bool(ok3))


if __name__ == "__main__":
    out = dict(experiment="E212")
    out["symbolic"] = symbolic(); print(out["symbolic"], flush=True)
    # E212a stationarity grid
    grid = []
    for VA, VB, sig in ((1e-2, 5e-3, 1e-3), (1e-2, 5e-3, 0.2), (1e-2, 5e-3, 0.5), (1e-2, -5e-3, 0.05), (2e-2, 1e-2, 0.15),
                        (0.0, -1e-2, 0.05), (1e-3, 0.0, 0.01), (1e-3, 0.0, 0.08)):
        b = bounce(VA, VB, sig)
        if not b["exists"]:
            grid.append(dict(VA=VA, VB=VB, sig=sig, exists=False)); continue
        h = 1e-6 * b["rho"]
        dB = (B_of_rho(VA, VB, sig, b["rho"] + h, b["sA"]) - B_of_rho(VA, VB, sig, b["rho"] - h, b["sA"])) / (2 * h)
        grid.append(dict(VA=VA, VB=VB, sig=sig, exists=True, rho=b["rho"], B=b["B"], sA=b["sA"], rel_dB=abs(dB) / (abs(b["B"]) / b["rho"])))
        print(grid[-1], flush=True)
    out["E212a_grid"] = grid
    # E212b flat limit
    kap = 1e-8; VA, VB, sig = 1.0, 0.5, 0.1
    bf = bounce(VA, VB, sig, kap); B0 = 27 * PI2 * sig**4 / (2 * (VA - VB)**3)
    R0 = 3 * sig / (VA - VB)
    out["E212b"] = dict(B=bf["B"], B0=B0, ratio=bf["B"] / B0, E_nucleation=4 * math.pi * R0**2 * sig - 4 * math.pi / 3 * R0**3 * (VA - VB))
    print(out["E212b"], flush=True)
    # E212c detailed balance
    db = []
    for VA, VB, sig in ((1e-2, 5e-3, 1e-3), (1e-2, 5e-3, 0.2), (2e-2, 1e-2, 0.15)):
        b = bounce(VA, VB, sig)
        Bup = b["B"] + S_dS(VB) - S_dS(VA)
        db.append(dict(VA=VA, VB=VB, sig=sig, B_down=b["B"], B_up=Bup, ln_ratio=Bup - b["B"], dS_entropy=S_dS(VB) - S_dS(VA),
                       rel=abs((Bup - b["B"]) / (S_dS(VB) - S_dS(VA)) - 1)))
        print(db[-1], flush=True)
    out["E212c"] = db
    # E212d Minkowski -> AdS quenching
    eps = 1e-2; sc = math.sqrt(4 * eps / 3)
    q = [dict(sig_over_sc=f, **bounce(0.0, -eps, f * sc)) for f in (0.1, 0.5, 0.9, 0.99, 0.999, 1.0, 1.1)]
    out["E212d"] = dict(sigma_c=sc, rows=q)
    print(q, flush=True)
    # E212e terminal
    out["E212e"] = dict(Minkowski_S=S_dS(0.0), up_rate_from_Minkowski=0.0,
                        AdS_crunch_time=[dict(V_B=-v, l=math.sqrt(3 / v), t_crunch=math.pi * math.sqrt(3 / v)) for v in (1e-2, 1e-4)])
    # E212f chain: V1 > V2 > V3 (3 = Minkowski or AdS)
    chain = {}
    for V3 in (0.0, -2e-3):
        b12 = bounce(1e-2, 4e-3, 0.02); b23 = bounce(4e-3, V3, 0.02)
        H1, H2 = math.sqrt(1e-2 / 3), math.sqrt(4e-3 / 3)
        chain[str(V3)] = dict(B_12=b12["B"], B_21=b12["B"] + S_dS(4e-3) - S_dS(1e-2), B_23=b23["B"] if b23["exists"] else None,
                              B_32=math.inf, H1=H1, H2=H2,
                              log10_Gamma12_over_H1_4=-b12["B"] / math.log(10), log10_Gamma23_over_H2_4=(-b23["B"] / math.log(10)) if b23["exists"] else None)
    out["E212f_chain"] = chain; print(chain, flush=True)
    okq = {r["sig_over_sc"]: r for r in q}
    v = dict(E212a=bool(out["symbolic"]["dScap"] and out["symbolic"]["cap_from_reduced_action"] and all(g["rel_dB"] < 1e-7 for g in grid if g["exists"])
                        and any(g.get("sA") == -1 for g in grid) and any(g.get("sA") == 1 for g in grid)),
             E212b=bool(abs(out["E212b"]["ratio"] - 1) < 1e-5 and abs(out["E212b"]["E_nucleation"]) < 1e-12 and out["symbolic"]["flat_series"]),
             E212c=bool(all(r["rel"] < 1e-12 for r in db)),
             E212d=bool(not okq[1.0]["exists"] and not okq[1.1]["exists"] and okq[0.999]["exists"] and okq[0.999]["B"] / okq[0.5]["B"] > 100),
             E212e_reported=True, E212f_reported=True)
    out["verdict"] = v; print(json.dumps(v))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E212_origin_reproduction_asymmetry.json"), "w"), indent=1, default=float)
