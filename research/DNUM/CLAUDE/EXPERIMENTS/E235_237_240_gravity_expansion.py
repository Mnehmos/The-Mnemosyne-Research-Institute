"""
CLAUDE-DNUM E235–E237, E240 — gravity, expansion and initial conditions for environmental selection; coupled-model conservation
(VO18 P2–P3). NO Einstein–scalar simulation is run (not attempted: requires a spherically symmetric or 3+1 numerical-relativity
code with constraint monitoring; registered as OQ-146). What is done is analytic, within established physics (RECALLED, not read:
Vilenkin 1981/83 and Ipser–Sikivie 1984 domain-wall gravity; Zel'dovich–Kobzarev–Okun 1974 domain-wall problem; standard
radiation-era FRW), plus data analysis of the committed 1D/2D runs.
E235 (scale of gravitational backreaction on selection; 3+1, quantum free-field ΔP from E230 high-T form ΔP = Δm² T²/24, wall
      tension σ, critical radius R_c = 2σ/ΔP). Gravity enters at the wall's own scale R_g = 1/(2πGσ) (planar-wall repulsion /
      inflation rate H_w = 2πGσ).
 E235a  symbolic: R_c/R_g = 4πGσ²·48/(Δm² T²)·(1/2)... computed exactly; gravity is negligible for selection at R_c iff R_c ≪ R_g.
 E235b  REPORTED: for σ = κ m³/λ (κ = M_k(λ v²=1 units) from E224/E233), R_c/R_g ~ (m/M_P)² f(λ, T/m) — numbers for illustrative
        m/M_P ∈ {1e-16, 1e-3, 0.1}, λ = 0.05, T = m.
E236 (radiation-era expansion, exactly degenerate vacua, both domains in the same thermal bath).
 E236a  symbolic: with T ∝ 1/a, R ∝ a (comoving domain), R_c ∝ a² ⇒ R/R_c ∝ 1/a (every light domain becomes subcritical);
        Hubble radius d_H = 1/H ∝ a² ⇒ R_c/d_H is TIME-INDEPENDENT: R_c/d_H = 48·1.66√g σ/(Δm² M_P).
 E236b  differential expansion: free-field Δρ = ρ_L - ρ_H = Δm² T²/24 (from ρ = -P + T dP/dT), δH/H = Δρ/(2ρ); integrated
        differential e-folds from T → ∞ to T = m: N_δ = 30 Δm²/(96 π² g m²); pre-registered: N_δ < 0.05 for g ≥ 1, Δm²/m² ≤ 0.5.
 E236c  REPORTED: comoving vs proper-volume occupancy differ by exp(3N_δ) (≤ ~5 %); causal accessibility: only domains with
        R_c < R < d_H can be radiation-driven; superhorizon domains are frozen.
E237 (initial conditions; from committed runs).
 E237a  no 1D run (E223 RICH/DEG, E232 SINK) and no 2D quench (E233b) reaches a single domain by the end of the run (homogeneity
        not achieved within the simulated time).
 E237b  REPORTED: coarsening exponents n_kinks ∝ t^{-α} fitted on [100, 400] (RICH, SINK, DAMP); extrapolated time to one domain in
        L = 2000; residual radiation (energy removed by the sink); correlation length L/n.
E240 (coupled matter–geometry model conservation; Hamma et al. 2010 NOT reproduced: source unreachable, recalled outline only;
      QGC107–QGC109 not supplied).
 E240a  the E239 Hamiltonian commutes with particle number and with the vertex-permutation group action on the full basis
        (||[H, N]|| = 0 by construction; ||P H P^T - H|| < 1e-12 for 20 random permutations, N = 6, m = 2) and contains no
        geometry-specific term (A_switch and hopping are defined for every labeled 2-regular graph alike).
Output: DATA/E235_237_240_gravity_expansion.json
"""
import json, os, math, sys
import numpy as np, sympy as sp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E235_237_240"); v = {}
G, sig, dm2, T, m, g, MP, lam = sp.symbols("G sigma Delta_m2 T m g M_P lambda", positive=True)
Rc = 2 * sig / (dm2 * T**2 / 24); Rg = 1 / (2 * sp.pi * G * sig)
ratio = sp.simplify(Rc / Rg)
v["E235a"] = bool(sp.simplify(ratio - 96 * sp.pi * G * sig**2 / (dm2 * T**2)) == 0)
kappa = json.load(open(os.path.join(ROOT, "DATA", "E224_wall_scattering.json")))["kink_mass"] * 0.05 / 1.0   # σ = M_k(λ=0.05, λv²=1)·(λ/λ) -> κ m³/λ form
# E224 units: μ = 1, λ v² = 1, m² ≈ 2; σ = 18.85 at λ = 0.05 ⇒ σ = κ/λ with κ = 0.943 (m ~ √2); per m³: κ_m = 0.943/2^{1.5}
kap_m = 18.852659684242575 * 0.05 / 2**1.5
th1 = math.tanh(1)**3; dm2_over_m2 = 2 * 0.3 * th1   # η = 0.3: (m_H² - m_L²)/m² with m² = 2λv²
rows = []
for mr in (1e-16, 1e-3, 0.1):
    for l_ in (0.05,):
        s_ = kap_m * mr**3 / l_          # in Planck units (M_P = 1/√G)
        Rc_ = 48 * s_ / (dm2_over_m2 * mr**2 * mr**2)   # T = m
        Rg_ = 1 / (2 * math.pi * s_)
        rows.append(dict(m_over_MP=mr, lam=l_, sigma=s_, Rc=Rc_, Rg=Rg_, Rc_over_Rg=Rc_ / Rg_))
out["E235"] = dict(ratio=str(ratio), table=rows, note="G = 1/M_P²; T = m; gravity negligible for selection at R_c unless m approaches M_P·√λ")
v["E235b_reported"] = True
# E236
a = sp.symbols("a", positive=True)
Ta = 1 / a; Rcom = a; Rc_a = Rc.subs(T, Ta); H = sp.Symbol("c_H") * Ta**2; dH = 1 / H
v["E236a"] = bool(sp.simplify(sp.diff(Rcom / Rc_a * a, a)) == 0 and sp.diff(sp.simplify(Rc_a / dH), a) == 0)
Ndelta = lambda r, gg: 30 * r / (96 * math.pi**2 * gg)
v["E236b"] = bool(Ndelta(0.5, 1) < 0.05)
out["E236"] = dict(R_over_Rc_scaling="∝ 1/a", Rc_over_dH="48·1.66·√g·σ/(Δm²·M_P) (T-independent)", N_delta_formula="30 Δm²/(96 π² g m²)",
                   N_delta_example=dict(dm2_over_m2=dm2_over_m2, g=1, value=Ndelta(dm2_over_m2, 1), volume_factor=math.exp(3 * Ndelta(dm2_over_m2, 1))),
                   Rc_over_dH_examples=[dict(m_over_MP=r["m_over_MP"], value=48 * 1.66 * r["sigma"] / (dm2_over_m2 * r["m_over_MP"]**2)) for r in rows],
                   note="free-field equilibrium; no wall friction from a plasma; walls superhorizon are conformally stretched (frozen)")
v["E236c_reported"] = True
# E237
e223 = json.load(open(os.path.join(ROOT, "DATA", "E223_degenerate_selection.json")))
e232 = json.load(open(os.path.join(ROOT, "DATA", "E232_radiation_only_removal.json")))
def fit(runs, k_idx=1):
    ts = sorted({z[0] for z in runs[0]["rec"]}); sel = [t for t in ts if 100 <= t <= 400]
    n = [np.mean([min(r["rec"], key=lambda z: abs(z[0] - t))[k_idx] for r in runs]) for t in sel]
    al, c = np.polyfit(np.log(sel), np.log(n), 1)
    n400 = n[-1]; t1 = 400 * (n400 / 1.0)**(1 / -al) if al < 0 else float("inf")
    return dict(alpha=float(-al), n400=float(n400), corr_length_400=2000 / n400, t_single_domain_extrapolated=float(t1))
co = {vn: fit([r for r in e232["runs"] if r["variant"] == vn]) for vn in ("RICH", "SINK", "DAMP")}
min_kinks = min(min(z[1] for z in r["rec"]) for r in e232["runs"] + e223["runs"])
removed = e232["summary"]["SINK"]["removed400"]
try:
    e233 = json.load(open(os.path.join(ROOT, "DATA", "E233_234_2d_selection.json")))
    q_single = any(min(z[1] for z in r["rec"]) in (0.0, 1.0) for r in e233["quench_runs"])
    q_near = sum(1 for r in e233["quench_runs"] if max(r["rec"][-1][1], 1 - r["rec"][-1][1]) >= 0.99)
except FileNotFoundError:
    e233 = None; q_single = None
v["E237a"] = bool(min_kinks >= 2 and (q_single is False))
out["E237"] = dict(coarsening=co, quench2D_runs_99pct_one_phase=q_near, quench2D_n_runs=len(e233["quench_runs"]) if e233 else None, min_kinks_any_1D_run=int(min_kinks), any_2D_quench_single_domain=q_single, sink_energy_removed_400=removed,
                   note="selection biases composition (~0.77–0.87 lighter) but leaves a domain network; with exactly degenerate vacua "
                        "this is the standard domain-wall problem (ZKO 1974, recalled) in an expanding universe")
v["E237b_reported"] = True
# E240
spec_src = open(os.path.join(os.path.dirname(__file__), "E238_239_qgc_fragmentation.py")).read()
head = spec_src.split("out = dict(experiment=")[0]; helpers = spec_src.split("# ---- E239")[1].split("tab = []")[0]
ns = {"__file__": os.path.join(os.path.dirname(os.path.abspath(__file__)), "E238_239_qgc_fragmentation.py")}
exec(compile(head + helpers, "helpers", "exec"), ns)
import itertools, scipy.sparse as sps
N, mm = 6, 2
Gs = ns["labeled_2reg"](N); gi = {g_: i for i, g_ in enumerate(Gs)}
occs = list(itertools.combinations(range(N), mm)); oi = {o: i for i, o in enumerate(occs)}
Asw, blocks, isfrag, no, _ = ns["model"](N, mm, "boson")
Hm = (-sps.kron(Asw, sps.identity(no)) - 3.0 * sps.block_diag(blocks)).toarray()
rng = np.random.default_rng(7); errs = []
for _ in range(20):
    p = rng.permutation(N); P = np.zeros_like(Hm)
    for g_ in Gs:
        gp = tuple(sorted(tuple(sorted((p[a_], p[b_]))) for a_, b_ in g_))
        for o in occs:
            op = tuple(sorted(p[q] for q in o)); P[gi[gp] * no + oi[op], gi[g_] * no + oi[o]] = 1
    errs.append(float(np.abs(P @ Hm @ P.T - Hm).max()))
v["E240a"] = bool(max(errs) < 1e-12)
out["E240"] = dict(perm_errors_max=max(errs), particle_number="conserved by construction (fixed-m sectors, hopping only)",
                   hamma="Hamma et al. 2010 (arXiv:0911.5075) NOT read (host unreachable); not reproduced; recalled outline only",
                   qgc107_109="not supplied in the handoff (QGC CP10 ledger ends at QGC100)",
                   design="next: Hamma-type link/boson exchange term with conserved (links + bosons) number, compared with E239 on the same "
                          "basis; falsifiable outcome: fragmentation vs particle number at fixed total charge")
out["verdict"] = v; print(json.dumps(v)); print(json.dumps(out["E236"], indent=0)[:900]); print(co)
json.dump(out, open(os.path.join(ROOT, "DATA", "E235_237_240_gravity_expansion.json"), "w"), indent=1, default=float)
