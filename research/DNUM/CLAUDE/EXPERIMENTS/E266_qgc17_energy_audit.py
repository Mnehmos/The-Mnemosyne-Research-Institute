"""
CLAUDE-DNUM E266 — QGC17 energy-accounting audit (CP38; registered in CLAUDE/VALIDATION/CP38_preregistration.md, commit 587b012).
Audited source: qgc_cp17/src/qgc148_153_continuity.py inside QGC/handoff_CP37_QGC17/QGC_CP17_Reproducibility_Package.zip
(read in full before execution; extracted to a temporary directory and imported only from there).
Defect (static reading): `E_cur` is computed once and updated only on accepted switches; walkers hop every step (step 1) without
refreshing it, so every switch Metropolis test uses dE = E(new graph, CURRENT walkers) − E(old graph, walkers at the last accepted
switch). Only the matter term depends on walkers, so only models with w_matter ≠ 0 (C, E) are affected.
 E266a verbatim reproduction of the QGC17 table.  E266b A ≡ D (energy identically 0).  E266c fresh-energy correction, 200 seeds/N.
 E266d Metropolis matter hops.  E266e QGC150–151 mutual information tautology.
This is an independent re-implementation that consumes the SAME random stream as the original (checked trajectory-identical in
stale mode) so that the correction is a minimal diff.
Output: DATA/E266_qgc17_energy_audit.json
"""
import json, os, math, sys, time, zipfile, tempfile, importlib.util, io, hashlib
import numpy as np
from scipy.linalg import expm
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
ZIP = os.path.join(ROOT, "QGC", "handoff_CP37_QGC17", "QGC_CP17_Reproducibility_Package.zip")
MODELS = [("A_unrestricted", 100.0, 0.0, 0.0), ("B_local_micro_penalty", 0.5, 1.0, 0.0), ("C_mobile_matter_coupling", 0.5, 0.0, 1.5),
          ("D_thermal_T0.5", 0.5, 0.0, 0.0), ("E_combined_local_matter_thermal", 0.3, 1.0, 1.5)]


def load_original(tmp):
    with zipfile.ZipFile(ZIP) as z:
        names = z.namelist(); z.extractall(tmp)
    src = None
    for root, _, files in os.walk(tmp):
        if "qgc148_153_continuity.py" in files: src = root
    if src is None:                                   # nested zip
        for root, _, files in os.walk(tmp):
            for f in files:
                if f.endswith(".zip"):
                    with zipfile.ZipFile(os.path.join(root, f)) as z: z.extractall(os.path.join(root, f + "__x"))
        for root, _, files in os.walk(tmp):
            if "qgc148_153_continuity.py" in files: src = root
    sys.path.insert(0, src)
    spec = importlib.util.spec_from_file_location("qgc_orig", os.path.join(src, "qgc148_153_continuity.py"))
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    sha = hashlib.sha256(open(os.path.join(src, "qgc148_153_continuity.py"), "rb").read()).hexdigest()
    return mod, sha, src


def sim(N, T_phys, T_bath, w_loc, w_mat, seed, energy_mode="stale", hop_mode="free", trace=False):
    """energy_mode: 'stale' (QGC17 verbatim behaviour) or 'fresh' (E_cur recomputed from the current state before each decision).
    hop_mode: 'free' (QGC17) or 'metropolis' (hop accepted with min(1, exp(-dE/T_bath)), one extra uniform draw per attempted hop)."""
    rng = np.random.default_rng(seed)
    adj = [set() for _ in range(N)]
    for i in range(N):
        j = (i + 1) % N; adj[i].add(j); adj[j].add(i)
    walkers = [0, 1, 2, 3]

    def get_comps():
        seen = [False] * N; comps = []
        for s in range(N):
            if seen[s]: continue
            comp = set(); st = [s]; seen[s] = True
            while st:
                u = st.pop(); comp.add(u)
                for w in adj[u]:
                    if not seen[w]: seen[w] = True; st.append(w)
            comps.append(comp)
        return comps

    def energy(comps):
        n3 = sum(1 for c in comps if len(c) == 3); n4 = sum(1 for c in comps if len(c) == 4)
        ws = set(walkers); me = sum(1 for u in ws for v in adj[u] if u < v and v in ws)
        return w_loc * (3.0 * n3 + 2.0 * n4) - w_mat * me

    comps = get_comps(); E_cur = energy(comps)
    lineage = set(range(N)); alive = True; first_fail = None; minret = 1.0
    dt = 0.5; nsteps = int(round(T_phys / dt)); disp = 0.0; nacc = 0; ndec = 0; ndiff = 0; staleness = []
    for step in range(1, nsteps + 1):
        t = step * dt; ws = set(walkers)
        for iw in range(len(walkers)):
            if rng.random() < 0.8:
                u = walkers[iw]; nb = [v for v in adj[u] if v not in ws]
                if nb:
                    vn = int(rng.choice(nb))
                    if hop_mode == "metropolis":
                        old = sum(1 for z in adj[u] if z in ws)
                        ws2 = (ws - {u}) | {vn}; new = sum(1 for z in adj[vn] if z in ws2 and z != vn)
                        dEh = -w_mat * (new - old)
                        if not (dEh <= 0 or (T_bath > 0 and rng.random() < math.exp(-dEh / T_bath))): continue
                    ws.remove(u); ws.add(vn); walkers[iw] = vn; disp += 1.0
        n_att = int(rng.poisson(2.0))
        for _ in range(n_att):
            u = int(rng.integers(0, N)); x = int(rng.integers(0, N))
            if u == x: continue
            v = int(rng.choice(list(adj[u]))); y = int(rng.choice(list(adj[x])))
            if len({u, v, x, y}) < 4: continue
            a1, a2 = ((u, x), (v, y)) if rng.random() < 0.5 else ((u, y), (v, x))
            if a1[1] in adj[a1[0]] or a2[1] in adj[a2[0]]: continue
            E_true = energy(comps)   # energy of the current (old) graph with the CURRENT walkers, computed before mutating
            adj[u].remove(v); adj[v].remove(u); adj[x].remove(y); adj[y].remove(x)
            adj[a1[0]].add(a1[1]); adj[a1[1]].add(a1[0]); adj[a2[0]].add(a2[1]); adj[a2[1]].add(a2[0])
            cn = get_comps(); En = energy(cn)
            E_ref = E_cur if energy_mode == "stale" else E_true
            dE = En - E_ref; staleness.append(E_cur - E_true)
            draw = None
            if dE <= 0.0: acc = True
            elif T_bath > 0.0: draw = rng.random(); acc = draw < math.exp(-dE / T_bath)
            else: acc = False
            # counterfactual decision with the other reference (same uniform if one was drawn)
            dE2 = En - (E_true if energy_mode == "stale" else E_cur)
            acc2 = True if dE2 <= 0 else (False if T_bath <= 0 else (draw if draw is not None else 0.5) < math.exp(-dE2 / T_bath))
            ndec += 1; ndiff += int(acc != acc2)   # if only the counterfactual needs a uniform, 0.5 is used (approximate)
            if acc:
                E_cur = En; comps = cn; nacc += 1
            else:
                adj[a1[0]].remove(a1[1]); adj[a1[1]].remove(a1[0]); adj[a2[0]].remove(a2[1]); adj[a2[1]].remove(a2[0])
                adj[u].add(v); adj[v].add(u); adj[x].add(y); adj[y].add(x)
        if alive:
            best = max(comps, key=lambda c: len(c & lineage)); ov = len(best & lineage) / len(lineage)
            if len(best) >= N // 2 and ov > 0.5:
                lineage = set(best); ret = sum(1 for w in walkers if w in lineage) / len(walkers)
                minret = min(minret, ret)
                if ret < 0.8 and first_fail is None: first_fail = t
            else:
                alive = False; minret = 0.0
                if first_fail is None: first_fail = t
    st = np.abs(np.array(staleness)) if staleness else np.zeros(1)
    return dict(survived=bool(alive and minret >= 0.8), min_ret=minret, first_fail=first_fail, hops=disp / 4, nacc=nacc,
                decisions=ndec, decisions_changed=ndiff, frac_stale_nonzero=float(np.mean(st > 1e-12)), mean_abs_stale=float(st.mean()))


def wilson(k, n, z=1.96):
    if n == 0: return (0.0, 1.0)
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def e266e():
    rng = np.random.default_rng(2660); vals = []
    for _ in range(50):
        X = rng.normal(size=(6, 6)) + 1j * rng.normal(size=(6, 6)); Hs = (X + X.conj().T) / 2
        H = np.zeros((14, 14), complex); H[8:14, 8:14] = Hs
        psi = np.zeros(14, complex); psi[0] = psi[8] = 1 / math.sqrt(2)
        psi = expm(-1j * H * float(rng.uniform(0.1, 10))) @ psi
        Mx = psi.reshape(2, 7); ev = np.linalg.eigvalsh(Mx @ Mx.conj().T); ev = ev[ev > 1e-15]
        vals.append(float(-2 * np.sum(ev * np.log2(ev))))
    return dict(I_random_hamiltonians=[min(vals), max(vals)], E266e=bool(max(abs(v - 2) for v in vals) < 1e-12),
                reason="psi = (|0>|vac> + |1>|site0>)/sqrt2; any env unitary U with U|vac> = |vac> maps it to (|0>|vac> + |1>U|site0>)/sqrt2 "
                       "whose reference marginal is I/2 for every U, so I(ref:env) = 2 S(ref) = 2 bits identically; it carries no information "
                       "about geometry change.")


if __name__ == "__main__":
    t0 = time.time(); out = dict(experiment="E266")
    with tempfile.TemporaryDirectory() as tmp:
        orig, sha, src = load_original(tmp); out["audited_source_sha256"] = sha
        # E266a: verbatim function, QGC17 seeds
        tab = []; okrep = True
        ref = dict(A=(0, 0, 154.35), B=(0, 0, 155.4), C=(0, 0, 150.1), D=(0, 0, 154.35), E=(0.4, 2 / 3, 156.8))
        identical = True
        for name, Tb, wl, wm in MODELS:
            r12 = [orig.simulate_continuous_lineage(12, 100.0, Tb, wl, wm, s) for s in range(5)]
            r16 = [orig.simulate_continuous_lineage(16, 100.0, Tb, wl, wm, s + 20) for s in range(3)]
            mine12 = [sim(12, 100.0, Tb, wl, wm, s) for s in range(5)]; mine16 = [sim(16, 100.0, Tb, wl, wm, s + 20) for s in range(3)]
            for a, b in zip(r12 + r16, mine12 + mine16):
                if a["lineage_survived_all_T"] != b["survived"] or abs(a["hops_per_particle"] - b["hops"]) > 1e-12 or a["switches_accepted"] != b["nacc"]:
                    identical = False
            s12 = np.mean([r["lineage_survived_all_T"] for r in r12]); s16 = np.mean([r["lineage_survived_all_T"] for r in r16])
            hp = float(np.mean([r["hops_per_particle"] for r in r12])); key = name[0]
            tab.append(dict(model=name, surv12=float(s12), surv16=float(s16), hops=hp))
            if abs(s12 - ref[key][0]) > 1e-9 or abs(s16 - ref[key][1]) > 1e-9 or abs(round(hp, 2) - ref[key][2]) > 0.051: okrep = False
        out["E266a_table"] = tab; out["E266a"] = bool(okrep); out["reimplementation_trajectory_identical_in_stale_mode"] = identical
        print("E266a", okrep, identical, tab, flush=True)
    # E266b: A vs D identical trajectories (energy identically zero)
    sameAD = all(sim(n, 100.0, 100.0, 0, 0, s) == sim(n, 100.0, 0.5, 0, 0, s) for n in (12, 16) for s in range(20))
    out["E266b"] = bool(sameAD)
    # E266c/d ensembles
    ens = {}
    for name, Tb, wl, wm in MODELS:
        for em, hm in (("stale", "free"), ("fresh", "free"), ("fresh", "metropolis")):
            if wm == 0 and em == "fresh" and hm == "free": continue
            for N in (12, 16):
                R = [sim(N, 100.0, Tb, wl, wm, 1000 + s, em, hm) for s in range(200)]
                k = sum(r["survived"] for r in R)
                ens[f"{name}|{em}|{hm}|{N}"] = dict(surv=k / 200, ci=wilson(k, 200), min_ret_mean=float(np.mean([r["min_ret"] for r in R])),
                                                     hops=float(np.mean([r["hops"] for r in R])), acc=float(np.mean([r["nacc"] for r in R])),
                                                     dec_changed_frac=float(np.sum([r["decisions_changed"] for r in R]) / max(1, np.sum([r["decisions"] for r in R]))),
                                                     frac_stale_nonzero=float(np.mean([r["frac_stale_nonzero"] for r in R])),
                                                     mean_abs_stale=float(np.mean([r["mean_abs_stale"] for r in R])))
                print(name, em, hm, N, ens[f"{name}|{em}|{hm}|{N}"], flush=True)
    out["ensembles"] = ens
    out["E266c_H0_survives"] = bool(all(v["surv"] < 1.0 for v in ens.values()))
    out["E266e"] = e266e()
    out["wall_s"] = time.time() - t0
    print(out["E266b"], out["E266c_H0_survives"], out["E266e"]["E266e"], flush=True)
    json.dump(out, open(os.path.join(ROOT, "DATA", "E266_qgc17_energy_audit.json"), "w"), indent=1)
