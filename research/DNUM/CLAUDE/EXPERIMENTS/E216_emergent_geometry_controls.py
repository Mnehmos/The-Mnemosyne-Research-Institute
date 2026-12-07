"""
CLAUDE-DNUM E216 — controlled models in which geometry or locality is read off quantum states (VO16 E216).
QGC49/QGC50: UNAVAILABLE (the QGC handoff package did not arrive; MISSING_SOURCES 74). Only established, reproducible controls
are computed; no claim about a primordial medium is made, and none of these models assumes or produces a 3+1 cosmology.

 (1) Entanglement scaling of a critical free-fermion chain (c = 1 CFT): S(l) = (c/3) ln l + const (Holzhey–Larsen–Wilczek;
     Calabrese–Cardy; recalled). Paired with the Ryu–Takayanagi identity in Poincaré AdS3: geodesic length between boundary
     points separated by l with cutoff z = e: L = 2 R ln(l/e) (+ O(e^2)); with the Brown–Henneaux c = 3R/(2G):
     L/(4G) = (c/3) ln(l/e). ESTABLISHED as a correspondence for AdS3/CFT2; NOT a derivation that our spacetime is emergent.
 (2) Locality from mutual information: I(i:j) between single sites; d_ij := -ln I(i:j). Gapped (dimerised SSH) chain:
     I decays exponentially, d linear in |i - j| (emergent 1-D metric locality). Critical chain: I ∝ |i - j|^{-2}, d logarithmic.
PRE-REGISTERED:
 E216a  infinite critical chain (C_ij = sin(pi (i-j)/2)/(pi (i-j))), fit of S(l) vs ln l on l ∈ [16, 256] gives slope 1/3 ± 0.01.
 E216b  numerical geodesic length in Poincaré AdS3 (R = 1) equals 2 ln(l/e) to 1e-3 relative for l/e ∈ {10, 100, 1000}
        (cutoff corrections O(e^2/l^2)).
 E216c  open SSH chain N = 400 (t1 = 1, t2 = 0.5, half filling): d_ij linear in |i-j| for |i-j| ∈ [2, 30] with R^2 > 0.99
        (single-site MI between sites in the bulk, i = 150).
 E216d  critical open chain N = 400: log I vs log|i-j| slope -2 ± 0.2 on |i-j| ∈ [3, 41] odd separations (even separations
        have vanishing single-site correlations at half filling).
Output: DATA/E216_emergent_geometry_controls.json
"""
import json, os, math
import numpy as np
from scipy.integrate import quad

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def ent(C):
    nu = np.clip(np.linalg.eigvalsh(C), 1e-15, 1 - 1e-15)
    return float(-np.sum(nu * np.log(nu) + (1 - nu) * np.log(1 - nu)))


def crit_corr(n):
    d = np.subtract.outer(np.arange(n), np.arange(n)).astype(float)
    with np.errstate(divide="ignore", invalid="ignore"):
        C = np.where(d == 0, 0.5, np.sin(np.pi * d / 2) / (np.pi * d))
    return C


def chain_corr(N, t1, t2):
    H = np.zeros((N, N))
    for i in range(N - 1):
        H[i, i + 1] = H[i + 1, i] = -(t1 if i % 2 == 0 else t2)
    w, U = np.linalg.eigh(H)
    occ = U[:, :N // 2]
    return occ @ occ.T


def mi(C, i, j):
    return ent(C[np.ix_([i], [i])]) + ent(C[np.ix_([j], [j])]) - ent(C[np.ix_([i, j], [i, j])])


def geodesic(l, e):
    """Poincaré AdS3 (R = 1): semicircle of radius l/2; length = 2 ∫_e^{l/2} dz / (z sqrt(1 - (2z/l)^2)) evaluated
    from the cutoff z = e on both ends."""
    r = l / 2
    f = lambda z: 1 / (z * math.sqrt(1 - (z / r)**2))
    return 2 * (quad(f, e, r * (1 - 1e-12), limit=400)[0])


if __name__ == "__main__":
    out = dict(experiment="E216")
    C = crit_corr(300)
    ls = np.unique(np.geomspace(4, 280, 40).astype(int))
    S = [ent(C[:l, :l]) for l in ls]
    m = (ls >= 16) & (ls <= 256)
    slope = float(np.polyfit(np.log(ls[m]), np.array(S)[m], 1)[0])
    out["E216a"] = dict(l=ls.tolist(), S=S, slope=slope)
    geo = [dict(l_over_e=x, L=geodesic(x, 1.0), pred=2 * math.log(x)) for x in (10.0, 100.0, 1000.0)]
    out["E216b"] = geo
    Cg = chain_corr(400, 1.0, 0.5); i0 = 150
    dg = [(r, -math.log(max(mi(Cg, i0, i0 + r), 1e-300))) for r in range(2, 31)]
    xr = np.array([a for a, _ in dg]); yr = np.array([b for _, b in dg])
    pf = np.polyfit(xr, yr, 1); R2 = 1 - np.sum((yr - np.polyval(pf, xr))**2) / np.sum((yr - yr.mean())**2)
    out["E216c"] = dict(d=dg, slope=float(pf[0]), R2=float(R2))
    Cc = chain_corr(400, 1.0, 1.0)
    dc = [(r, mi(Cc, 180, 180 + r)) for r in range(3, 42, 2)]
    sl = float(np.polyfit(np.log([a for a, _ in dc]), np.log([b for _, b in dc]), 1)[0])
    out["E216d"] = dict(I=dc, slope=sl)
    print(slope, geo, pf[0], R2, sl)
    v = dict(E216a=bool(abs(slope - 1 / 3) < 0.01), E216b=bool(all(abs(g["L"] / g["pred"] - 1) < 1e-3 for g in geo)),
             E216c=bool(R2 > 0.99), E216d=bool(abs(sl + 2) < 0.2))
    out["established_vs_speculative"] = {
        "established": ["entanglement entropy scaling of critical chains (CFT)", "RT formula in AdS3/CFT2 (holographic duality, "
                        "conjectural in general but extensively checked)", "MI-based locality in gapped lattice systems"],
        "speculative": ["that 3+1 cosmological spacetime emerged from a pre-geometric quantum system", "that such a system is a "
                        "'primordial medium' with any spatial or temporal structure", "that DNUM cosmogenesis mechanisms reduce to any of these"]}
    out["verdict"] = v; print(json.dumps(v))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E216_emergent_geometry_controls.json"), "w"), indent=1, default=float)
