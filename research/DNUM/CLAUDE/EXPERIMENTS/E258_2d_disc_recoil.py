"""
CLAUDE-DNUM E258 — higher-dimensional recoil test, 2D discs (CP37; registered in CLAUDE/VALIDATION/CP37_preregistration.md,
commit c64bde0, before this run). E232 degenerate potential (b = v, η = 0.3), no bath, dx = 0.25, dt = 0.0625, square box
|x|, |y| ≤ 60 with a radial damping sponge at r > 45 (outgoing radiation absorbed before it can return to the wall).
Initial: light disc s = K(r − R0) (light vacuum −v inside); heavy disc s = K(R0 − r); R0 = 25; with/without uniform shape-mode
excitation A = 1 (s += A ψ_s(±(r − R0)), max|ψ_s| = 1), s_t = 0. Collapse time t_c = first time the inner-phase area < π·2².
 E258a excitation lengthens the light-disc t_c AND shortens the heavy-disc t_c, each by > 2 %.
 E258b REPORTED: unexcited t_c vs the relativistic thin-wall (Nambu–Goto) estimate πR0/2 (degenerate vacua, no pressure).
Output: DATA/E258_2d_disc_recoil.json
"""
import json, os, sys, math
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
from E188_vacuum_transitions import VEV
from E232_radiation_only_removal import dV_deg, kink_profile
from E246_wobble_recoil import shape_mode
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DX, DT, R0, ETA = 0.25, 0.0625, 25.0, 0.3


def lap2(s):
    return (np.roll(s, 1, 0) + np.roll(s, -1, 0) + np.roll(s, 1, 1) + np.roll(s, -1, 1) - 4 * s) / DX**2


def run(args):
    kind, A = args
    g = np.arange(-60, 60 + DX / 2, DX); X, Y = np.meshgrid(g, g, indexing="ij"); r = np.hypot(X, Y)
    damp = np.where(r > 45, 0.08 * ((r - 45) / 15)**2, 0.0)
    xm, w, psi = shape_mode(ETA)
    z = (r - R0) if kind == "light" else (R0 - r)
    s = kink_profile(z, ETA) + A * np.interp(z, xm, psi, left=0, right=0); v = np.zeros_like(s)
    inner = (lambda s: s < 0) if kind == "light" else (lambda s: s > 0)
    acc = lambda s: lap2(s) - dV_deg(s, VEV**2, ETA)
    a = acc(s); t = 0.0; area0 = float(np.sum(inner(s) & (r < 40)) * DX * DX); rec = []; tc = None
    while t < 80:
        v += 0.5 * DT * a; s += DT * v; t += DT; a = acc(s); v += 0.5 * DT * a; v -= DT * damp * v
        ar = float(np.sum(inner(s) & (r < 40)) * DX * DX)
        if abs(t - round(t)) < DT / 2: rec.append((round(t, 2), ar, math.sqrt(ar / math.pi)))
        if tc is None and ar < math.pi * 4: tc = t; break
    return dict(kind=kind, A=A, area0=area0, t_c=tc, rec=rec)


if __name__ == "__main__":
    jobs = [(k, A) for k in ("light", "heavy") for A in (0.0, 1.0)]
    with Pool(int(os.environ.get("NPROC", "2"))) as p: R = p.map(run, jobs)
    T = {(r["kind"], r["A"]): r["t_c"] for r in R}; print(T, flush=True)
    dl = (T[("light", 1.0)] - T[("light", 0.0)]) / T[("light", 0.0)]; dh = (T[("heavy", 1.0)] - T[("heavy", 0.0)]) / T[("heavy", 0.0)]
    v = dict(E258a=bool(dl > 0.02 and dh < -0.02), E258b_reported=True)
    out = dict(experiment="E258", t_c={f"{k}_{A}": t for (k, A), t in T.items()}, rel_change_light=dl, rel_change_heavy=dh,
               nambu_goto_estimate=math.pi * R0 / 2, runs=R, verdict=v)
    print(json.dumps(v), dl, dh, flush=True)
    json.dump(out, open(os.path.join(ROOT, "DATA", "E258_2d_disc_recoil.json"), "w"), indent=1, default=float)
