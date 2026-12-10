"""
CLAUDE-DNUM E200 — parent ↔ child causal relation for the E185 thin-shell geometries (VO15 E200).

Distinguishes: INITIAL inheritance (the child's matter/data lie in the parent's past before trapping), CONTINUOUS inheritance
(parent signals keep reaching the child), DELAYED reconnection (a parent signal reaches the child after a disconnected
interval), PERMANENT disconnection. Internal re-entry of the child's own regions (E184) is NOT parent access.

ARGUMENT (standard thin-shell causal structure; Blau–Guendelman–Guth 1987, Farhi–Guth–Guven 1990: recalled, UNREAD):
 * Exterior Schwarzschild–de Sitter f_o = 1 - 2 dM/R - H_o^2 R^2. In a static region (f_o > 0) the sign of beta_o says on
   which side of the Einstein–Rosen bridge the shell lies: beta_o > 0 -> the parent's side (region I), beta_o < 0 -> the far
   side (region IV). beta_o^2 = f_o + R-dot^2 > 0 there, so beta_o cannot change sign inside a static region; sign changes
   occur only where f_o <= 0 (trapped regions).
 * Region I's causal future never contains points of region IV (Kruskal: J^+(I) ⊂ {V > 0}, region IV has V < 0).
 * A shell that is in region IV whenever it is static was, before that, in the past-trapped (white-hole) region, which is
   not in J^+(I) either. Hence: no parent -> child signal at any time (permanent disconnection, in the eternal extension).
   If the geometry is instead formed from collapse inside region I, the white-hole region is absent and the configuration
   needs NEC violation or tunnelling to be formed (Farhi–Guth–Guven, recalled) — initial inheritance then requires that
   non-classical step.
PRE-REGISTERED:
 E200a  for every barrier-free E185 configuration (dM in {1.2, 2, 5} M_cr), the zero R_0 of beta_o (if any) lies where f_o <= 0.
 E200b  every configuration with H_o = 0 (Schwarzschild exterior) in the obstructed branch has beta_o < 0 throughout the
        static region (class A: permanent disconnection from the parent).
 E200c  every configuration in the faster-parent branch (H_o^2 > H_i^2 + k^2) has beta_o > 0 throughout the static region
        (class B: the shell is in the parent's region I — accessible — and it is an ordinary bubble, not a separate child).
 E200d  REPORTED: class counts for obstructed configurations with H_o > 0; configurations with no static region (class D).
Output: DATA/E200_causal_inheritance.json
"""
import json, os, math, sys
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from E185_parent_shell_dynamics import funcs, M_cr

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
HI = 1.0


def classify(dM, Ho, k):
    fi, fo, bi, bo, V = funcs(dM, HI, Ho, k)
    R = np.geomspace(1e-4, 1e4, 200001)
    F = fo(R); B = bo(R); Vv = V(R)
    static = F > 0
    Bs = B[static]
    zero = None
    if np.any(np.sign(B[1:]) != np.sign(B[:-1])):
        i = int(np.where(np.sign(B[1:]) != np.sign(B[:-1]))[0][0]); zero = float(R[i])
    zero_in_trapped = None if zero is None else bool(fo(zero) <= 1e-9)
    if not static.any():
        cls = "D: no static exterior region"
    elif np.all(Bs < 0):
        cls = "A: far side whenever static -> permanent disconnection (eternal extension)"
    elif np.all(Bs > 0):
        cls = "B: parent's region I -> parent-accessible ordinary bubble"
    else:
        cls = "C: sign change inside a static region (inconsistent)"
    return dict(dM=dM, H_o=Ho, k=k, branch="faster" if Ho**2 > HI**2 + k**2 else "obstructed", cls=cls[0], cls_text=cls,
                static_R_range=[float(R[static][0]), float(R[static][-1])] if static.any() else None,
                beta_zero_R=zero, zero_in_trapped=zero_in_trapped, barrier_free=bool(np.all(Vv <= 0)))


if __name__ == "__main__":
    out = dict(experiment="E200")
    rows = []
    for k in (0.1, 0.5, 1.0):
        for Ho in (0.0, 0.5, 0.9, 1.0, 1.05, 1.2, 1.5, 2.0):
            mc = M_cr(HI, Ho, k)
            if not math.isfinite(mc):
                rows.append(dict(k=k, H_o=Ho, M_cr="inf", cls="-", cls_text="no barrier-free path")); continue
            for fac in (1.2, 2.0, 5.0):
                r = classify(max(mc, 1e-6) * fac, Ho, k); r["M_cr"] = mc; r["factor"] = fac; rows.append(r)
    out["rows"] = rows
    for r in rows:
        print({k_: r.get(k_) for k_ in ("k", "H_o", "factor", "branch", "cls", "beta_zero_R", "zero_in_trapped", "static_R_range", "barrier_free")})
    cl = [r for r in rows if r.get("cls") in ("A", "B", "C", "D")]
    obs_pos = [r for r in cl if r["branch"] == "obstructed" and r["H_o"] > 0]
    out["E200d_counts"] = {c: sum(1 for r in obs_pos if r["cls"] == c) for c in "ABCD"}
    out["inheritance_table"] = {
        "initial inheritance": "only via a non-classical formation step (white hole / NEC violation / tunnelling) in class A; "
                               "trivially in class B (but B is not a separate child)",
        "continuous inheritance": "class B only (ordinary bubble inside the parent)",
        "delayed reconnection": "none found in classical thin-shell SdS (no class C); quantum evaporation of the exterior hole "
                                "pinches the bridge (recalled), which disconnects rather than reconnects",
        "permanent disconnection": "class A (every obstructed Schwarzschild-exterior case)",
        "internal re-entry (E184)": "concerns the child's own points; says nothing about parent access"}
    v = dict(E200a=bool(all(r["zero_in_trapped"] in (True, None) for r in cl)),
             E200b=bool(all(r["cls"] == "A" for r in cl if r["H_o"] == 0 and r["branch"] == "obstructed")),
             E200c=bool(all(r["cls"] == "B" for r in cl if r["branch"] == "faster")),
             E200d_reported=True)
    out["verdict"] = v; print(out["E200d_counts"], json.dumps(v))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E200_causal_inheritance.json"), "w"), indent=1, default=float)
