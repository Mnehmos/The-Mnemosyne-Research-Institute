"""
CLAUDE-DNUM E246 — wobbling-wall recoil (CP36; registered in CLAUDE/VALIDATION/CP36_preregistration.md, commit b753256).
Isolated E232 kink, final potential (b = v), η = ±0.3, dx = 0.1, dt = 0.025. Shape mode from the lattice linearised operator
−∂² + V''(K(x)) (lowest non-zero bound eigenvector); s = K + A ψ_s (max|ψ_s| = 1), s_t = 0. A ∈ {0.5, 1, 2}.
Two variants: SINK (registered: E232 bulk sink beyond 6–10 of the wall, L = 400) and OPEN (no sink, L = 1400 so radiation never
returns within t = 300; used for the momentum balance because the sink removes radiation before any flux plane).
 E246a  net drift toward the HEAVY side (light domain grows), mirrored in η, |Δx_w(300)| > 0.5 at A = 2 (SINK variant).
 E246b  momentum balance (OPEN): P_wall(300) = −[∫T¹¹(+25) − ∫T¹¹(−25)] dt within 25 % at A = 2.
 E246c  REPORTED: energy radiated to light vs heavy side, shape-mode decay time.
Output: DATA/E246_wobble_recoil.json
"""
import json, os, math, sys
import numpy as np
from scipy.linalg import eigh_tridiagonal
sys.path.insert(0, os.path.dirname(__file__))
from E188_vacuum_transitions import lap, LAM, VEV
from E232_radiation_only_removal import sink, dV_deg, kink_profile
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DX, DT = 0.1, 0.025


def V(s, eta): return (LAM / 4) * (s * s - VEV**2)**2 * (1 + eta * np.tanh(s / VEV)**3)


def shape_mode(eta):
    x = np.arange(-40, 40 + DX / 2, DX); K = kink_profile(x, eta); h = 1e-4
    Vpp = (dV_deg(K + h, VEV**2, eta) - dV_deg(K - h, VEV**2, eta)) / (2 * h)
    d = 2 / DX**2 + Vpp; e = -np.ones(x.size - 1) / DX**2
    w, U = eigh_tridiagonal(d, e, select="i", select_range=(0, 2))
    psi = U[:, 1] / np.max(np.abs(U[:, 1]))
    return x, w, psi


def run(eta, A, variant, tmax=300.0):
    Lh = 200.0 if variant == "SINK" else 700.0
    x = np.arange(-Lh, Lh + DX / 2, DX); xm, w, psi = shape_mode(eta)
    s = kink_profile(x, eta) + A * np.interp(x, xm, psi, left=0, right=0); v = np.zeros_like(x)
    acc = lambda s: lap(s, DX) - dV_deg(s, VEV**2, eta)
    a = acc(s); t = 0.0; ns = 0.5; pos = []; flux = 0.0; Erad = [0.0, 0.0]
    i25p, i25m = np.argmin(np.abs(x - 25)), np.argmin(np.abs(x + 25))
    def T11(s, v, i):
        sx = (s[i + 1] - s[i - 1]) / (2 * DX); return 0.5 * v[i]**2 + 0.5 * sx * sx - V(s[i], eta)
    def T01(s, v, i):   # energy flux density (+x) = −s_t s_x
        sx = (s[i + 1] - s[i - 1]) / (2 * DX); return -v[i] * sx
    def wallpos(s):
        i = np.nonzero(np.sign(s[1:]) != np.sign(s[:-1]))[0]; j = i[np.argmin(np.abs(x[i]))]
        return x[j] - s[j] * DX / (s[j + 1] - s[j])
    amp = []
    while t < tmax - 1e-9:
        v += 0.5 * DT * a; s += DT * v; t += DT; a = acc(s); v += 0.5 * DT * a
        if variant == "OPEN":
            flux += DT * (T11(s, v, i25p) - T11(s, v, i25m)); Erad[1] += DT * T01(s, v, i25p); Erad[0] += DT * (-T01(s, v, i25m))
        if variant == "SINK" and t >= ns - 1e-9:
            s, v, _ = sink(s, v, VEV, DX); a = acc(s); ns += 0.5
        if abs(t / 1.0 - round(t)) < DT / 2:
            xw = wallpos(s); pos.append((round(t, 2), xw))
            reg = np.abs(x - xw) < 4
            amp.append((round(t, 2), float(np.sqrt(np.mean((s[reg] - kink_profile(x[reg] - xw, eta))**2)))))
    reg = np.abs(x) < 25; sx = np.gradient(s, DX); Pin = float(-np.sum(v[reg] * sx[reg]) * DX)
    pos = np.array(pos)
    # heavy side: s > 0 for eta > 0 (kink rises left->right, heavy on the right); toward heavy = +x for eta>0, -x for eta<0
    toward_heavy = (pos[-1, 1] - pos[0, 1]) * (1 if eta > 0 else -1)
    return dict(eta=eta, A=A, variant=variant, omega2=[float(z) for z in w], dx_wall=float(pos[-1, 1] - pos[0, 1]),
                drift_toward_heavy=float(toward_heavy), P_inside=Pin, momentum_out=float(flux),
                E_out_heavy_side=float(Erad[1] if eta > 0 else Erad[0]), E_out_light_side=float(Erad[0] if eta > 0 else Erad[1]),
                traj=pos[::10].tolist(), wobble_amp=amp[::10])


if __name__ == "__main__":
    res = []
    for variant in ("SINK", "OPEN"):
        for eta in (0.3, -0.3):
            for A in (0.5, 1.0, 2.0):
                r = run(eta, A, variant); res.append(r)
                print(variant, eta, A, "dx", round(r["dx_wall"], 4), "toward_heavy", round(r["drift_toward_heavy"], 4),
                      "Pin", round(r["P_inside"], 5), "Pout", round(r["momentum_out"], 5), "E L/H", round(r["E_out_light_side"], 4),
                      round(r["E_out_heavy_side"], 4), flush=True)
    S = [r for r in res if r["variant"] == "SINK" and r["A"] == 2.0]; O = [r for r in res if r["variant"] == "OPEN" and r["A"] == 2.0]
    v = dict(E246a=bool(all(r["drift_toward_heavy"] > 0.5 for r in S)),
             E246b=bool(all(abs(r["P_inside"] + r["momentum_out"]) <= 0.25 * max(abs(r["P_inside"]), 1e-12) for r in O)),
             E246c_reported=True)
    xm, w, psi = shape_mode(0.3)
    out = dict(experiment="E246", omega_shape=float(math.sqrt(w[1])), omega2_lowest=[float(z) for z in w], runs=res, verdict=v)
    print(json.dumps(v))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E246_wobble_recoil.json"), "w"), indent=1)
