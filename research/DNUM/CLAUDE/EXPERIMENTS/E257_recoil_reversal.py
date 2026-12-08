"""
CLAUDE-DNUM E257 — recoil reversal challenge (CP37; registered in CLAUDE/VALIDATION/CP37_preregistration.md, commit c64bde0, before
this run). E246 OPEN apparatus: isolated kink of the E232 degenerate potential (b = v), dx = 0.1, dt = 0.025, no bulk sink;
box |x| ≤ 700 with a damping sponge only at |x| > 600 (never reached by anything that can return to |x| < 25 within the run).
Light side = smaller vacuum mass m_L; heavy = m_H. For η > 0 the light vacuum is s = −v (x < 0).
Wall momentum P_w = −∫_{|x|<25} s_t s_x dx;  momentum balance dP_w/dt = −[T¹¹(+25) − T¹¹(−25)],  T¹¹ = ½s_t² + ½s_x² − V.
 E257a free wobble: A ∈ {0.25, 0.5, 1, 2, 3}, phase ∈ {+A, −A, vel}, η ∈ {0.1, 0.3, 0.6}, t = 300: (i) |ΔP_w + flux|/|ΔP_w| < 10 %;
       (ii) spectral prediction of the T¹¹ outflow on each side, Σ k(ω)² a_ω²/2 · T (FFT of s at ±25), within 15 % of the measured outflow.
       Independent acceleration check REPORTED: M γ u from the late wall trajectory vs P_w (M = ∫K'² dx).
 E257b sign test of E_L/E_H > k_H/k_L ⇒ toward heavy, in every run with > 80 % of emitted energy within ±0.1 of the peak frequency.
 E257c incident packets A_in = 0.2, Gaussian envelope w = 20, launched at |x0| = 120 toward the wall: from the heavy side ω ∈ (m_H, 3],
       from the light side ω ∈ (m_L, 3] (incl. m_L < ω < m_H, total reflection). Registered prediction: heavy-side packets push toward
       light (reversal); H37-5 SUPPORTED iff some run gives displacement toward light > 0.1 with momentum balance within 25 %.
       Measured: reflection R and transmission T (energy fluxes through ±25), wall displacement, ΔP_w vs flux.
       Linear-wave momentum bookkeeping (derived before the run, in this docstring): heavy-side incidence gives
       ΔP_w ∝ (1 − R) k_L − (1 + R) k_H, i.e. toward LIGHT only if R > (k_L − k_H)/(k_L + k_H).
Output: DATA/E257_recoil_reversal.json
"""
import json, os, math, sys
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
from E188_vacuum_transitions import lap, LAM, VEV
from E232_radiation_only_removal import dV_deg, kink_profile
from E246_wobble_recoil import shape_mode, V
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DX, DT, LH = 0.1, 0.025, 700.0


def masses(eta):
    mL2 = 2 * LAM * VEV**2 * (1 - eta * math.tanh(1.0)**3) if eta > 0 else 2 * LAM * VEV**2 * (1 + eta * math.tanh(1.0)**3)
    h = 1e-4; f = lambda s: (dV_deg(np.array([s + h]), VEV**2, eta)[0] - dV_deg(np.array([s - h]), VEV**2, eta)[0]) / (2 * h)
    a, b = f(-VEV), f(VEV)                       # V'' at the two vacua (numerical; the closed form above is not used)
    return (math.sqrt(min(a, b)), math.sqrt(max(a, b)), "left" if a < b else "right")


def simulate(eta, s, v, tmax, rec_planes=True):
    x = np.arange(-LH, LH + DX / 2, DX); damp = np.where(np.abs(x) > 600, 0.05 * ((np.abs(x) - 600) / 100)**2, 0.0)
    acc = lambda s: lap(s, DX) - dV_deg(s, VEV**2, eta)
    iR, iL = np.argmin(np.abs(x - 25)), np.argmin(np.abs(x + 25)); reg = np.abs(x) < 25
    def T11(i): sx = (s[i + 1] - s[i - 1]) / (2 * DX); return 0.5 * v[i]**2 + 0.5 * sx * sx - V(s[i], eta)
    def T01(i): sx = (s[i + 1] - s[i - 1]) / (2 * DX); return -v[i] * sx
    def Pw(): sx = np.gradient(s, DX); return float(-np.sum(v[reg] * sx[reg]) * DX)
    def wallpos():
        i = np.nonzero(np.sign(s[1:]) != np.sign(s[:-1]))[0]; j = i[np.argmin(np.abs(x[i]))]; return x[j] - s[j] * DX / (s[j + 1] - s[j])
    P0 = Pw(); x0 = wallpos(); a = acc(s); t = 0.0; FR = FL = ER = EL = 0.0; sR, sL, pos = [], [], []
    while t < tmax - 1e-9:
        v += 0.5 * DT * a; s += DT * v; t += DT; a = acc(s); v += 0.5 * DT * a; v -= DT * damp * v
        FR += DT * T11(iR); FL += DT * T11(iL); ER += DT * T01(iR); EL += DT * (-T01(iL))   # EL: energy flowing LEFT through −25
        sR.append(s[iR]); sL.append(s[iL])
        if abs(t - round(t)) < DT / 2: pos.append((round(t, 2), wallpos()))
    return dict(P0=P0, P1=Pw(), flux=FR - FL, FR=FR, FL=FL, ER=ER, EL=EL, sR=np.array(sR), sL=np.array(sL), pos=np.array(pos), x0=x0)


def spectral(series, vac, m, tmax):
    d = series - vac; n = d.size; F = np.fft.rfft(d * 1.0); w = 2 * math.pi * np.fft.rfftfreq(n, DT)
    a2 = (2 * np.abs(F) / n)**2; a2[0] = 0.0                 # amplitude² per bin (cosine amplitudes)
    prop = w > m; k = np.sqrt(np.where(prop, w * w - m * m, 0.0))
    P = float(np.sum(k[prop]**2 * a2[prop] / 2) * tmax); E = float(np.sum((w * k * a2 / 2)[prop]) * tmax)
    Ew = w * k * a2 / 2 * prop
    return P, E, w, Ew


def free_run(args):
    eta, A, phase = args; x = np.arange(-LH, LH + DX / 2, DX); xm, w2, psi = shape_mode(eta); ps = np.interp(x, xm, psi, left=0, right=0)
    om = math.sqrt(w2[1]); K = kink_profile(x, eta)
    if phase == "+A": s, v = K + A * ps, np.zeros_like(x)
    elif phase == "-A": s, v = K - A * ps, np.zeros_like(x)
    else: s, v = K.copy(), A * om * ps
    mL, mH, lightside = masses(eta); tmax = 300.0
    r = simulate(eta, s, v, tmax)
    mR = mL if lightside == "right" else mH; mLft = mH if lightside == "right" else mL
    PR, ERs, wR, EwR = spectral(r["sR"], VEV, mR, tmax); PL, ELs, wL, EwL = spectral(r["sL"], -VEV, mLft, tmax)
    dP = r["P1"] - r["P0"]; heavy_dir = +1 if lightside == "left" else -1
    E_light = r["EL"] if lightside == "left" else r["ER"]; E_heavy = r["ER"] if lightside == "left" else r["EL"]
    Etot = EwR + EwL; ipk = int(np.argmax(Etot)); wpk = float(wR[ipk]); band = float(Etot[np.abs(wR - wpk) < 0.1].sum() / max(Etot.sum(), 1e-300))
    kL = math.sqrt(max(wpk**2 - mL**2, 0)); kH = math.sqrt(max(wpk**2 - mH**2, 0))
    mono_pred = (E_light / max(E_heavy, 1e-300) > (kH / kL if kL > 0 else math.inf))
    pos = r["pos"]; late = pos[:, 0] > 150; u = float(np.polyfit(pos[late, 0], pos[late, 1], 1)[0]); sx = np.gradient(K, DX); M = float(np.sum(sx * sx) * DX)
    return dict(eta=eta, A=A, phase=phase, mL=mL, mH=mH, dP_wall=dP, flux=r["flux"], balance_rel=abs(dP + r["flux"]) / max(abs(dP), 1e-12),
                FR=r["FR"], FL=r["FL"], spec_FR=PR, spec_FL=PL, spec_rel=max(abs(PR - r["FR"]) / max(abs(r["FR"]), 1e-12), abs(PL - r["FL"]) / max(abs(r["FL"]), 1e-12)),
                E_light=E_light, E_heavy=E_heavy, w_peak=wpk, band_fraction=band, kH_over_kL=kH / kL if kL > 0 else None,
                mono_predicts_toward_heavy=bool(mono_pred), measured_toward_heavy=bool(dP * heavy_dir > 0), dx_wall=float(pos[-1, 1] - r["x0"]),
                u_late=u, M=M, Mgu=M * u / math.sqrt(1 - u * u), accel_rel=abs(M * u / math.sqrt(1 - u * u) - r["P1"]) / max(abs(r["P1"]), 1e-12))


def packet_run(args):
    eta, side, om = args; x = np.arange(-LH, LH + DX / 2, DX); mL, mH, lightside = masses(eta)
    heavy_sign = +1 if lightside == "left" else -1                    # heavy region is x·heavy_sign > 0
    src = heavy_sign if side == "heavy" else -heavy_sign; m_src = mH if side == "heavy" else mL; m_oth = mL if side == "heavy" else mH
    k = math.sqrt(om * om - m_src**2); vg = k / om; x0 = 120.0 * src; w = 20.0; dirn = -src   # moves toward the wall
    env = 0.2 * np.exp(-(x - x0)**2 / (2 * w * w)); xi = k * (x - x0)
    s = kink_profile(x, eta) + env * np.cos(xi); v = (dirn * om) * env * np.sin(xi)
    tmax = min((120 - 25 + 4 * w) / vg + 160.0, 1200.0)
    r = simulate(eta, s, v, tmax)
    pos = r["pos"]; disp = float(pos[-1, 1] - r["x0"]); toward_light = -heavy_sign * disp
    # energy accounting through the planes: incoming crosses the source-side plane inward; reflected leaves through it; transmitted
    # leaves through the other plane.  Source plane = +25 if src > 0.  EL/ER are net outward energies.
    E_src_net = r["ER"] if src > 0 else r["EL"]; E_trans = r["EL"] if src > 0 else r["ER"]
    E_in = 0.5 * np.sum((v - 0)**2 * (np.abs(x) > 200)) * 0   # not used; incident energy measured from the initial packet below
    s0 = kink_profile(x, eta) + env * np.cos(xi); v0 = (dirn * om) * env * np.sin(xi); sx0 = np.gradient(s0, DX)
    far = (x * src > 40)
    Ein = float(np.sum((0.5 * v0**2 + 0.5 * sx0**2 + V(s0, eta))[far]) * DX)
    Eref = Ein + E_src_net                                             # E_src_net = −E_in + E_reflected
    R = Eref / Ein; T = E_trans / Ein
    kL = math.sqrt(max(om**2 - mL**2, 0)); kH = math.sqrt(max(om**2 - mH**2, 0))
    dP = r["P1"] - r["P0"]
    pred_dir = None
    if side == "heavy" and kH > 0: pred_dir = (1 - R) * kL - (1 + R) * kH   # >0 toward heavy (in units of E_in/ω)
    if side == "light": pred_dir = (1 + R) * kL - (1 - R) * kH
    return dict(eta=eta, side=side, omega=om, k_src=k, vg=vg, tmax=tmax, mL=mL, mH=mH, E_in=Ein, R=R, T=T, R_plus_T=R + T,
                dP_wall=dP, flux=r["flux"], balance_rel=abs(dP + r["flux"]) / max(abs(dP), 1e-12), disp=disp,
                disp_toward_light=float(toward_light), P_toward_light=float(-heavy_sign * dP),
                linear_prediction_toward_heavy=pred_dir, R_threshold_reversal=(kL - kH) / (kL + kH) if side == "heavy" else None,
                traj=pos[::20].tolist())


if __name__ == "__main__":
    out = dict(experiment="E257"); v = {}
    jobsA = [(eta, A, ph) for eta in (0.1, 0.3, 0.6) for A in (0.25, 0.5, 1.0, 2.0, 3.0) for ph in ("+A", "-A", "vel")]
    jobsC = []
    for eta in (0.1, 0.3, 0.6):
        mL, mH, _ = masses(eta)
        for om in sorted({round(mH + 0.08, 3), 1.8, 2.2, 2.6, 3.0}): jobsC.append((eta, "heavy", om))
        for om in sorted({round(0.5 * (mL + mH), 3), round(mH + 0.08, 3), 1.8, 2.2, 3.0}):
            if om > mL + 0.02: jobsC.append((eta, "light", om))
    with Pool(int(os.environ.get("NPROC", "2"))) as p:
        RA = p.map(free_run, jobsA, chunksize=1); print("free done", flush=True)
        RC = p.map(packet_run, jobsC, chunksize=1)
    for r in RA: print("A", r["eta"], r["A"], r["phase"], "bal", round(r["balance_rel"], 4), "spec", round(r["spec_rel"], 3), "band", round(r["band_fraction"], 2),
                       "heavy?", r["measured_toward_heavy"], r["mono_predicts_toward_heavy"], "acc", round(r["accel_rel"], 3), flush=True)
    for r in RC: print("C", r["eta"], r["side"], r["omega"], "R", round(r["R"], 4), "R+T", round(r["R_plus_T"], 4), "disp->L", round(r["disp_toward_light"], 4),
                       "bal", round(r["balance_rel"], 3), "pred>0=heavy", r["linear_prediction_toward_heavy"], flush=True)
    sig = [r for r in RA if abs(r["dP_wall"]) > 1e-6]
    v["E257a_balance"] = bool(all(r["balance_rel"] < 0.10 for r in sig))
    v["E257a_spectral"] = bool(all(r["spec_rel"] < 0.15 for r in sig))
    mono = [r for r in sig if r["band_fraction"] > 0.8]
    v["E257b"] = bool(len(mono) > 0 and all(r["mono_predicts_toward_heavy"] == r["measured_toward_heavy"] for r in mono)); v["E257b_n"] = len(mono)
    heavy = [r for r in RC if r["side"] == "heavy"]
    v["E257c_registered_prediction_all_heavy_side_reverse"] = bool(all(r["disp_toward_light"] > 0 for r in heavy))
    v["H37_5_supported"] = bool(any(r["disp_toward_light"] > 0.1 and r["balance_rel"] < 0.25 for r in RC))
    v["linear_bookkeeping_sign_agrees"] = bool(all((r["linear_prediction_toward_heavy"] > 0) == (r["disp_toward_light"] < 0) for r in RC if r["linear_prediction_toward_heavy"] is not None and abs(r["disp_toward_light"]) > 0.02))
    out.update(free=RA, packets=RC, verdict=v)
    print(json.dumps(v), flush=True)
    json.dump(out, open(os.path.join(ROOT, "DATA", "E257_recoil_reversal.json"), "w"), indent=1, default=float)
