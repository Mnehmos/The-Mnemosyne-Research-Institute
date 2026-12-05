"""
CLAUDE-DNUM E56 — Directive 17 item 6: gravitational information processing. Separates DELAY, MEMORY, COMMUNICATION, COMPUTATION.

A  Photon-ring echo train (eikonal, Schwarzschild; E48 validated the QNM side): each extra half-orbit delays by
   T_1/2 = pi 3 sqrt3 M (coordinate) and multiplies amplitude by g = exp(-pi) (Lyapunov exponent 1/(3 sqrt3 M) × T_1/2).
   Impulse response h = sum g^n delta(t - n T): a first-order IIR comb filter H(f) = 1/(1 - g e^{-2 pi i f T}).
   It is linear, time-invariant and passive => every operation it performs is a fixed linear convolution.
   Conventional reproduction: an optical ring/fibre loop with round-trip T and coupling g gives the same H(f).
   Compare loss per unit delay (dB per second): photon ring vs fibre (0.2 dB/km, verified-common figure, recalled) vs a
   high-finesse free-space cavity (R = 0.99999) vs simple free-space propagation to a distant mirror.
B  Memory: storage capacity = bandwidth × delay within a loss budget (e.g. 60 dB); retrieval impossible on demand (no
   random access, fixed schedule), single-pass to observers at fixed angles.
C  Communication: solar gravitational lens (SGL) on-axis gain G = 4 pi^2 r_s/lambda /(1 - exp(-4 pi^2 r_s/lambda)),
   r_s = 2GM/c^2; focal distance b^2/(2 r_s) for b = R_sun → 548 AU. Equivalent aperture D_eq = D_tel sqrt(G).
   Also for stellar/SMBH lenses (focal distance → near the hole). Literature for SGL gain: Turyshev & Toth (recalled form;
   numeric check here).
D  Computation: time dilation as relative speed-up (outside observer gets results D times faster than local clock work —
   no new transformations; information is delayed not created); linear passive optics cannot implement nonlinear gates.
Output: DATA/E56_gravitational_information_processing.json
"""
import json, os, platform
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G, c, Msun, AU, Rsun = 6.674e-11, 2.998e8, 1.989e30, 1.496e11, 6.957e8
out = dict(experiment="E56", python=platform.python_version())

g = np.exp(-np.pi); loss_db = -20 * np.log10(g)      # amplitude loss per half orbit
A = dict(g_per_half_orbit=g, loss_dB_per_half_orbit=loss_db)
for name, M in [("10 Msun", 10), ("4e6 Msun", 4e6), ("1e10 Msun", 1e10)]:
    tM = G * M * Msun / c**3
    T = np.pi * 3 * np.sqrt(3) * tM
    A[name] = dict(T_half_orbit_s=T, s_per_dB=T / loss_db, delay_for_60dB_s=60 / loss_db * T)
fibre_s_per_dB = (1 / 0.2) * 1e3 / (c / 1.468)         # 0.2 dB/km at 1550 nm, group index 1.468
cav_L = 1e3; R = 0.99999
cav_s_per_dB = (2 * cav_L / c) / (-10 * np.log10(R))
A["fibre_s_per_dB"] = fibre_s_per_dB
A["cavity_1km_R0.99999_s_per_dB"] = cav_s_per_dB
A["free_space_note"] = "free-space propagation to a mirror at distance d: delay 2d/c with diffraction loss only; for d = 1 AU, delay 1000 s"
# comb filter response check: numerical impulse response vs closed form
N = 4096; T_s = 32; h = np.zeros(N); h[::T_s] = g ** np.arange(N // T_s)
H_num = np.fft.rfft(h); f = np.fft.rfftfreq(N)
H_cf = 1 / (1 - g * np.exp(-2j * np.pi * f * T_s))
A["comb_filter_max_rel_error"] = float(np.max(np.abs(H_num - H_cf) / np.abs(H_cf)))
A["comb_peak_to_trough_dB"] = 20 * np.log10((1 + g) / (1 - g))
out["A_echo_delay"] = A

B = {}
for name in ["10 Msun", "4e6 Msun", "1e10 Msun"]:
    for bw in [1e6, 1e12]:
        B[f"{name}|B={bw:g}Hz"] = dict(bits_in_flight_60dB=bw * A[name]["delay_for_60dB_s"])
B["note"] = "Capacity is bandwidth × delay; access is a fixed schedule; the ring is a lossy delay line, not addressable memory."
out["B_memory"] = B

C = {}
for lam in [1e-6, 1e-3, 1e-1]:
    for name, M, b in [("Sun", 1.0, Rsun), ("10 Msun BH", 10.0, None), ("4e6 Msun BH", 4e6, None)]:
        rs = 2 * G * M * Msun / c**2
        x = 4 * np.pi**2 * rs / lam
        Gain = x / (-np.expm1(-x))
        row = dict(r_s_m=rs, gain=Gain, gain_dB=10 * np.log10(Gain), D_eq_for_1m_telescope_m=np.sqrt(Gain))
        if b is not None: row["focal_distance_AU"] = b * b / (2 * rs) / AU
        C[f"{name}|lambda={lam:g}m"] = row
out["C_lens_gain"] = C

out["D_classification"] = {
    "delay": "YES (passive, fixed, lossy: 27.3 dB per half orbit; conventional free-space or cavity delay matches it)",
    "memory": "NO addressable memory; a lossy delay line with fixed read-out schedule",
    "communication": "YES (lens gain ~1e11 at 1 um for the Sun) — a genuine advantage over equal-cost apertures is plausible but unproven; needs 548+ AU and coronal-noise handling",
    "computation": "NO new transformations: linear time-invariant passive filter (comb) + relative clock rate; reproducible by conventional optics; nonlinearity absent",
}
json.dump(out, open(os.path.join(ROOT, "DATA", "E56_gravitational_information_processing.json"), "w"), indent=1, default=float)
print(json.dumps(A, indent=1, default=float)); print(json.dumps(C, indent=1, default=float)); print(B)
