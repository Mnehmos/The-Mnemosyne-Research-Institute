"""
CLAUDE-DNUM E119 (part 1) — backreaction and anisotropy consistency of the E109 bounce transfer (PRS07 VO07 E119, critical;
PRS08/PRS09 priority).

E109 prescribes the backgrounds a(t) = (1 + (t/w)^2)^(p/2) and evolves test modes (massless, minimally coupled scalar or one
tensor polarisation) on them. It never asks whether the produced quanta, or the anisotropy a real contracting universe carries,
destroy that background. This experiment asks both.

REJECTION CRITERIA (fixed before running):
 R1 energy backreaction. The linear transfer is self-consistent only if rho_pert/rho_bg < 0.01 throughout the out-region for
    a bounce width w no smaller than 10 t_P (a bounce that needs w < 10 t_P is outside any semiclassical description).
    rho_pert counts only sub-Hubble modes (k > aH); super-Hubble modes carry no particle interpretation. rho_bg = 3H^2/(8 pi)
    (G = hbar = c = 1). The low-k spectrum is extrapolated below the E109 grid by its fitted power law, which is exact for the
    power-law asymptotics.
 R2 anisotropy (BKL) growth. In a Bianchi-I contracting phase the shear density grows as a^-6 against rho_bg ∝ a^-3(1+w_eos).
    The model is flagged "requires fine-tuned isotropy" if Omega_shear grows by > 1e4 from the start of the E109 window
    (|t| = 2000 w) to the bounce. For a physical contraction starting at macroscopic scale the factor is far larger; that is
    reported as a function of the initial scale factor ratio.
 R3 information content (from E109 C, restated with the limits found here): what survives backreaction-safe parameters.
Scope: test fields on prescribed backgrounds; no metric (zeta) perturbations of a sourced bounce; no loop corrections;
non-Gaussianity and decoherence are NOT computed (see C).
Output: DATA/E119_bounce_backreaction.json
"""
import json, os
import numpy as np
from scipy.integrate import quad
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
e109 = json.load(open(os.path.join(ROOT, "DATA", "E109_inheritance_inverse_problem.json")))["A_asymptotic"]
MODELS = {"S": (1.0, 1 / 3), "W": (3.0, 1 / 3), "R": (1.0, 1 / 2), "M": (1.0, 2 / 3), "X": (1.0, None)}   # X: stiff in, rad out
P_OUT = {"S": 1 / 3, "W": 1 / 3, "R": 1 / 2, "M": 2 / 3, "X": 1 / 2}
P_IN = {"S": 1 / 3, "W": 1 / 3, "R": 1 / 2, "M": 2 / 3, "X": 1 / 3}
G_DOF = 2                                     # tensor: two polarisations (a single scalar is half of this)


def spectrum(name):
    rows = e109[name]["rows"]; k = np.array([r["k"] for r in rows]); b2 = np.array([r["beta2"] for r in rows])
    slope = np.polyfit(np.log(k[:3]), np.log(b2[:3]), 1)[0]          # low-k power law beta2 ∝ k^slope
    def beta2(q):
        if q < k[0]: return b2[0] * (q / k[0])**slope
        if q > k[-1]: return 0.0                                     # UV: already < 1e-15
        return float(np.exp(np.interp(np.log(q), np.log(k), np.log(np.maximum(b2, 1e-300)))))
    return beta2, float(slope), k


def ratio_curve(name):
    w, _ = MODELS[name]; p = P_OUT[name]; beta2, slope, k = spectrum(name)
    ts = np.logspace(1, 6, 26) * w
    out = []
    for t in ts:
        a = (1 + (t / w)**2)**(p / 2); H = p * t / (w**2 + t**2)
        kh = a * H                                                   # comoving Hubble wavenumber (units 1/w)
        J = 0.0
        if kh < k[0]:                                                # analytic power-law piece from kh to k0
            s4 = slope + 4
            J += beta2(k[0]) * k[0]**4 / s4 * (1 - (kh / k[0])**s4) if abs(s4) > 1e-9 else beta2(k[0]) * k[0]**4 * np.log(k[0] / kh)
        lo = max(kh, k[0])
        J += quad(lambda q: q**3 * beta2(q), lo, k[-1], limit=400)[0]
        # R * W^2 with W = w / t_P :  rho_pert = g J/(2 pi^2 a^4 w^4),  rho_bg = 3 H^2/(8 pi w^2) (H here in 1/w)
        out.append(float(G_DOF * J / (2 * np.pi**2 * a**4) / (3 * (H * w)**2 / (8 * np.pi)) / w**2))
    grow = out[-1] / out[0] > 10
    # interpretation aid (does not change the pre-set verdict): near-bounce value and, for growing ratios, the time at which a
    # W = 10 bounce reaches R = 0.01 (power-law fit of the curve)
    sl = np.polyfit(np.log(ts[-10:]), np.log(out[-10:]), 1)
    t_cross = float(np.exp((np.log(0.01 * 100) - sl[1]) / sl[0])) if grow else None
    return dict(t_over_w=ts.tolist(), R_times_W2=out, low_k_slope=slope, max_R_times_W2=max(out),
                W_min_for_R_below_0p01=float(np.sqrt(max(out) / 0.01)), R_times_W2_at_t_10w=out[0],
                ratio_grows_with_time=bool(grow), late_time_power=float(sl[0]) if grow else 0.0,
                t_over_w_where_R_reaches_0p01_for_W10=t_cross)


def shear_growth(name, T=2000.0):
    p = P_IN[name]; w_eos = 2 / (3 * p) - 1                         # a ∝ t^p  <=>  w_eos = 2/(3p) - 1
    a_i = (1 + T**2)**(p / 2)                                        # a at start of the E109 window (a(bounce) = 1)
    expo = 6 - 3 * (1 + w_eos)                                       # Omega_shear ∝ a^-expo
    return dict(w_eos=w_eos, omega_shear_scales_as=f"a^-{expo:.3g}", growth_over_E109_window=float(a_i**expo),
                growth_per_e_fold_of_contraction=float(np.exp(expo)),
                flag_finetuned_isotropy=bool(a_i**expo > 1e4))


if __name__ == "__main__":
    A = {n: ratio_curve(n) for n in MODELS}
    B = {n: shear_growth(n) for n in MODELS}
    for n in MODELS:
        print(n, "slope", round(A[n]["low_k_slope"], 3), "max R*W^2", f"{A[n]['max_R_times_W2']:.3g}", "W_min",
              f"{A[n]['W_min_for_R_below_0p01']:.3g}", "| shear", B[n]["omega_shear_scales_as"], f"{B[n]['growth_over_E109_window']:.3g}")
    R1 = {n: ("pass" if A[n]["W_min_for_R_below_0p01"] <= 10 else "fail") for n in MODELS}
    R2 = {n: ("flag: requires fine-tuned isotropy" if B[n]["flag_finetuned_isotropy"] else
              ("marginal (shear tracks background)" if abs(B[n]["growth_over_E109_window"] - 1) < 1e-9 else "pass")) for n in MODELS}
    R1_note = ("S and W fail R1 only through late-time takeover: their out-phase is stiff (rho_bg ∝ a^-6) and the produced "
               "radiation (∝ a^-4) must eventually dominate for ANY bounce width; near the bounce R*W^2 is <= 1. The failure is of "
               "the prescribed stiff out-background, not of the bounce; a physical model must hand over to radiation (as model X does).")
    C = dict(
        nonlinear_correlations="Linear symplectic transfer of a Gaussian (vacuum or thermal) state yields a Gaussian state; three-point "
        "functions vanish without interactions. Any non-Gaussian inheritance signal requires a specified cubic coupling; none is "
        "specified in E109, so E119's 'nonlinear correlations' item is not computable until the principal fixes the interaction.",
        coherence="The out-state is a two-mode squeezed state with squeezing r_k = asinh|beta_k|; model M's low-k modes reach r ~ 9-10 "
        "(|beta|^2 ~ 3e7). Phase coherence (E109's 'coherent phase' observable) survives only if decoherence by environment "
        "couplings is slower than re-entry; no environment is modelled here, so survival is untested (not assumed).",
        scalar_tensor="In Bianchi-I the shear couples scalar and tensor sectors at order sigma/H; R2 bounds how large that can be.")
    # D: power-law contraction a ∝ |t|^p. Mode index nu_in = |alpha - 1/2|, alpha = p/(1-p): the contracting phase alone gives
    # |beta|^2 ∝ k^(-2 nu_in) at low k (times the out-phase factor). Shear: Omega_sigma ∝ a^-(6 - 2/p).
    ps = np.linspace(0.02, 0.95, 94)
    nu = np.abs(ps / (1 - ps) - 0.5); sh = 6 - 2 / ps
    D = dict(p=ps.tolist(), two_nu_in=(2 * nu).tolist(), shear_exponent=sh.tolist(),
             max_two_nu_in_with_shear_nongrowing=float((2 * nu)[sh <= 1e-12].max()),
             statement="For power-law contraction, anisotropy does not grow iff p <= 1/3 (w_eos >= 1); there 2 nu_in = 1 - 2p/(1-p) "
                       "<= 1. Scale-invariant IR amplification (2 nu_in = 3) requires p = 2/3 (matter contraction), where Omega_shear "
                       "grows as a^-3. Within this class, strong inheritance amplification and isotropic stability exclude each other. "
                       "Likely known (matter-bounce anisotropy problem; ekpyrotic w > 1 cure); prior art unread.")
    out = dict(experiment="E119-part1", D_amplification_vs_isotropy=D, G_DOF=G_DOF, A_energy_backreaction=A, B_shear=B, R1_verdict=R1, R1_note=R1_note, R2_verdict=R2, C_statements=C)
    json.dump(out, open(os.path.join(ROOT, "DATA", "E119_bounce_backreaction.json"), "w"), indent=1)
    print(json.dumps(dict(R1=R1, R2=R2), indent=1))
