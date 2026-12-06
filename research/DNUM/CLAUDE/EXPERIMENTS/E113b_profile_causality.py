"""
CLAUDE-DNUM E113b (first pass) — causal-EOS diagnostic for the kappa_DEC counterexamples (PRS08 VO07A E113b).

REJECTION CRITERION (fixed before running): a configuration is flagged "not realisable by a causal barotropic EOS" if, along the
static profile, the profile-gradient sound speeds
    c_r^2 = (dp_r/dr)/(drho/dr),   c_t^2 = (dp_t/dr)/(drho/dr)
leave [0, 1] anywhere in the envelope, or a shell's surface EOS needs |dP/dsigma| > 1 under the barotropic reading of the
sequence of static shells (computed by varying the shell radius at fixed matched envelope, see below).
SCOPE / CAVEAT: the profile-gradient speed equals the adiabatic sound speed only for a barotropic, single-component EOS
p_r = p_r(rho). Anisotropic or multi-component matter (elastic solids, fields) can have non-barotropic profiles whose true
characteristic speeds differ; then the flag means "needs a non-barotropic material", not "acausal". This is a diagnostic,
not an inadmissibility proof. Shell EOS is not assessed here (needs a dynamical shell model; queued with E113a).
Cases: PRS08 closed form (E112d), the saturated constant-compactness optimum (E112e), the E104/E112c strict-interior certificate.
Output: DATA/E113b_profile_causality.json
"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def const_x_case(x, z0, lam, S, n=2001):
    one = 1 - x; b = np.sqrt(4 * lam * x * one); C = (x + z0 - b) / (x + z0 + b)
    s = np.linspace(0, S, n); E = np.exp(-b * s / one); z = b * (1 + C * E) / (1 - C * E) - x
    dz = 2 * lam * x - (x + z)**2 / (2 * one)
    # rho = x/(8 pi r^2): d rho/ds = -2 rho;  p_r = z/(8 pi r^2): d p_r/ds = (z' - 2 z)/(8 pi r^2);  p_t = lam rho
    cr2 = (dz - 2 * z) / (-2 * x); ct2 = np.full_like(s, lam)
    return s, cr2, ct2


def certificate_case():
    from E112c_einstein_tensor_check import profiles
    cert = [r for r in json.load(open(os.path.join(ROOT, "DATA", "E112c_einstein_tensor_check.json")))["rows"]
            if str(r["seed"]).startswith("3-cert")][0]
    sol, mats, S, *_ = profiles(cert["params"], "free")
    s = np.linspace(0, S, 4001); X, Z, _ = sol.sol(s)
    U, V = np.array([mats(si, zi) for si, zi in zip(s, Z)]).T
    rho, pr, pt = U * np.exp(-2 * s), Z * np.exp(-2 * s), V * np.exp(-2 * s)      # times 1/(8 pi), cancels in ratios
    dr, dpr, dpt = np.gradient(rho, s), np.gradient(pr, s), np.gradient(pt, s)
    return s, dpr / dr, dpt / dr


def summarise(name, s, cr2, ct2):
    bad = lambda c: float(np.mean((c < 0) | (c > 1)))
    return dict(case=name, cr2_min=float(cr2.min()), cr2_max=float(cr2.max()), ct2_min=float(ct2.min()), ct2_max=float(ct2.max()),
                fraction_of_envelope_cr2_outside_0_1=bad(cr2), fraction_ct2_outside_0_1=bad(ct2),
                flag_non_causal_barotropic=bool(bad(cr2) > 0 or bad(ct2) > 0))


if __name__ == "__main__":
    sat = json.load(open(os.path.join(ROOT, "DATA", "E112e_saturated_limit.json")))
    rows = [summarise("PRS08 closed form (x=0.889, z0=0.44, S=0.087, lam=0.99)", *const_x_case(0.889, 0.44, 0.99, 0.087)),
            summarise("E112e saturated optimum (lam=1)", *const_x_case(float(sat["x_star"]), float(sat["z0"]), 1.0, float(sat["S_star"]))),
            summarise("E112c strict-interior certificate (E104 free seed 3, backed off)", *certificate_case())]
    out = dict(experiment="E113b-first-pass", rows=rows,
               note="profile-gradient speeds; equal to adiabatic speeds only for a barotropic single-component EOS (see docstring)")
    print(json.dumps(out, indent=1))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E113b_profile_causality.json"), "w"), indent=1)
