"""
CLAUDE-DNUM E76 — Directive 20 items 6 and 8.
A  Audit of every historical use of black-hole thermal capture coefficients (27π / 108π / 112π / Kerr 95.83π) against the
   E69 classification: projected cross-section (collimated) vs étendue (isotropic at T_inf) vs static-emitter supremum
   (local T). Each row records coefficient, temperature convention, time convention, and status.
B  E63/E71 observability extended with near-IR and optical all-sky surveys (2MASS J/Ks, WISE W1–W3, Gaia G). Limits and
   beams are RECALLED catalogue values (not re-verified this checkpoint): 2MASS J 15.8, Ks 14.3 mag (Vega; zero points
   1594 / 666.7 Jy), WISE W1 16.9, W2 15.95, W3 11.5 mag (309.5 / 171.8 / 31.67 Jy), Gaia G 20.7 (≈3229 Jy); beams 2.5″,
   6.1″, 6.4″, 6.5″, 0.2″. Synthetic radiators only: no extinction, no confusion, no stellar-contamination modelling.
Output: DATA/E76_thermal_audit_and_full_band.json
"""
import json, os, platform
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E76", python=platform.python_version())

# --- A: audit table (from a grep of CLAUDE/EXPERIMENTS and PREPRINTS/P01 for 27/108/112 pi)
out["A_audit"] = [
    dict(item="E02 etendue_thermo", coeff="27π area; 108π σT⁴ power", T="T at infinity, isotropic", status="consistent (origin of 108π)"),
    dict(item="E13 / E22 Kerr shadows", coeff="⟨A_shadow⟩ (27π at a=0); Class I = 4σT⁴⟨A⟩", T="T at infinity", status="consistent"),
    dict(item="E15 ballast lifecycle", coeff="108π", T="T at infinity", status="consistent"),
    dict(item="E28 sink check", coeff="112π", T="local emitter T (static supremum)", status="upper bound, 3.7 % above isotropic 108π; conclusions unchanged"),
    dict(item="E33 Fermi concealment", coeff="108π (Schw.), 301.0 = 95.83π (Kerr 0.998)", T="T at infinity", status="consistent"),
    dict(item="E38 concealment environments", coeff="4σT⁴·27π = 108π", T="T at infinity", status="consistent"),
    dict(item="E61 energy ledger", coeff="27π applied to isotropic heat", T="T at infinity", status="ERRATUM CL-100-ERR (×4)"),
    dict(item="E62 specialised networks", coeff="27π applied to isotropic heat", T="T at infinity", status="ERRATUM CL-100-ERR (qualitative unchanged)"),
    dict(item="E69 capture normalisation", coeff="27π / 108π / 112π / 95.83π", T="both, labelled", status="reference"),
    dict(item="E70 networks", coeff="108π", T="T at infinity", status="consistent"),
    dict(item="P01 v0.2", coeff="108π Class I + 4π Class II (static), Kerr 4σT⁴⟨A⟩", T="Killing-energy power, T of emitters as defined in P01", status="consistent with E69"),
]
out["A_conventions"] = dict(
    time="All coefficients are Killing-energy powers per unit distant (Killing) time; proper-time rates at the emitter are larger by 1/sqrt(1-2M/r).",
    temperature="108π uses T measured at infinity for radiation arriving isotropically from infinity; 112π is the supremum over static emitters with local temperature T_loc whose redshifted T_inf = T_loc sqrt(1-2M/r).",
    angular_momentum="Isotropic radiation carries zero net L; Kerr capture of isotropic radiation spins the hole down slightly (preferential capture of counter-rotating photons) — not quantified here (OQ-81).",
    killing_sign="Negative-Killing-energy channels exist only for emitters inside the ergoregion; they extract energy (Penrose) and are not heat-dump channels. Not computed this checkpoint.")

# --- B: full-band observability
h, c, kB, sig, pc = 6.62607015e-34, 2.99792458e8, 1.380649e-23, 5.670374e-8, 3.0857e16
Tcmb = 2.7255
mag = lambda m, zp: zp * 10**(-0.4 * m)
surveys = {"IRAS12": (12e-6, 0.4, 60), "IRAS25": (25e-6, 0.5, 60), "WISE22": (22e-6, 5.5e-3, 12),
           "IRAS60": (60e-6, 0.6, 90), "IRAS100": (100e-6, 1.0, 180), "AKARI90": (90e-6, 0.55, 39),
           "Planck857": (c / 857e9, 0.791, 276), "Planck545": (c / 545e9, 0.555, 282), "Planck353": (c / 353e9, 0.304, 288),
           "GaiaG": (0.64e-6, mag(20.7, 3229), 0.2), "2MASS_J": (1.235e-6, mag(15.8, 1594), 2.5),
           "2MASS_Ks": (2.159e-6, mag(14.3, 666.7), 2.5), "WISE_W1": (3.4e-6, mag(16.9, 309.5), 6.1),
           "WISE_W2": (4.6e-6, mag(15.95, 171.8), 6.4), "WISE_W3": (12e-6, mag(11.5, 31.67), 6.5)}
base = ["IRAS12", "IRAS25", "WISE22", "IRAS60", "IRAS100", "AKARI90", "Planck857", "Planck545", "Planck353"]
sets = {"E63 MIR+FIR+submm": base, "+NIR (2MASS, WISE W1-W3)": base + ["2MASS_J", "2MASS_Ks", "WISE_W1", "WISE_W2", "WISE_W3"],
        "+NIR+optical (Gaia G)": base + ["2MASS_J", "2MASS_Ks", "WISE_W1", "WISE_W2", "WISE_W3", "GaiaG"]}
def Bnu(nu, T): return 2 * h * nu**3 / c**2 / np.expm1(np.minimum(h * nu / (kB * T), 700))
def dmax(P, T, name, fplane=1.0):
    lam, S, beam = surveys[name]; nu = c / lam
    A = P / (sig * (T**4 - Tcmb**4)); Rs = np.sqrt(A / (4 * np.pi))
    Lnu = A * np.pi * max(Bnu(nu, T) - Bnu(nu, Tcmb), 0)
    if Lnu <= 0: return 0.0
    Sl = S * fplane * 1e-26; d = np.sqrt(Lnu / (4 * np.pi * Sl))
    if not d > 0: return 0.0
    for _ in range(60):
        f = max(1.0, 2 * Rs / d * 206265 / beam); dn = np.sqrt(Lnu / (4 * np.pi * Sl * f))
        if abs(dn - d) < 1e-7 * d: break
        d = dn
    return d / pc
Ts = np.geomspace(3.5, 3000, 160)
B = {}
for P in [1e26, 1e28]:
    for sname, mem in sets.items():
        dm = np.array([max(dmax(P, T, n) for n in mem) for T in Ts])
        band = (Ts > 5) & (Ts < 1000); ib = int(np.argmin(np.where(band, dm, np.inf)))
        ig = int(np.argmin(np.where(Ts > 5, dm, np.inf)))
        loc = [i for i in range(1, len(Ts) - 1) if dm[i] < dm[i - 1] and dm[i] < dm[i + 1]]
        B[f"P={P:g}|{sname}"] = dict(T_opt_le1000=Ts[ib], d_at_opt_pc=dm[ib], T_global=Ts[ig], d_global_pc=dm[ig],
                                     local_minima_K=[float(Ts[i]) for i in loc], d_300K_pc=float(np.interp(300, Ts, dm)),
                                     d_3000K_pc=float(dm[-1]), dominant_survey_at_3000K=max(mem, key=lambda n: dmax(P, 3000.0, n)),
                                     curve_pc=dm.tolist())
out["T_grid"] = Ts.tolist(); out["B_full_band"] = B
out["B_note"] = ("Adding NIR/optical removes the E63 'global minimum at 3000 K' artefact: hot radiators are then the MOST "
                 "visible. The ~29 K sub-mm/FIR gap remains a local minimum. Synthetic; extinction and confusion ignored.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E76_thermal_audit_and_full_band.json"), "w"), indent=1, default=float)
for k, v in B.items(): print(k, {q: (f"{w:.4g}" if isinstance(w, float) else w) for q, w in v.items() if q != "curve_pc"})
