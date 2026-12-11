"""NBS-01 astrometric-channel injection/recovery on simulated Gaia-DR4-like epoch astrometry.

Model (deliberately simple, all approximations stated):
  * T = 5.5 yr baseline (DR4 = 66 months), N_VIS visibility periods, 2-3 field-of-view transits each,
    random scan angle per visit, 1-D along-scan (AL) measurements with Gaussian noise sigma (per transit).
  * Single-star model: 5 parameters (offsets, proper motions, parallax) in ecliptic-like coordinates.
  * Orbit model: circular Keplerian, 4 Thiele-Innes-like linear amplitudes at trial period P (9 params total).
  * Acceleration model: 5 + 2 quadratic terms (7 params), mirroring DR4 nss_acceleration_astro (7-param).
  * Detection statistic: dchi2_orb = chi2_5 - min_P chi2_9 over a period grid; dchi2_acc = chi2_5 - chi2_7.
  * Thresholds are set from NULL simulations (no signal), extrapolated to a per-source false-alarm
    probability FAP = 1e-6 (needed because ~3e6 Gaia sources lie within 200 pc).
White Gaussian noise only: real false positives are dominated by systematics (crowding, partially
resolved pairs, scan-angle artefacts), which this experiment does NOT model. See FP section of report.
Output: efficiency grid vs (alpha/sigma, P/T) written to CSV; nothing here is fitted to real Gaia data.
"""
import numpy as np, sys, json
from scipy import stats, optimize

rng = np.random.default_rng(20261211)
T = 5.5; N_VIS = 50

def epochs(rng):
    tv = np.sort(rng.uniform(0, T, N_VIS))
    t, psi = [], []
    for tt in tv:
        k = rng.integers(2, 4); ang = rng.uniform(0, np.pi)
        for j in range(k):
            t.append(tt + j * 0.07 / 365.25 * 24); psi.append(ang + rng.normal(0, 0.05))
    t = np.array(t) - T / 2; psi = np.array(psi)
    lam, beta = rng.uniform(0, 2 * np.pi), np.arcsin(rng.uniform(-1, 1))
    lamE = 2 * np.pi * t
    Pa, Pd = np.sin(lamE - lam), np.cos(lamE - lam) * np.sin(beta)
    s, c = np.sin(psi), np.cos(psi)
    D5 = np.column_stack([s, c, s * t, c * t, Pa * s + Pd * c])
    return t, s, c, D5

def orbit_cols(t, s, c, P):
    ph = 2 * np.pi * t / P
    X, Y = np.cos(ph), np.sin(ph)
    return np.column_stack([X * s, Y * s, X * c, Y * c])

def proj(D):
    Q, _ = np.linalg.qr(D); return Q

FREQS = np.arange(1 / (4 * T), 1 / (30 / 365.25), 1 / (5 * T))

def stats_for(Y, t, s, c, D5):
    Q5 = proj(D5); n5 = (Q5.T @ Y) ** 2; base = n5.sum(0)
    best = np.zeros(Y.shape[1]); bestP = np.zeros(Y.shape[1])
    for f in FREQS:
        Q = proj(np.column_stack([D5, orbit_cols(t, s, c, 1 / f)]))
        v = ((Q.T @ Y) ** 2).sum(0) - base
        m = v > best; best[m] = v[m]; bestP[m] = 1 / f
    Qa = proj(np.column_stack([D5, s * t * t / 2, c * t * t / 2]))
    acc = ((Qa.T @ Y) ** 2).sum(0) - base
    return best, bestP, acc

def signal(t, s, c, alpha, P, rng, n):
    cosi = rng.uniform(-1, 1, n); Om = rng.uniform(0, 2 * np.pi, n); ph0 = rng.uniform(0, 2 * np.pi, n)
    ph = 2 * np.pi * t[:, None] / P + ph0
    xo, yo = np.cos(ph), np.sin(ph) * cosi
    da = alpha * (xo * np.sin(Om) + yo * np.cos(Om)); dd = alpha * (xo * np.cos(Om) - yo * np.sin(Om))
    return da * s[:, None] + dd * c[:, None]

if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "inject_recover.csv"
    # ---- nulls (sigma = 1) ----
    nulls_o, nulls_a = [], []
    for g in range(20):
        t, s, c, D5 = epochs(rng)
        Y = rng.normal(0, 1, (len(t), 1000))
        b, _, a = stats_for(Y, t, s, c, D5); nulls_o.append(b); nulls_a.append(a)
    no, na = np.concatenate(nulls_o), np.concatenate(nulls_a)
    # tail model: FAP(x) = 1-(1-sf_chi2_4(x))^Neff, Neff fitted on 99th, 99.9th percentiles
    def neff_at(q):
        x = np.quantile(no, q); return np.log(q) / np.log1p(-stats.chi2.sf(x, 4))
    Neff = float(np.mean([neff_at(0.99), neff_at(0.999)]))
    thr_o = optimize.brentq(lambda x: 1 - (1 - stats.chi2.sf(x, 4)) ** Neff - 1e-6, 10, 400)
    thr_a = stats.chi2.isf(1e-6, 2)
    emp_fap_a = float(np.mean(na > stats.chi2.isf(1e-3, 2)))
    meta = dict(N_null=len(no), Neff=Neff, thr_orbit_dchi2=thr_o, thr_acc_dchi2=thr_a,
                null_acc_frac_above_isf1e3=emp_fap_a, n_freqs=len(FREQS),
                null_orbit_q999=float(np.quantile(no, 0.999)))
    print(json.dumps(meta, indent=1))
    # ---- injections ----
    rows = []
    A = [0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 30.0, 100.0]
    PT = [0.02, 0.05, 0.1, 0.3, 0.6, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 20.0]
    for pt in PT:
        for al in A:
            det_o = det_a = det_any = per_ok = 0; n = 0
            for g in range(4):
                t, s, c, D5 = epochs(rng)
                Y = signal(t, s, c, al, pt * T, rng, 150) + rng.normal(0, 1, (len(t), 150))
                b, bp, a = stats_for(Y, t, s, c, D5)
                do, da = b > thr_o, a > thr_a
                det_o += do.sum(); det_a += da.sum(); det_any += (do | da).sum(); n += len(b)
                per_ok += (do & (np.abs(np.log(bp / (pt * T))) < 0.1)).sum()
            rows.append((pt, al, det_o / n, det_a / n, det_any / n, per_ok / n))
            print(f"P/T={pt:5.2f} alpha/sigma={al:5.2f}  orbit={det_o/n:.2f} acc={det_a/n:.2f} any={det_any/n:.2f} P-recovered={per_ok/n:.2f}", flush=True)
    with open(out, "w") as f:
        f.write("# " + json.dumps(meta) + "\n")
        f.write("P_over_T,alpha_over_sigma_transit,eff_orbit,eff_accel,eff_any,eff_orbit_period_within_10pct\n")
        for r in rows: f.write(",".join(f"{x:.4g}" for x in r) + "\n")
