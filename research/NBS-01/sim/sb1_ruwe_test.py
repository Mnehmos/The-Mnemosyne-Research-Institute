"""Predicted single-star unit-weight error (RUWE proxy) for the six DR4 SB1 'massive companion' hits if
their published SB1 orbits were real and the companion dark (photocentre = visible star).
alpha_min = a1 sin i / d; true alpha = alpha_min / sin i with i isotropic; 5-parameter fit residuals with
the inject_recover epoch model; sigma per transit from pop_sim.sig_transit. RUWE proxy = sqrt(chi2/(N-5))."""
import numpy as np, sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from inject_recover import epochs, signal
from pop_sim import sig_transit
rng = np.random.default_rng(3)
cases = [("5151507061859194112", 22.7, 1.48, 15.5, 0.98), ("5623661750246455808", 2.9, 0.48, 15.6, 3.55),
         ("6649242903366012032", 373.4, 32.19, 14.3, 2.34), ("1310662119949532928", 66.1, 8.34, 15.7, 1.01),
         ("6105991972060330240", 95.5, 7.52, 14.7, 1.14), ("1935326183571324416", 3.7, 0.80, 15.4, 1.06)]
print("| source_id | alpha_min (mas) | sigma_t (mas) | predicted RUWE proxy: 5th / 50th pct | observed RUWE | P(pred <= obs) |")
print("|---|---|---|---|---|---|")
for sid, P, amin, G, ruwe in cases:
    sg = sig_transit(G); vals = []
    for k in range(20):
        t, s, c, D5 = epochs(rng)
        n = 200; cosi = rng.uniform(0, 1, n); sini = np.sqrt(1 - cosi**2)
        Y = np.zeros((len(t), n))
        for j in range(n):
            Y[:, j] = signal(t, s, c, amin/sini[j]/sg, P/365.25, rng, 1)[:, 0]
        Y += rng.normal(0, 1, Y.shape)
        Q, _ = np.linalg.qr(D5); R = Y - Q @ (Q.T @ Y)
        vals.extend(np.sqrt((R**2).sum(0)/(len(t)-5)))
    v = np.array(vals)
    print(f"| {sid} | {amin:.2f} | {sg:.2f} | {np.percentile(v,5):.1f} / {np.median(v):.1f} | {ruwe} | {np.mean(v <= ruwe):.3f} |")
