import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
s=json.load(open('screen.json'));p=json.load(open('result.json'));t=json.load(open('tail_result.json'));w=json.load(open('width_result.json'));l=json.load(open('local_result.json'))
r=[q for q in p['checks'] if 'new' in q]
best=max(r,key=lambda q:q['new']['0.24']['mean'])
a=l[0]['phase_peak'];b=best['new']['0.24']; near=min(r,key=lambda y:y['extrema']['F'])
assert len(p['checks'])==30 and len(r)==24
assert all(not (q['new']['0.24']['min']>1 and q['new']['0.24']['minrho']>=0) for q in r)
assert l[0]['intervals']==[] and l[0]['best_min_derivative']<0
fig,ax=plt.subplots(1,2,figsize=(9.2,2.6))
for d in (.06,.12,.24):
 g=sorted((q for q in s if q['floor']==0 and q['radius']==d),key=lambda q:q['cap'])
 ax[0].plot([q['cap'] for q in g],[q['exact_avg_upper'] for q in g],'o-',label=f'width {2*d:g}')
ax[0].set(xlabel='largest retained frequency',ylabel='maximum mean norm / threshold')
ax[0].axhline(1,color='gray',ls='--',lw=.8)
ax[0].legend(fontsize=7)
for j,q in enumerate(r):
 z=q['new']['0.24']
 ax[1].plot(q['extrema']['F'],z['mean'],'o',ms=3,color='tab:green' if z['minrho']>=0 else 'tab:red')
ax[1].plot(p['parent']['focus']['F'],p['parent']['stats']['mean'],'*',ms=8,label='CP241 parent')
ax[1].set(xscale='log',xlabel='minimum initial F (smaller = closer to trapping)',ylabel='mean across rebuilt width 0.48',ylim=(0,1.05))
ax[1].axhline(1,color='gray',ls='--',lw=.8)
ax[1].legend(fontsize=7,loc='upper right')
fig.tight_layout();fig.savefig('cp242.png',dpi=180)
tbl=[]
for kh in (36,48,60,72,96):
 row=next(z for z in next(k for k in t if k['kmax']==kh)['rows'] if z['radius']==.24 and z['quad']==160)
 tbl.append(f'| {kh} | {row["full"]:.8f} | {row["low"]:.8f} | {row["low_plus_tail_bound"]:.8f} |')
md=rf'''## 2. Fixed-geometry screen: width matters

The exact CP241 source reconstructs \(E=19.5\), a closest-to-trapping sphere at \(s=2.295535\), and \(F=2.9539232\times10^{{-4}}\). In the original reference basis, unrestricted positive frequencies up to 36 give a mean cap of **1.17095** on width 0.12 and **1.03658** on width 0.24, but **0.88803** on width 0.48. A near-point average can therefore clear the necessary norm threshold even when a broad interval cannot. The positive-density, broad-minimum certificate with sampled density constraints sharpens the width-0.48 bound to **0.82860** at cutoff 36 (or **0.79354** if frequencies below 0.6 are excluded). The short width 0.12 certificate remains above one at 1.06045, so the screen cannot discard it.

| Reference matrix basis cutoff | Direct full mean cap, width 0.48 | Low-frequency cap within the same matrix | Low cap + analytic tail |
|:--|--:|--:|--:|
{chr(10).join(tbl)}

The split edge is \(\Omega=36\); independent 80/160-node integration and separate dense evaluation check the result. At cutoff 96 the low subspace contains 412 modes and the whole positive sector has 1,100. The analytic tail term is 0.07447 using the numerical minimum mass 7.57621. The measured tail concentration norm squared is 0.05627. There is a margin below one even after adding the conservative tail within each tested common spectral decomposition. This remains a **frozen-reference** result. To certify all frequencies for the continuum operator would require a verified continuum low spectral projector and verified lower mass bound. Neither is assumed from this data.

An independent width scan at basis cutoff 72 places the reference-centered crossing of the direct mean norm cap near width **{w["0"]["full_width_cross"]:.4f}**; adding the conservative tail certifies the numerical cap is below one by width **{w["0"]["conservative_width_cross"]:.4f}**. Shifting the center by ±0.12 changes those crossing widths to {w["-0.12"]["full_width_cross"]:.4f}–{w["0.12"]["full_width_cross"]:.4f} and {min(w["-0.12"]["conservative_width_cross"],w["0.12"]["conservative_width_cross"]):.4f}–{max(w["-0.12"]["conservative_width_cross"],w["0.12"]["conservative_width_cross"]):.4f}, respectively. Those are tested roots on the stated profiles, not universal minimum shell widths.

## 3. Rebuilding the geometry

Five concentration seeds, both signs in the mixed cases, and 30 total trials; six hit an initial radius maximum and were rejected, 24 converged to an interior compactness minimum in the preparation solver. None cleared the broad norm-floor gate on its own reconstructed interval. The highest rebuilt mean across width 0.48 was **{b["mean"]:.3f}**, with minimum **{b["min"]:.3f}**, and its minimum \(F\) moved from the parent's 0.0002954 to **{best["extrema"]["F"]:.5f}**. The most compact rebuilt accepted example reached \(F={near["extrema"]["F"]:.6f}\), but its same-width mean was only **{near["new"]["0.24"]["mean"]:.3f}**. These are finite preparation trials, not proof of nonlinear optimality or globally ordinary density.

![Left: fixed geometry, cutoff and width. Right: rebuilt trials, including samples with a negative ordinary density somewhere in their measured tube (red).](cp242.png){{width=95%}}

**Important falsifier:** In the strongest rebuilt local peak, actual \(4\pi Q/m={a["ratio"]:.3f}\) at offset {a["offset"]:.3f}, at substantial distance from marginality (local F={a["F"]:.3f}) and with positive ordinary density there. The cross slope grows at {a["cross_derivative"]:.3f}, but the slope along its own family changes at {a["own_derivative"]:.3f}. The difference is \(2R_{{xx}}\), negative on that part of the slice. Independently rechecking 4,801 points and candidate sign intervals found **no simultaneous positive initial slope derivatives in that sampled neighborhood** for the three selected pure profiles. A ratio exceeding one at one location did not establish even simultaneous initial improvement, much less dynamical reversal. No new coupled evolution was run because the registered broad initial gate was not met.

**Next test.** Try a concentration objective that penalizes the actual \(2(-R_{{xx}})_+\) curvature cost from CP240, with density and compactness gates across the same finite region. Or derive a conditional bound for a family with a certified continuum low spectrum and mass floor. This is not an all-model obstruction, a claim about interacting or quantum matter, or a sustained-expansion result.
'''
Path('README.md').write_text(Path('THEORY.md').read_text()+'\n'+md)
