"""Figures for CLAUDE-GMI CP01."""
import json, os, sys, importlib.util
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__)); root = os.path.dirname(os.path.dirname(here))
FIG = os.path.join(root, 'FIGURES'); DATA = os.path.join(root, 'DATA')
os.makedirs(FIG, exist_ok=True)
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False})

# --- Fig 1: Memory Lambda(mu) for several k, threshold d, certified region ---
src = open(os.path.join(here, 'G02_memory_stationary.py')).read().split('# ---------- G02a closed form')[0]
ns = {}; exec(src, ns)
mus = np.linspace(0.005, 0.45, 120)
fig, ax = plt.subplots(figsize=(6.2, 3.8))
for k, col in [(0.9, '#1f77b4'), (0.96755, '#555555'), (1.0, '#d62728'), (1.2, '#9467bd')]:
    L = [ns['b'] + ns['a'] * ns['stationary'](m, k, nmom=2)['r'] for m in mus]
    ax.plot(mus, L, color=col, lw=1.6, label='k = %g' % k)
ax.axhline(1.3, color='k', ls='--', lw=1); ax.text(0.30, 1.305, 'loss rate d = 1.3', fontsize=9)
ax.set_xlabel('cross-production µ'); ax.set_ylabel('low-load growth Λ = b + a r')
ax.set_title('Memory model: persistence needs Λ > d. Exact exclusion certified for every k ≥ 0.968', fontsize=9)
ax.legend(frameon=False, fontsize=8); fig.tight_layout()
fig.savefig(os.path.join(FIG, 'G_CP01_fig1_memory_threshold.png'), dpi=160); plt.close(fig)

# --- Fig 2: Turning: transverse separation vs prediction ---
from scipy.integrate import solve_ivp
def rhs(tt, s, which):
    p, q, z1, z2, dp_, dq_, dz1, dz2 = s; r2 = p * p + q * q
    if which == 'A':
        Fp, Fq, B1, B2 = 2 * z1 * p, 2 * z1 * q, r2, 0.0
    else:
        Fp, Fq, B1, B2 = 2 * (z1 * p + z2 * q), 2 * (-z1 * q + z2 * p), p * p - q * q, 2 * p * q
    return [dp_, dq_, dz1, dz2, -p - 20 * r2 * p + Fp, -q - 20 * r2 * q + Fq, B1 - z1, B2 - z2]
ts = np.logspace(-2, 0.3, 80)
fig, ax = plt.subplots(figsize=(6.2, 3.6))
for lab, a0, v0, col in [('transverse launch', (0.3, 0), (0, 0.3), '#d62728'), ('radial launch (off-axis)', (0.3, 0.2), (0.15, 0.1), '#1f77b4')]:
    S = {w: solve_ivp(rhs, (0, ts[-1]), [*a0, 0, 0, *v0, 0, 0], args=(w,), method='DOP853', rtol=1e-13, atol=1e-16, dense_output=True) for w in 'AB'}
    dif = np.linalg.norm(S['B'].sol(ts)[:2] - S['A'].sol(ts)[:2], axis=0)
    ax.loglog(ts, np.maximum(dif, 1e-18), color=col, lw=1.6, label=lab)
ax.loglog(ts, 0.3 ** 2 * 0.3 * ts ** 5 / 15, 'k--', lw=1, label='A²V t⁵/15 (prediction)')
ax.set_xlabel('time t'); ax.set_ylabel('|x_B − x_A|'); ax.set_ylim(1e-18, 1)
ax.set_title('Turning: equal statics, separated only by a change of direction', fontsize=9)
ax.legend(frameon=False, fontsize=8); fig.tight_layout()
fig.savefig(os.path.join(FIG, 'G_CP01_fig2_turning_separation.png'), dpi=160); plt.close(fig)

# --- Fig 3: Maintenance finite N: exact tau vs bound ---
r = json.load(open(os.path.join(DATA, 'G03f_results.json')))['rows']
fig, ax = plt.subplots(figsize=(6.2, 3.6))
for case, col in [('rho=3>d=1', '#d62728'), ('rho=0.8<d=1', '#1f77b4')]:
    rr = [o for o in r if o['case'] == case and o['reliable']]
    N = [o['N'] for o in rr]
    ax.semilogy(N, [o['exact_tau'] for o in rr], 'o-', color=col, label='exact E[τ], ' + case.replace('rho', 'ρ'))
    ax.semilogy(N, [o['bound'] for o in rr], 's--', color=col, alpha=0.6, label='bound N/(d qᴺ), ' + case.replace('rho', 'ρ'))
ax.set_xlabel('sites N'); ax.set_ylabel('mean extinction time')
ax.set_title('Maintenance: finite-N extinction is certain; source bound holds but is loose', fontsize=9)
ax.legend(frameon=False, fontsize=7); fig.tight_layout()
fig.savefig(os.path.join(FIG, 'G_CP01_fig3_finiteN_extinction.png'), dpi=160); plt.close(fig)
print('figures written')
