#!/usr/bin/env python3
"""V09: perturbative robustness margin of one-particle DSNEC witnesses (scoping for the interacting-QED question).
Reduced one-particle kernel (Lemma 1 / CP084, unit-SD Gaussians in u, v, fixed transverse point; a-part only):
    K(a,a') = (a+a') sqrt(aa') exp(-(a-a')^2/2)  >= 0 pointwise.
If an interacting theory changes the kernel to K(1+eps) with |eps(p,p')| <= eta on the witness support, the
expectation of a witness f changes by at most eta * <|f|, K |f|>. So the witness stays negative whenever
    eta < R(f) := -<f,Kf> / <|f|,K|f|>.
R(f) is a crude, convention-free robustness margin. The script reports R for the CP084 two-bin vector and the
FNE-005 polynomial witness, and a numerical search for larger R over sampled profiles on a grid (NUMERICAL only;
the maximiser is not claimed optimal). Also: the per-packet negativity relative to the positive diagonal."""
import json, sys, numpy as np
from scipy import optimize
Kf = lambda a, b: (a + b) * np.sqrt(a * b) * np.exp(-(a - b)**2 / 2)
out = {}
# FNE-005 witness on a fine grid
n = 3000; lo, hi = 0.01, 1.25
x = np.linspace(lo, hi, n); h = x[1] - x[0]; wq = np.full(n, h); wq[[0, -1]] = h / 2
f = np.sqrt(x) * (1 - 11 * x / 4 + 67 * x**2 / 40); f /= np.sqrt(np.sum(wq * f * f))
K = Kf(x[:, None], x[None, :]) * wq[:, None] * wq[None, :]
A = f @ K @ f; Aabs = abs(f) @ K @ abs(f)
out['fne005'] = {'A': A, 'A_abs': Aabs, 'R': -A / Aabs}
# CP084 two-bin vector (3,-1)/sqrt10 with box envelopes on [.099,.101], [.299,.301]
def box_int(I, J, N=400):
    a = np.linspace(*I, N); b = np.linspace(*J, N)
    return np.trapezoid(np.trapezoid(Kf(a[:, None], b[None, :]), b, axis=1), a) / np.sqrt((I[1] - I[0]) * (J[1] - J[0]))
I1, I2 = (.099, .101), (.299, .301)
M = np.array([[box_int(I1, I1), box_int(I1, I2)], [box_int(I2, I1), box_int(I2, I2)]])
c = np.array([3, -1]) / np.sqrt(10)
out['cp084'] = {'expect_a_part': c @ M @ c, 'abs': abs(c) @ M @ abs(c), 'R': -(c @ M @ c) / (abs(c) @ M @ abs(c)),
                'lambda_min_a_part': float(np.linalg.eigvalsh(M)[0])}
# numerical search: maximise R over f on a grid on [0, L], several L
best = []
rng = np.random.default_rng(3)
for L in [0.6, 1.25, 2.5, 5.0]:
    m = 60; xs = np.linspace(1e-3, L, m); hh = xs[1] - xs[0]
    KK = Kf(xs[:, None], xs[None, :]) * hh * hh
    def negR(v):
        return (v @ KK @ v) / (abs(v) @ KK @ abs(v))
    bestL = (0, None)
    for trial in range(30):
        v0 = rng.normal(size=m)
        r = optimize.minimize(negR, v0, method='L-BFGS-B', options={'maxiter': 3000})
        if -r.fun > bestL[0]: bestL = (-r.fun, r.x)
    v = bestL[1]; nsign = int(np.sum(np.diff(np.sign(v[np.abs(v) > 1e-6 * np.abs(v).max()])) != 0))
    best.append({'L': L, 'R_best': bestL[0], 'sign_changes': nsign, 'expect_normalized': float((v @ KK @ v) / (v @ v * hh))})
out['search'] = best
print(json.dumps(out, indent=1, default=float)); json.dump(out, open(sys.argv[1], 'w'), indent=1, default=float)
