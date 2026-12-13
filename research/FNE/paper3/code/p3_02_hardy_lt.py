#!/usr/bin/env python3
"""Paper III, P3-02: the Hardy-space Lieb-Thirring ratio R = Tr(mu D - Pi W Pi)^- / (int W^2 / (4 pi mu)), mu = 1.
Proven: R <= 3 (Rumin argument, THEOREMS_2D.md Lemma H1). Proven: liminf R >= 1 at strong coupling (Lemma H2).
Tested here: whether R <= 1 for all couplings (Hypothesis H-LT1).  b-grid on (0, B), midpoint rule.
W profiles: Gaussian, box (indicator of [-1,1]), Gaussian x (1 + cos 4u)/2 (nonnegative, two-scale)."""
import json, sys
import numpy as np
def ratio(What, I2, c, db=0.04):
    B = max(30.0, 2.5*c*What(np.array([0.0]))[0]/(2*np.pi)*1.3 + 15)
    b = np.arange(db/2, B, db)
    H = np.diag(b) - c*What(b[:,None]-b[None,:])*db/(2*np.pi)
    ev = np.linalg.eigvalsh(H)
    return float(-ev[ev<0].sum()/(c*c*I2/(4*np.pi))), float(ev.min()), B
g = lambda x: np.sqrt(2*np.pi)*np.exp(-x**2/2)                       # FT of exp(-u^2/2)
box = lambda x: 2*np.sinc(x/np.pi)                                    # FT of 1_[-1,1]
cosg = lambda x: 0.5*g(x) + 0.25*(g(x-4)+g(x+4))                      # FT of exp(-u^2/2)(1+cos4u)/2
I = {'gauss': np.sqrt(np.pi), 'box': 2.0, 'gauss_cos': np.sqrt(np.pi)*(0.25 + 0.125 + 0.125*np.exp(-16)*2/2 + 0.0)}
# exact int W^2 for gauss_cos: int e^{-u^2}(1+cos4u)^2/4 = (1/4)[sqrt(pi) + 2 sqrt(pi) e^{-4} + sqrt(pi)(1+e^{-16})/2]
I['gauss_cos'] = 0.25*np.sqrt(np.pi)*(1 + 2*np.exp(-4) + 0.5*(1+np.exp(-16)))
out = []
for name, Wh in [('gauss', g), ('box', box), ('gauss_cos', cosg)]:
    for c in [1.0, 3.0, 10.0, 30.0]:
        r, e0, B = ratio(Wh, I[name], c)
        out.append({'W': name, 'coupling': c, 'R': r, 'E0': e0, 'bmax': B}); print(out[-1], flush=True)
json.dump(out, open(sys.argv[1], 'w'), indent=1)
