"""
CLAUDE-DNUM E232 supplementary (REPORTED, post hoc, after E232 showed selection without bulk radiation).
Candidate mechanism (new hypothesis H35-1b): excitations localised on the walls (shape modes, left untouched by the bulk sink)
emit radiation asymmetrically (the light side opens at m_L < m_H), and the recoil pushes walls into the heavier vacuum.
Diagnostic only: bound-state spectrum of -d²/dx² + U(x), U = V''(s_kink), final DEG potential (eta = 0.3), and which emission
channels (ω, 2ω) are open on each side. No verdict; motivates OQ-145.
Output: merged into DATA/E232_radiation_only_removal.json under "bound_modes".
"""
import json, os, math, sys
import numpy as np
from scipy.linalg import eigh_tridiagonal
sys.path.insert(0, os.path.dirname(__file__))
import E232_radiation_only_removal as E
ROOT = E.ROOT
LAM, VEV, eta = E.LAM, E.VEV, E.ETA0
x = np.linspace(-40, 40, 16001); dx = x[1] - x[0]
s = E.kink_profile(x, eta)
V = lambda s: LAM / 4 * (s * s - VEV**2)**2 * (1 + eta * np.tanh(s / VEV)**3)
h = 1e-3; U = (V(s + h) - 2 * V(s) + V(s - h)) / h**2
w, vec = eigh_tridiagonal(2 / dx**2 + U, -np.ones(x.size - 1) / dx**2, select="i", select_range=(0, 5))
mL2 = 2 * LAM * VEV**2 * (1 - eta * math.tanh(1)**3); mH2 = 2 * LAM * VEV**2 * (1 + eta * math.tanh(1)**3)
modes = [dict(w2=float(a), omega=float(math.sqrt(max(a, 0))), bound=bool(a < mL2), omega_open_light=bool(a > mL2), omega_open_heavy=bool(a > mH2),
              two_omega_open_light=bool(4 * a > mL2), two_omega_open_heavy=bool(4 * a > mH2)) for a in w]
fn = os.path.join(ROOT, "DATA", "E232_radiation_only_removal.json"); out = json.load(open(fn))
out["bound_modes"] = dict(mL2=mL2, mH2=mH2, modes=modes, note="w2 ~ 0 is the translation mode; bound modes with mL2 < 4w2 radiate at 2ω "
                         "into both sides (both open); with only one channel open at ω (mL < ω < mH) emission is one-sided (light side)")
json.dump(out, open(fn, "w"), indent=1); print(json.dumps(out["bound_modes"], indent=0))
