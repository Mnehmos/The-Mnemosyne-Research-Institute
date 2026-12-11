"""CP033 symbolic and independent parameter checks; python verify.py."""
from fractions import Fraction
from math import pi, sqrt
from pathlib import Path
import csv
import numpy as np
import sympy as S

# Left-Weyl anomaly sum from (q_L,-q_R).
charges=[(-1,1),(1,-1)]
cubic=[l**3-r**3 for l,r in charges]
mixed=[l-r for l,r in charges]
assert cubic==[-2,2] and mixed==[-2,2]
assert all(-l+r+qphi==0 for (l,r),qphi in zip(charges,[-2,2]))
g,v,y,lam,G,N,C,mh=S.symbols('g v y lambda G N cutoff m_h',positive=True)
M=2*g*v
m=y*v/S.sqrt(2)
assert S.simplify(2*g*m/M-y/S.sqrt(2))==0
assert S.simplify((v*S.sqrt(8*S.pi*G)).subs(v,1/S.sqrt(12*S.pi*G))-S.sqrt(S.Rational(2,3)))==0
h,B=S.symbols('h B',real=True)
L=-mh**2*h**2/2-h*B/S.sqrt(2)
hh=S.solve(S.diff(L,h),h)[0]
assert S.simplify(L.subs(h,hh)-B**2/(4*mh**2))==0
zeta=S.symbols('zeta',positive=True)
r,R=S.symbols('r_mirror r_vector',positive=True)
zp=S.Rational(9,20)*S.pi
em=(3*zeta*r*r/(2*S.pi))
eg=(3*zeta*R*R/(16*S.pi))
assert S.simplify(em.subs(zeta,zp)-S.Rational(27,40)*r*r)==0
assert S.simplify(eg.subs(zeta,zp)-S.Rational(27,320)*R*R)==0
eps=Fraction(1,10)
assert eps<Fraction(27,40)
# Reconstruct numerical couplings from masses with fixed matching; compare scaled formula.
rng=np.random.default_rng(3301)
maxerr=0
for _ in range(1000):
    N=int(rng.integers(1,10**6))
    z=10.**rng.uniform(-5,1)
    r,R=10.**rng.uniform(-2,2,size=2)
    G=10.**rng.uniform(-3,3)
    v0=1/sqrt(12*pi*G)
    C=sqrt(z/(N*G))
    y0=sqrt(2)*r*C/v0
    g0=R*C/(2*v0)
    direct=np.array([N*y0*y0/(16*pi*pi),N*g0*g0/(16*pi*pi)])
    formula=np.array([3*z*r*r/(2*pi),3*z*R*R/(16*pi)])
    maxerr=max(maxerr,max(abs(direct/formula-1)))
assert maxerr<2e-14
with Path(__file__).with_name('hierarchy.csv').open('w',newline='') as handle:
    w=csv.writer(handle)
    w.writerow('mirror_ratio vector_ratio mirror_loop_at_Pauli_gate vector_loop_at_Pauli_gate max_zeta_at_mirror_loop_point1'.split())
    for r,R in [(1,.2),(1,2),(2,4),(3,6),(10,10)]:
        w.writerow([r,R,27*r*r/40,27*R*R/320,2*pi*.1/(3*r*r)])
print(f'Anomaly, Yukawa, tree matching and hierarchy checks passed; max relative parameter discrepancy {maxerr:.3g}.')
print(f'CP031 gate zeta={9*pi/20:.9g}; mirror loop at least .675 for ratio >=1; with loop ≤.1, zeta ≤ {pi/15:.9g}.')
