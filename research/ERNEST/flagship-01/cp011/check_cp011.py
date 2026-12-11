"""Check CP011 identities and thresholds. Dependencies: SymPy and SciPy."""
import csv
from pathlib import Path
from math import sqrt, log, log1p
from scipy.optimize import brentq
from scipy.integrate import quad
import sympy as S
HERE=Path(__file__).resolve().parent
x,s,v,q,r,H,p,w,A,L,g,k,C=S.symbols('x s v q r H p w A L g k C', real=True)
f1i=-x/(x+s)**2
f2i=S.diff(x**2/(x+s)**2/2,x)
f3i=S.diff(x**3/(x+s)**3/3,x)
last=S.diff(x*x/(x+s)**3,x)*8*s
f0i=x*(-x*x-6*s*x+15*s*s)/(x+s)**4
assert S.simplify(f1i+4*f3i+last-f0i)==0
y=S.symbols('y',positive=True)
f4=(1-y*y)*s+S.log(1+s)-y**4*S.log(1+s/y**2)-s*s*S.log((1+s)/(y*y+s))
assert S.simplify(S.diff(f4,s)-2*(1-y*y-s*S.log((1+s)/(y*y+s))))==0
# Stress from density rho=Z v^2/2+V, p=Z v^2/2-V in minimal sector.
u=S.symbols('u')
Z,V=S.Function('Z')(u),S.Function('V')(u)
E=Z*(q+3*H*v)+S.diff(Z,u)*v*v/2+S.diff(V,u)
drho=S.diff(Z,u)*v**3/2+Z*v*q+S.diff(V,u)*v
assert S.expand(drho+3*H*Z*v*v-E*v)==0
# Smooth H=0: second derivative of Friedmann constraint.
B=S.Function('B')(u)
assert S.simplify((6*g*g+3*g*w*w-S.diff(B,u)*q)
                  -(6*g*(g+w*w/2)-S.diff(B,u)*q))==0

def directly(u,y):
    s=u*u
    d,l=1+s,y*y+s
    f1=1/d-y*y/l-log(d/l)
    f3=(d**-3-y**6*l**-3)/3
    return f1+4*f3+8*s*(d**-3-y**4*l**-3)

def integrated(u,y):
    s=u*u
    def logx(t):
        from math import exp
        x=exp(t)
        return x*x*(-x*x-6*s*x+15*s*s)/(x+s)**4
    return quad(logx,2*log(y),0,epsabs=1e-12,epsrel=1e-12)[0]

maxerr=0
rows=[]
for y in [.000001,.0001,.01,.1,.5,.9]:
    c=sqrt(24)-3
    lo,hi=y/sqrt(c),1/sqrt(c)
    root=brentq(lambda u: directly(u,y),lo,hi,xtol=1e-14)
    root2=brentq(lambda u: integrated(u,y),lo,hi,xtol=1e-14)
    maxerr=max(maxerr,abs(root-root2))
    rows.append((y,lo,hi,root,root2,directly(.012,y),directly(.012,y)-integrated(.012,y)))
assert maxerr<1e-12
with (HERE/'cp011_thresholds.csv').open('w',newline='') as f:
    c=csv.writer(f);c.writerow(['y','proved_bracket_low','proved_bracket_high',
        'u_root_direct','u_root_quadrature','f0_at_u_0p012','quadrature_diff_at_0p012'])
    c.writerows(rows)
for row in rows: print(row)
print('Maximum independently computed threshold shift',maxerr)
# Both even-in-u terms and tree-linear mixed variation in Eq. (8).
Lambda=.1**.5
xi=.99999*2*3.141592653589793**2/Lambda**2
y=.01
print('published B_prime(0) in reduced Planck units',-Lambda**2*y/(4*xi))
