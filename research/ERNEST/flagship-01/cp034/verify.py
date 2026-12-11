"""Reproduce CP034 using NumPy, SciPy and SymPy."""
from pathlib import Path
import csv
import numpy as np
import sympy as s
from scipy.integrate import quad

t=s.symbols('t',positive=True)
p,u=s.symbols('p mu',positive=True)
a=s.Rational(1,8)/s.pi**2
fd=a*(p*s.sqrt(p*p+t*t)*(2*p*p+t*t)-t**4*s.log((p+s.sqrt(p*p+t*t))/t))
vac=-t**4*(s.log(t*t/(u*u))-s.Rational(3,2))/(16*s.pi**2)
assert s.expand_log(fd+vac,force=True).expand().coeff(s.log(t))==0
nodes, weights=np.polynomial.legendre.leggauss(96)
def moments(pf,m):
    p=pf[:,None]*(1+nodes)/2
    w=weights*pf[:,None]/(2*np.pi**2)
    E=np.hypot(p,m[:,None])
    I=np.sum(w*p*p/E,axis=1)
    f=np.sum(w*p*p*(E+p*p/E),axis=1)
    return I,f
rng=np.random.default_rng(3401)
mx=0
minsec=1
counts=0
for _ in range(1200):
    n=rng.integers(1,9)
    y=10**rng.uniform(-.7,.4,n)
    pf=10**rng.uniform(-.9,1.1,n)
    h=rng.uniform(.0001,.99)
    I,f=moments(pf,y*h/np.sqrt(2))
    lam=np.dot(y*y,I)/(2*(1-h*h))
    eps=np.sum(y**4)/(16*np.pi**2*lam)
    V=lam*(1-h*h)**2/4
    ratio=2*V/f.sum()
    assert ratio<=eps*(1+1e-12)
    mx=max(mx,ratio/eps)
    if eps<.1:
        counts+=1
        minsec=min(minsec,1-ratio)
    if _<15:
        for pi,mi,ff in zip(pf,y*h/np.sqrt(2),f):
            inv=lambda x: x*x*(np.hypot(x,mi)+x*x/np.hypot(x,mi))/np.pi**2
            assert np.isclose(quad(inv,0,pi,epsabs=1e-13,epsrel=1e-12)[0],ff,rtol=1e-10)
with Path(__file__).with_name('restoration.csv').open('w',newline='') as h:
    w=csv.writer(h)
    w.writerow('eps p_over_pc scalar_curvature_over_lambda_v2 twoV_over_matter_SEC normalized_total_SEC NEC_over_matter_SEC'.split())
    for eps in [.01,.1,.99,1.3,2.]:
        for r in [1.,1.02,1.2,2.]:
            lam=1/(16*np.pi**2*eps)
            pc=np.sqrt(4*np.pi**2*lam)
            I,f=moments(np.array([r*pc]),np.array([0.]))
            ratio=(lam/2)/f[0]
            assert abs(ratio-eps/r**4)<3e-14
            w.writerow([eps,r,r*r-1,ratio,1-ratio,2/3])
print(f'Fermion vacuum log cancels matter log; 1200 mixture stationary tests. Max ratio/epsilon={mx:.8f}; {counts} tests below epsilon=.1, min normalized SEC={minsec:.8f}.')
print('Restored branch verified exactly at epsilon/r^4; epsilon=1.3,r=1.02 gives negative SEC with positive NEC, outside small-loop diagnostic.')
