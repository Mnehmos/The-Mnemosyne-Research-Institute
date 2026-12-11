"""Audit free Dirac smearing integrals, widths and the optical normalization."""
import csv
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.special import k1
from scipy.constants import physical_constants
import sympy as s

u,v,a,k,m,kt=s.symbols('u v a k m kt',positive=True)
primitive=s.integrate((u-k)*k*(v-a/k),(k,a/v,u))
assert s.factor(primitive-v*u**3*(1-a/(u*v))**3/6)==0
kp=s.sqrt(m*m+kt*kt)/2
assert s.simplify(kp*kp-(m*m+kt*kt)/4)==0
# u,v below are dimensionless; z=(m^2/4)*sigma_plus*sigma_minus.
def bessel(z):
    return 4*quad(lambda w: w*w*(1-z/w)**3*k1(2*w),z,np.inf,
                  epsabs=1e-32,epsrel=2e-11)[0]
def direct(z):
    return 4*quad(lambda u:quad(lambda v:u**3*v*np.exp(-u*u-v*v)*(1-z/(u*v))**3,
                                z/u,np.inf,epsabs=1e-28,epsrel=1e-9)[0],
                  0,np.inf,epsabs=1e-28,epsrel=1e-9)[0]
assert abs(bessel(0)-1)<1e-12
root=lambda x: np.exp(-x*x/2)/(np.sqrt(2)*np.pi**.5)  # sigma=1; inverse transform
assert np.isclose(quad(lambda x:root(x)**2,-np.inf,np.inf)[0],1/(2*np.sqrt(np.pi)))
C=np.sqrt(2*np.pi)/(12*np.pi**2)
lp=physical_constants['Planck length'][0]
rows=[]
for y in [0,.25,.5,1,2,3,4]:
    z=y*y/2
    exact=bessel(z); independent=direct(z); printed=bessel(4*z)
    assert np.isclose(exact,independent,rtol=4e-8,atol=1e-27)
    rows.append([y,z,exact,independent,printed,exact/printed])
with Path(__file__).with_name('cp024_mass.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['m_times_geometric_rms_width','z','corrected_factor','direct_quadrature','printed_domain_factor','corrected_over_printed']);w.writerows(rows)
def gain(sp,sm,r,LN2,direction=1,h=1):
    return C*LN2*r/(sp*sp*sm)*h if direction==1 else C*LN2*r/(sm*sm*sp)*h
for R in [.01,.1,.5,1,2,10,100]:
    sp=np.sqrt(R); sm=1/sp
    ap=gain(sp,sm,1,1); am=gain(sp,sm,1,1,-1)
    assert np.isclose(ap*am,C*C)
    assert min(ap,am)<=C*(1+1e-12)
    # s_plus rescales by a, s_minus by 1/a, and the normalized k+ changes by 1/a.
    boost=1.7
    assert np.isclose(gain(boost*sp,sm/boost,1,1),ap/boost)
print('Kernel factor, Gaussian Parseval, two quadratures and boost checks passed.')
print('Optical coefficient',C)
print('r/ell_N threshold for both deficits 1 and equal widths .1 r:',np.sqrt(C/.1**3))
print('r=10 km, widths=1 km, N=1 bound:',gain(1000,1000,10000,lp*lp))
for row in rows: print(*row)
