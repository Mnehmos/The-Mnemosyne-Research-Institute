"""Symbolic FLRW Ward/optical identities and compact sampling checks."""
import csv
from pathlib import Path
import numpy as np
from scipy.integrate import quad
import sympy as s

t=s.symbols('t')
H=s.Function('H')(t)
R=6*(s.diff(H,t)+2*H**2)
Euler=24*H**2*(s.diff(H,t)+H**2)
def ward(rho,trace):
    return s.simplify(s.diff(rho,t)+4*H*rho+H*trace)
assert ward(6*H**4,-Euler)==0
assert ward(H*s.diff(R,t)+H**2*R-R**2/12,-s.diff(R,t,2)-3*H*s.diff(R,t))==0
eta=s.symbols('eta')
a=s.Function('a')(eta)
chi0=s.symbols('chi0')
for direction in [1,-1]:
    r=a*(chi0+direction*eta)
    affine=lambda v:s.diff(v,eta)/a**2
    assert s.simplify(affine(affine(r))/r-(s.diff(a,eta,2)/a**5-2*s.diff(a,eta)**2/a**6))==0
p=lambda x: np.exp(-1/(1-x*x)) if abs(x)<1 else 0.
normal=np.sqrt(quad(lambda x:p(x)**2,-1,1,epsabs=1e-13)[0])
g0=p(0)/normal
def quad_i(j):
    def ft(k):
        return 2*quad(lambda x:p(x)/normal,0,1,weight='cos',wvar=k,epsabs=1e-12)[0]
    return sum(quad(lambda k:k**j*ft(k)**2,lo,lo+20,epsabs=2e-11)[0] for lo in range(0,400,20))
def fft_i(j,n=65536,period=64):
    dx=period/n
    x=(np.arange(n)-n//2)*dx
    f=np.zeros(n)
    mask=abs(x)<1
    f[mask]=np.exp(-1/(1-x[mask]**2))/normal
    k=2*np.pi*np.fft.rfftfreq(n,dx)
    ft=np.fft.rfft(f)*dx
    return np.sum(k**j*abs(ft)**2)*(k[1]-k[0])
i1,i3=quad_i(1),quad_i(3)
assert abs(fft_i(1)/i1-1)<.003
assert abs(fft_i(3)/i3-1)<1e-5
coef=i1*i3/(3*np.pi**3*g0*g0)
rms=np.sqrt(quad(lambda x:x*x*(p(x)/normal)**2,-1,1,epsabs=1e-13)[0])
lx=ly=.5
x=np.linspace(-lx,lx,101)[:,None]
y=np.linspace(-ly,ly,101)[None,:]
am=((4-(x+y)/2)/4)**2 # dust-like scale factor in conformal time eta*=-4
radius=am*(10+(x-y)/2)
native=radius/am**4
compensated=am**4*10/radius
assert np.max(abs(native*compensated-10))<1e-12
aD=11/360
branch=np.sqrt(np.pi/(2*aD))
rows=[('compact_I1',i1),('compact_I3',i3),('compact_peak_g2',g0*g0),
      ('compact_optical_coefficient',coef),('compact_rms_over_halfwidth',rms),('compact_rms_optical_coefficient',coef*rms**3),('sample_native_weight_min_over_rstar',native.min()/10),
      ('sample_native_weight_max_over_rstar',native.max()/10),('anomaly_branch_fold_H_times_lN',branch)]
with Path(__file__).with_name('cp025_results.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['quantity','value']);w.writerows(rows)
for row in rows: print(*row)
