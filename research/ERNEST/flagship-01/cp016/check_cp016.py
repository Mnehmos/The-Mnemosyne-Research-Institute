"""Sharp homogeneous Dirac sampling bound, m=1. NumPy/SciPy."""
from pathlib import Path
import csv
import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import brentq
from scipy.integrate import simpson
from scipy.interpolate import CubicSpline
from math import pi,e
H=Path(__file__).resolve().parent

def hann(x):
    y=x/pi
    return np.sinc(y)+.5*np.sinc(y-1)+.5*np.sinc(y+1)
# x=2 E T, p=q/T, with composite panel to resolve Hann tail.
def system(T,kind,n,Q):
    rg,wg=roots_legendre(n)
    edges=np.arange(0,Q+.01,.5)
    q=((edges[:-1]+edges[1:])[:,None]/2+rg/4).ravel()
    p=q/T; E=np.sqrt(1+p*p)
    w=np.broadcast_to(wg/4, (len(edges)-1,n)).ravel()/T
    wt=(2/pi**2)*w*p*p  # includes common spin/pair factor 4
    x=2*T*E
    B=(p/(3*E))*np.abs(hann(x) if kind=='hann' else np.exp(-x*x/2))
    A=E+p*p/(3*E)
    def eval_at(lam):
        a=A+lam*E
        D=np.hypot(a,B)
        gap=-.5*B*B/(D+a)
        occ=B*B/(2*D*(D+a))
        rho=sum(wt*E*occ)
        dual=sum(wt*gap)
        stress=sum(wt*(A*occ-B*np.sqrt(occ*(1-occ))))
        return rho,dual,stress
    return eval_at
def bound(T,kind,cap=None,n=24,Q=128):
    q=system(T,kind,n,Q)
    ro,do,so=q(0)
    if cap is None or cap>=ro:
        return do,ro,0.
    hi=1.
    while q(hi)[0]>cap:hi*=2
    lam=brentq(lambda l:q(l)[0]-cap,0,hi,xtol=2e-12)
    rr,dd,ss=q(lam)
    assert abs(rr/cap-1)<2e-10
    assert abs((dd-lam*cap)-ss)<1e-11*abs(ss)
    return dd-lam*cap,rr,lam

rho=4.453171278526504e-8
cp=np.genfromtxt(H/'cp015_coherence.csv',delimiter=',',names=True)
spline=CubicSpline(cp['time_over_tau'],cp['exact_null_stress'])
rows=[]
for width in [.5,1,2,3]:
    T=width/2 # tau=1/2 at A=1
    u,ru,lu=bound(T,'hann')
    c,rc,l=bound(T,'hann',rho)
    c2,_,_=bound(T,'hann',rho,n=32,Q=256)
    assert abs(c2/c-1)<1e-6
    ts=np.linspace(13.4-width,13.4+width,1001)
    vv=spline(ts)
    avg=simpson(vv*(1+np.cos(pi*(ts-13.4)/width))/(2*width),x=ts)
    rect=simpson(vv,x=ts)/(2*width)
    assert avg>=c2
    rows.append((width,T,u,c2,l,avg,rect,avg/c2,(2*T)*rect))
with (H/'cp016_windows.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['halfwidth_in_pulse_tau','halfwidth_in_m_inv',
    'unconstrained_floor','energy_capped_floor','lambda','pulse_hann_average',
    'pulse_rectangular_average','fraction_of_sharp_capped_negative_floor','pulse_rectangular_integral']);w.writerows(rows)
grows=[]
for T in [.003,.01,.03,.1,.3,.5,1,2,3,4,8,10]:
    b,r,l=bound(T,'gaussian',Q=12)
    short=-1/(192*pi**2*T*T)
    long=-np.exp(-4*T*T)/(1536*pi**1.5*T**5)
    simple=-np.exp(-4*T*T)/(144*pi**2*T*T)
    assert b>=simple
    grows.append((T,b,r,b/short,b/long))
assert abs(grows[0][3]-1)<.001
assert abs(grows[-1][4]-1)<.04
with (H/'cp016_gaussian.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['mT','floor','energy_at_optimum','short_limit_ratio','long_limit_ratio']);w.writerows(grows)
print('Hann',*rows,sep='\n')
print('Gaussian',*grows,sep='\n')
