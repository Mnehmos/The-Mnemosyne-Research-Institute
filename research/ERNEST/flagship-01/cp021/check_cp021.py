"""Regulator/shear audit; Python 3, NumPy. All quantities in benchmark units."""
import csv
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss

m,mu,L,delta0=.65,1.18,2.65,.08
kf=np.sqrt(mu*mu-m*m)
def evaluate(zeta,delta,n,mode,term='omega'):
    up,wu=leggauss(n//2)
    xp,wx=leggauss(n)
    u=(1+up[:,None])/2
    wu=wu[:,None]/2
    q=1-3*u*u
    e=np.sqrt(np.exp(2*zeta)*(1-u*u)+np.exp(-4*zeta)*u*u)
    phys=mode=='physical'
    if phys:
        hi=L/e
    else:
        hi=np.full_like(e,L)
    split=np.minimum(hi,kf/e)
    costs=0.
    for a,b in [(0.,split),(split,hi)]:
        r=(b+a)/2+(b-a)*xp[None,:]/2
        w=(b-a)*wx[None,:]/2*wu
        k=e*r
        costheta=np.exp(-2*zeta)*u/e
        Ek=np.hypot(k,m)
        gapshape=(1-m*m/Ek**2)*(1-costheta**2)
        xi=Ek-mu
        quas=np.sqrt(xi*xi+delta*delta*gapshape)
        diff=delta*delta*gapshape/(quas+abs(xi))
        regarg=k if phys else r
        R=(1-(regarg/L)**2)**2
        if term=='stationarity':
            val=R*gapshape/(2*quas)
        elif term=='artifact':
            # frozen minus physical, for fixed physical delta; evaluate at zeta=0.
            val=diff*(-4*(r/L)**2*(1-(r/L)**2))*q
        else:
            val=R*diff
        costs+=np.sum(w*r*r*val)/(2*np.pi**2)
    return costs

out=[]
for n in (48,96,192):
    invg=evaluate(0,delta0,n,'physical','stationarity')
    artifact=evaluate(0,delta0,n,'physical','artifact')
    fixedamp=lambda s,d: d*d*invg-evaluate(s,d,n,'physical')
    for h in (1e-3,3e-4,1e-4):
        def slope(mode,amp,coord):
            def f(s):
                d=amp*np.exp(2*s) if coord else amp
                return d*d*invg-evaluate(s,d,n,mode)
            return (f(h)-f(-h))/(2*h)
        correct=slope('physical',delta0,True)
        covfixed=slope('physical',delta0,False)
        frozen=slope('frozen',delta0,True)
        d=.12
        off=slope('physical',d,True)
        amp_derivative=4*d*d*(invg-evaluate(0,d,n,'physical','stationarity'))
        assert abs(correct)<3e-9 and abs(covfixed)<2e-9
        assert abs(off-amp_derivative)<5e-9
        assert abs(frozen-artifact)<5e-9
        assert abs(artifact)>1e-6
        if n==192 and h==1e-4:
            assert max(abs(correct),abs(covfixed))<1e-11
            assert max(abs(off-amp_derivative),abs(frozen-artifact))<4e-11
        out.append([n,h,invg,correct,covfixed,frozen,artifact,off,amp_derivative])
with Path(__file__).with_name('cp021_results.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['radial_order','step','inverse_g','physical_stationary_slope','physical_fixed_amplitude','frozen_stationary_slope','artifact_identity','physical_offshell_slope','offshell_identity']);w.writerows(out)
print(out[-1])
