"""Two independent static longitudinal response calculations and sharp bounds."""
import csv, sys
from math import asinh, log, log1p, sqrt, hypot, atanh, pi
import numpy as np
import scipy
from scipy.integrate import quad

def integrate(f, a, b, points=()):
    return quad(f, a, b, points=[x for x in sorted(set(points)) if a<x<b],
                epsabs=3e-12, epsrel=3e-12, limit=250)[0]

# Dimensionless kernel: multiplication by m²/pi² gives the stiffness.
def parameter(m, p, q, ref):
    mu=hypot(m,p)
    if not q:
        return log(ref/(mu+p))
    def f(x):
        t=x*(1-x)*q*q
        return log(ref/(mu+sqrt(p*p-t))) if t<p*p else log(ref/hypot(m,sqrt(t)))
    # Stable smaller root for x(1-x) q² = p².
    pts=(.5,)
    if 0<p and q>=2*p:
        pts=((2*(p/q)**2)/(1+sqrt(max(0,1-(2*p/q)**2))),)
    return 2*integrate(f, 0,.5,pts)

def direct(m,p,q,ref):
    vac=log(ref/m)-integrate(lambda x:log1p(x*(1-x)*(q/m)**2),0,.5)
    if not p:
        return vac
    if not q:
        return vac-asinh(p/m)
    def f(z):
        r=min(q,2*z)/max(q,2*z)
        return 0. if r==1 else z/hypot(z,m)*(2*atanh(r))/q
    return vac-integrate(f,0,p,(q/2,))

rows=[]
rng=np.random.default_rng(36014)
err=0.
for i in range(260):
    m,p0,ref=np.exp(rng.uniform(-4,4,3))
    p=0 if i%13==0 else p0
    qs=p0*np.array([0,1e-4,.03,.3,1,1.99,2,2.01,3,12,100])
    for q in qs:
        a,b=parameter(m,p,q,ref),direct(m,p,q,ref)
        e=abs(a-b)
        err=max(err,e)
        assert e < 3e-8, (m,p,q,ref,a,b,e)
        lower=log(ref/max(hypot(m,p)+p,hypot(m,q/2)))
        assert a>=lower-2e-11
        if p and q<=2*sqrt(2*p*(hypot(m,p)+p)):
            assert a>=parameter(m,p,0,ref)-2e-11
        rows.append(['identity_and_bounds',m,p,q,ref,a,b,lower,e])
print('Python',sys.version.split()[0],'NumPy',np.__version__,'SciPy',scipy.__version__)
print('parameter/direct evaluations:',len(rows),'max absolute difference',err)

def mixture(ml,ph,mh,q,ref_l,ref_h):
    return (ml**2*parameter(ml,ph,q,ref_l)+mh**2*parameter(mh,0,q,ref_h))/pi**2

for ml,p,mh in [(1,.2,2),(1,1/sqrt(3),2),(1,2,2),(.02,1.,3),(1.,7.,.02)]:
    slope=(hypot(ml,p)/p-2)/(12*pi**2)
    q=.001*min(ml,mh,p)
    measured=(mixture(ml,p,mh,q,ml,mh)-mixture(ml,p,mh,0,ml,mh))/q**2
    assert abs(slope-measured)<2e-7
    print('pair m_light,pF,m_empty',ml,p,mh,'predicted and measured q² slopes',slope,measured)
    rows.append(['mixture_slope',ml,p,q,mh,slope,measured,'',abs(slope-measured)])

# Explicit positive-stiffness softening witness with reference phi*=phi.
phi=2.
ml,p,mh=1.,2.,2.
for q in [0.,1.,2.,4.,8.]:
    total=4*phi**2+mixture(ml,p,mh,q,ml,mh)
    print('softening witness: q, full stiffness',q,total)
    rows.append(['pair_witness',ml,p,q,mh,total,'','',''])
assert 0<4*phi**2+mixture(ml,p,mh,1,ml,mh)<4*phi**2+mixture(ml,p,mh,0,ml,mh)

with open(sys.argv[1] if len(sys.argv)>1 else 'checks.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow(('test','mass','pF','q','ref_mass_or_empty_mass','parameter_or_expected','spectral_or_measured','lower_bound','abs_error'))
    w.writerows(rows)
