"""CP042: fixed-number mechanical strain vs complete equilibrium stress."""
import csv,sys
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from math import pi,sqrt,hypot,log,exp

def z_of(p,m):
    return sqrt(max((p-m)*(p+m),0))

def band_integral(fn,low,high,m):
    if high<=max(low,m): return 0.
    return quad(lambda z:fn(z,hypot(z,m)),z_of(max(low,m),m),z_of(high,m),
                epsabs=1e-12,epsrel=1e-12)[0]

def medium(b,u,m):
    O=n=Ob=pz=0.
    for sign in (-1,1):
        c0=-sign*b
        lo=max(m,c0-u);hi=c0+u
        for l,h in ((lo,min(c0,hi)),(max(lo,c0),hi)):
            def c(s):return s-c0
            def d(s):return max(0,u-abs(c(s)))
            O-=band_integral(lambda z,s:d(s)**2*(u+2*abs(c(s)))/6,l,h,m)/(2*pi*pi)
            n+=band_integral(lambda z,s:d(s)*(u+abs(c(s)))/2,l,h,m)/(2*pi*pi)
            Ob+=band_integral(lambda z,s:sign*c(s)*d(s),l,h,m)/(2*pi*pi)
            pz+=band_integral(lambda z,s:z*z*c(s)*d(s)/s,l,h,m)/(2*pi*pi)
    return O,n,Ob,pz

def state(b,n,m,phi,mref,Z,vacuum=0.,species=2):
    if n:
        u=brentq(lambda u:species*medium(b,u,m)[1]-n,0,2+m+b+(3*pi*pi*n)**(1/3),xtol=1e-13)
    else:
        u=0.
    O,ncheck,Ob,pz=medium(b,u,m)
    qvac= m*m/(2*pi*pi)*log(mref/m)
    def Q(j):
        return 2*band_integral(lambda z,s:(b-s)**j,m,b,m)
    rem=(2*Q(3)-b**4)/(12*pi*pi)
    rem_b=(6*Q(2)-4*b**3)/(12*pi*pi)
    Om=vacuum+2*Z*phi**2*b**2+species*(qvac*b*b+rem+O)
    f=Om+u*n
    fb=4*Z*phi**2*b+species*(2*qvac*b+rem_b+Ob)
    return f,u,fb,pz,O

def strain(fun,n,b,k=0.,h=1e-4):
    def energy(e,axial):
        v=exp(e)
        return v*fun(n/v,b/v if axial else b,k/v if axial else k)
    return np.array([-(energy(h,x)-energy(-h,x))/(2*h) for x in (0,1)])

rows=[]
rng=np.random.default_rng(42014)
err=0.
for _ in range(120):
    m,p,b=np.exp(rng.uniform(-2.,1.2,3))
    phi=m*1.7;mref=1.2
    n=2*p**3/(3*pi*pi)
    Z=rng.uniform(.05,1.5)
    vac=rng.uniform(-.4,.7)
    fun=lambda n,b,k:state(b,n,m,phi,mref,Z,vac)[0]
    f,u,fb,pz,O=state(b,n,m,phi,mref,Z,vac)
    assert abs(pz+O)<1e-10*max(1,abs(O))
    expected=np.array([u*n-f,u*n-f+b*fb])
    measured=strain(fun,n,b)
    err=max(err,max(abs(measured-expected)/np.maximum(1,abs(expected))))
    assert max(abs(measured-expected)/np.maximum(1,abs(expected)))<2e-7
    rows.append(['uniform',m,p,b,Z,n,u,f,fb,*expected,*measured])
print('Python',sys.version.split()[0],'NumPy',np.__version__)
print('120 matter and strain controls, max scaled pressure discrepancy',err)

# Free Higgs gradient: f=2 Z phi² b² at fixed covector.
assert np.allclose(strain(lambda n,b,k:2*b*b,0,3.),[-18,18],rtol=1e-8)

# Tune formal stationary nonzero b in the same determinant (no claim of
# admissibility). Use b<m, μ thresholds crossed as b rises.
m=1.;phi=1.;b=.6;p=.4;n=2*p**3/(3*pi*pi)
f,u,loop_b,_,_=state(b,n,m,phi,m,0.)
Z=-loop_b/(4*phi**2*b)
fun=lambda n,b,k:state(b,n,m,phi,m,Z)[0]
f,u,fb,_,_=state(b,n,m,phi,m,Z)
P=strain(fun,n,b,h=1e-5)
assert abs(fb)<1e-13 and max(abs(P+f-u*n))<1e-8 and n*u>0
print('nonzero formal stationary (b,Z,mu n, rho+Pperp, rho+Pparallel):',b,Z,u*n,*(P+f))
rows.append(['formal_stationary',m,p,b,Z,n,u,f,fb,u*n-f,u*n-f,*P])

# Unrelaxed external source gives a negative matter-only longitudinal null
# projection in the previous inadmissible formal vacuum example.
f,u,fb,_,_=state(.8,0,1.,1.,1.,.001)
assert .8*fb<0
print('held, nonstationary vacuum source (b f_b):',.8*fb)

# Toy periodic free energy. k* is freely selectable here; fixed winding
# gives a strain contribution. This is algebra, not a microscopic NEC model.
fun=lambda n,b,k:n**1.25+.5*(k-2.)**2+.23
for k in (1.,2.,3.):
    n=.8
    expect=np.array([1.25*n**1.25-fun(n,0,k)]*2)
    expect[1]+=k*(k-2.)
    assert np.allclose(strain(fun,n,0.,k),expect,atol=1e-7)
    rows.append(['periodic_toy',0,0,k,0,n,0,fun(n,0,k),k-2.,*expect,*strain(fun,n,0,k)])
print('periodic toy winding controls passed')
with open(sys.argv[1] if len(sys.argv)>1 else 'checks.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['test','m','p0','b_or_k','Z','n','mu','rho','fb_or_fk','Pperp','Ppar','measured_Pperp','measured_Ppar'])
    w.writerows(rows)
