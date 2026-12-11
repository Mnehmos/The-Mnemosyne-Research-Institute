"""CP037: spectral tests, bounds, and regulated imaginary-frequency scan."""
import csv
import sys
import numpy as np
from scipy.special import roots_legendre
from scipy.integrate import quad
from math import pi, hypot, log, log1p, sqrt, asinh
from functools import lru_cache

@lru_cache(None)
def gl(n):
    return roots_legendre(n)

def medium(m, pF, q, v, nquad=128):
    if pF==0:
        return np.zeros(2)
    z,w=gl(nquad)
    E0=hypot(pF,m)
    out=np.zeros(2)
    for left, right in zip((0,min(pF,abs(pF-q))), (min(pF,abs(pF-q)),pF)):
        if right<=left:
            continue
        p=left+(z[:,None]+1)*(right-left)/2
        E=np.hypot(p,m)
        lo=np.hypot(p-q,m)
        hi=np.hypot(p+q,m)
        k=p/(4*pi*pi*q)*(right-left)*w[:,None]/2*w[None,:]
        for kind, a in [('blocked',lo),('scatter',np.maximum(lo,E0))]:
            width=np.maximum(hi-a,0)
            Ep=a+(z[None,:]+1)*width/2
            if kind=='blocked':
                S=E+Ep
                pair= -2*S/(S*S+v*v)
                # Stable formula for 1 - overlap, including q -> 0.
                overlap=np.maximum(0,q*q-(Ep-E)**2)/(2*E*Ep)
                out += [np.sum(k*width/2*Ep*pair/(4*E*Ep)),
                        np.sum(k*width/2*Ep*pair*overlap)]
            else:
                delta=Ep-E
                diff=-2*delta/(delta*delta+v*v)
                overlap=2-np.maximum(0,q*q-delta*delta)/(2*E*Ep)
                out += [np.sum(k*width/2*Ep*diff/(4*E*Ep)),
                        -np.sum(k*width/2*Ep*diff*overlap)]
    return out

def xint(f):
    return 2*quad(f,0,.5,epsabs=1e-12,epsrel=1e-12)[0]

def scalar_static(m,p,q):
    p0=0 if not p else (2*(p/q)**2)/(1+sqrt(max(0,1-(2*p/q)**2))) if q>=2*p else 1
    mu=hypot(m,p)
    def f(x):
        u=x*(1-x)*q*q
        return log(m/(mu+sqrt(p*p-u))) if u<p*p else -.5*log1p(u/m**2)
    return 2*m*m/pi**2*quad(f,0,.5,points=[p0] if 0<p0<.5 else [],epsabs=1e-11)[0]

def vacuum(m, ref, Q2):
    def L(x):
        return 2*log(m/ref)+log1p(x*(1-x)*Q2/m**2)
    return -m*m/(2*pi*pi)*xint(L), -xint(lambda x:x*(1-x)*L(x))/(2*pi*pi)

def bounds(m,p,q,v,ref):
    charge_pos = (asinh(p/m)-p/hypot(p,m))/(4*pi*pi)
    Cstatic = scalar_static(m,p,q)+m*m/pi**2*log(ref/m)
    vacuum_loss = m*m/(2*pi*pi)*xint(lambda x:log1p(x*(1-x)*v*v/(m*m+x*(1-x)*q*q)))
    _,V=vacuum(m,ref,q*q+v*v)
    return Cstatic-vacuum_loss,V-charge_pos

rows=[]
rng=np.random.default_rng(37014)
conv=0.
for _ in range(96):
    m,p,q,v,ref=np.exp(rng.uniform(-2,2,5))
    a=medium(m,p,q,v,96)
    b=medium(m,p,q,v,192)
    e=max(abs(a-b))
    conv=max(conv,e)
    assert e<1e-7*max(1,max(abs(b)))
    u=vacuum(m,ref,q*q+v*v)
    val=np.array(u)+b*np.array([8*m*m,1/(q*q)])
    floor=bounds(m,p,q,v,ref)
    assert np.min(val-floor)>-1e-10
    rows.append(['random',m,p,q,v,ref,*val,*floor,e])
print('Python',sys.version.split()[0], 'NumPy',np.__version__)
print('96 spectral integrations: max change at 96 to 192 nodes:',conv)
err=0
for m,p in [(.3,.5),(1.,1.),(5.,.5),(1.,4.)]:
    for rel in [.2,.8,1.99,2,2.01,4]:
        q=rel*p
        direct=8*m*m*medium(m,p,q,0,240)[0]+vacuum(m,m,q*q)[0]
        static=scalar_static(m,p,q)
        err=max(err,abs(direct-static))
        assert abs(direct-static)<2e-6*max(1,m*m)
        rows.append(['static',m,p,q,0,m,direct,0,static,0,abs(direct-static)])
print('24 static controls against CP036: max absolute scalar error:',err)

m,p=1.,2.
qslow=1e-3
static=medium(m,p,qslow,0,900)
refD=p*hypot(m,p)/pi**2
print("Debye convergence:",[(j,medium(m,p,qslow,0,j)[1]) for j in (128,250,500,900)],refD)
assert abs(static[1]-refD)<1e-6
b=medium(m,p,1e-6,.002,160)
A=8*m*m*b[0]
B=-(m*m/pi**2)*(asinh(p/m)-p/hypot(m,p))
assert abs(A-B)<1e-7
print('vector static Debye limit, numeric/exact:',static[1],refD)
print('scalar q-first limit, numeric/exact:',A,B)
print('scalar static value:',-m*m/pi**2*asinh(p/m))
assert abs(b[1])<1e-5
phi,Z,g=2.,1.,.5
count=0
lowC=lowV=lowSchur=float('inf')
for q in np.geomspace(.04,8,19):
    for v in np.r_[0,np.geomspace(.05,8,19)]:
        C,V=4*phi*phi*Z,1/g**2
        Cf,Vf=C,V
        for m,p in [(1.,2.),(2.,0.)]:
            U=vacuum(m,m,q*q+v*v)
            M=medium(m,p,q,v,160)
            C+=U[0]+8*m*m*M[0]
            V+=U[1]+M[1]/q**2
            fc,fv=bounds(m,p,q,v,m)
            Cf+=fc
            Vf+=fv
        D=q*q*V
        M=np.array([[C+D,-v*D/q],[-v*D/q,C+(v/q)**2*D]])
        S=C*(C+(1+(v/q)**2)*D)/(C+D)
        assert abs(S-(M[1,1]-M[0,1]**2/M[0,0]))<1e-8*max(1,abs(S))
        assert min(Cf,Vf,S)>0
        rows.append(['matched_pair',1,2,q,v,1,C,V,Cf,Vf,S])
        count+=1
        lowC=min(lowC,Cf);lowV=min(lowV,Vf);lowSchur=min(lowSchur,S)
print('matched pair grid',count,'lower sampled C, lower V, minimum computed Schur:',lowC,lowV,lowSchur)
boxC,boxV=4*phi*phi*Z,1/g**2
for m,p in [(1.,2.),(2.,0.)]:
    den=max(hypot(m,p)+p,hypot(m,4))
    boxC -= (m*m/pi**2)*(log(den/m)+.5*log1p(16/m**2))
    boxV += vacuum(m,m,128)[1]-(asinh(p/m)-p/hypot(p,m))/(4*pi*pi)
assert min(boxC,boxV)>0
print('analytic full-box C,V bounds:',boxC,boxV)
with open(sys.argv[1] if len(sys.argv)>1 else 'checks.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['test','m','pF','q','nu','ref','C_or_K','V','C_lower_or_static','V_lower','error_or_Schur'])
    w.writerows(rows)
