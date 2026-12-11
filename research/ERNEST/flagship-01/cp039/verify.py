"""CP039 constant longitudinal link curvature. NumPy, SciPy."""
import csv,sys
import numpy as np
from scipy.special import roots_legendre
from math import pi

def terms(kx,ky,kz,a,m,r,b=0.):
    s,c=np.sin(kz),np.cos(kz)
    cb,sb=np.cos(a*b),np.sin(a*b)
    A=s*cb/a; B=c*sb/a
    C=r*(3-np.cos(kx)-np.cos(ky)-c*cb)/a
    D=r*s*sb/a
    p2=(np.sin(kx)**2+np.sin(ky)**2)/a**2
    U=p2+A*A+B*B+C*C+D*D+m*m
    R=np.sqrt((A*B+C*D)**2+(C*m)**2+(B*m)**2)
    return np.sqrt(np.maximum(U+2*R,0)),np.sqrt(np.maximum(U-2*R,0))

def curvature(kx,ky,kz,a,m,r):
    s,c=np.sin(kz),np.cos(kz)
    A=s/a
    C=r*(3-np.cos(kx)-np.cos(ky)-c)/a
    d2=(np.sin(kx)**2+np.sin(ky)**2+s*s)/a**2
    Ep=np.sqrt(d2+(C+m)**2)
    Em=np.sqrt(d2+(C-m)**2)
    U2=2*(c*c+r*r*s*s-s*s+C*r*a*c)
    X=(A*c+C*r*s)**2+C*r*a*c*m*m+c*c*m*m
    # Stable sum of 2*E''_s, including m=0; massless integrable at k=0.
    total=U2*(1/Ep+1/Em)-8*X/((Ep+Em)*Ep*Em)
    return total, (Ep,Em,U2,X,C)

def vacuum(a,m,r,N):
    x=(np.arange(N)+.5)*2*pi/N-pi
    accum=0.
    for kz in x:
        accum-=np.sum(curvature(x[:,None],x[None,:],kz,a,m,r)[0])
    return accum/(N*a)**3

def medium(a,m,r,pF,n=22,components=False):
    # Common mu and both bands filled where energetically allowed.
    mu=np.hypot(m,pF)
    assert mu<r/a-m and a*mu<.4
    kmax=np.sqrt(3)*np.arcsin(a*mu)/a
    assert np.cos(a*kmax)>a*m*r
    gx,gw=roots_legendre(n)
    u=(gx+1)/2
    z=u[:,None,None]; t=u[None,:,None]*pi/2; w=u[None,None,:]
    v=np.sqrt(1-z*z)
    nx=v*np.cos(t); ny=v*np.sin(t); nz=z+0*t
    def ray(q):
        return (a*q*nx,a*q*ny,a*q*nz)
    radii=[]
    for k in (0,1):
        l=np.zeros_like(nz); h=l+kmax
        for _ in range(55):
            q=(l+h)/2
            e=terms(*ray(q),a,m,r)[k]
            l=np.where(e<=mu,q,l)
            h=np.where(e>mu,q,h)
        radii.append((l+h)/2)
    R,S=radii
    out=[]
    for low,hi,one in ((0,R,False),(R,S,True)):
        p=low+(hi-low)*w
        total,(_,Em,U2,X,C)=curvature(*ray(p),a,m,r)
        val=U2/Em-2*X/(C*m*Em) if one else total
        out.append(np.sum((gw[:,None,None]*gw[None,:,None]*gw[None,None,:])*p*p*(hi-low)*val)/(16*pi*pi))
    return out if components else sum(out)

I2=np.eye(2);z2=np.zeros((2,2))
s=[np.array(t,complex) for t in ([[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]])]
alpha=[np.block([[z2,t],[t,z2]]) for t in s]; beta=np.diag([1,1,-1,-1])
I4=np.eye(4)
def hmat(k,a,m,r,b):
    H=m*np.kron(beta,s[0]).astype(complex)
    for i in range(3):
        ang=k[i]+(a*b*np.array([1,-1]) if i==2 else np.zeros(2))
        H+=(np.kron(alpha[i],np.diag(np.sin(ang)))+r*np.kron(beta,np.diag(1-np.cos(ang))))/a
    return H
rng=np.random.default_rng(39014)
err=0.
for _ in range(300):
    k=rng.uniform(-pi,pi,3); a,m,r,b=np.exp(rng.uniform(-2,1,4))
    ep,em=terms(*k,a,m,r,b)
    E=np.array([-ep,-ep,-em,-em,ep,ep,em,em])
    e=np.linalg.eigvalsh(hmat(k,a,m,r,b))
    err=max(err,np.max(abs(e-np.sort(E))))
assert err<2e-12
print('300 eigenspectra max abs error:',err)
# Local gauge-covariance test on one real-space link and the charged site mass.
gauge_err=0.
for _ in range(100):
    t0,t1,b,theta=np.random.default_rng(rng.integers(2**31)).uniform(-pi,pi,4)
    G=lambda th:np.diag(np.exp(1j*th*np.array([1,-1])))
    h=(np.kron(alpha[2],G(b))/(2j)-np.kron(beta,G(b))/2)
    change=(np.kron(alpha[2],G(b+t0-t1))/(2j)-np.kron(beta,G(b+t0-t1))/2)
    site=lambda theta:np.kron(beta,s[0]*np.cos(theta)-s[1]*np.sin(theta))
    gauge_err=max(gauge_err,np.max(abs(change-np.kron(I4,G(t0))@h@np.kron(I4,G(t1)).conj().T)),
                  np.max(abs(site(theta+2*t0)-np.kron(I4,G(t0))@site(theta)@np.kron(I4,G(t0)).conj().T)))
assert gauge_err<1e-14
print('100 gauge link and mass checks max abs error:',gauge_err)
c_err=[]
k=(.46,.87,1.23);a,m,r=.16,.7,1.
T=curvature(*k,a,m,r)[0]
potential=lambda b: -2*sum(terms(*k,a,m,r,b))
for h in [.04,.02,.01,.005]:
    c_err.append(abs((-2*(potential(0)-potential(h))/h**2)+T))
assert c_err[-1]<1e-4 and c_err[-1]<c_err[0]/10
print('direct energy vs analytic b curvature:',c_err)

rows=[]
for r in (.75,1.25):
    for N in (32,64,128,256):
        z=vacuum(.18,0.,r,N)
        rows.append(['massless_mesh',.18,0.,r,N,z,0,0])
        print('massless mesh r,N,curvature:',r,N,z)
    assert abs(z)<3e-4
m,mref=0.65,1.2
expected=2/pi**2*np.log(mref/m)
for r in (.75,1.25):
    errs=[]
    for a in (.32,.2,.12,.075,.05):
        N=max(64,int(np.ceil(12/(a*m)/16))*16)
        c0=vacuum(a,m,r,N)
        c1=vacuum(a,mref,r,N)
        v=c0/m**2-c1/mref**2
        errs.append(abs(v-expected))
        phi_ref=2.
        bare=4-c1/phi_ref**2
        assert bare>0
        rows.append(['vacuum_match',a,m,r,N,v,expected,bare])
        print('vac r,a,N,match,exact,4Zbare:',r,a,N,v,expected,bare)
    assert errs[-1]<.02 and errs[-1]<errs[0]
    a=.12; v2=vacuum(a,m,r,256)/m**2-vacuum(a,mref,r,256)/mref**2
    v1=vacuum(a,m,r,128)/m**2-vacuum(a,mref,r,128)/mref**2
    assert abs(v2-v1)<1e-4
    rows.append(['vacuum_grid',a,m,r,256,v2,v1,abs(v2-v1)])

for r in (.75,1.25):
    for p in (.2,.8,1.6):
        expected_m=-2*m*m/pi**2*np.arcsinh(p/m)
        es=[]
        for a in (.15,.075,.0375,.01875):
            u,v=medium(a,m,r,p,24,True)
            value=u+v
            es.append(abs(value-expected_m))
            assert u>0 and v<0
            rows.append(['medium',a,m,r,p,value,expected_m,u])
            rows.append(['medium_interband_shell',a,m,r,p,v,0,0])
            print('medium r,p,a: bulk, thin shell, sum, exact:',r,p,a,u,v,value,expected_m)
        assert es[-1]<.015*abs(expected_m) and es[-1]<es[0]
        assert abs(medium(.0375,m,r,p,11)-medium(.0375,m,r,p,24))<1e-8

with open(sys.argv[1] if len(sys.argv)>1 else 'checks.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['test','a','m','r','grid_or_pF','measured','expected_or_other_grid','bare_or_bulk'])
    w.writerows(rows)
