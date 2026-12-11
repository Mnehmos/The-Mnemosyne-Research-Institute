"""CP040 finite-q Wilson phase and charge response; NumPy/SciPy."""
import sys,csv
import numpy as np
from functools import lru_cache
from scipy.special import expit,roots_legendre
from scipy.integrate import quad
from math import pi

def fields(kx,ky,kz,a,r):
    return np.sin(kx)/a,np.sin(ky)/a,np.sin(kz)/a,r*(3-np.cos(kx)-np.cos(ky)-np.cos(kz))/a

def blocks(kx,ky,kz,a,r,m,q,mu=None,T=None,cs=True):
    x,y,z,W=fields(kx,ky,kz,a,r)
    zp=np.sin(kz+a*q)/a
    Wp=W+r*(np.cos(kz)-np.cos(kz+a*q))/a
    p2=x*x+y*y
    g=p2+z*z
    gp=p2+zp*zp
    dot=p2+z*zp
    ph=np.zeros(np.broadcast_shapes(W.shape,g.shape))
    td=np.zeros_like(ph); el=np.zeros_like(ph)
    for sig in (-1,1):
        M=W+sig*m; Mp=Wp-sig*m
        E=np.sqrt(g+M*M); Ep=np.sqrt(gp+Mp*Mp)
        h=(-dot+M*Mp)/(E*Ep)
        if mu is None:
            ph-=2*(1-h)/(E+Ep)
            td+=2*sig*M/E
            if cs:
                N=Wp+sig*m; F=np.sqrt(gp+N*N)
                diff2=p2*(1/E-1/F)**2+(z/E-zp/F)**2+(M/E-N/F)**2
                if q:
                    el+=diff2/(E+F)/(2*np.sin(a*q/2)/a)**2
                else:
                    u=np.cos(kz); v=r*np.sin(kz)
                    el+=((u*u+v*v)-(z*u+M*v)**2/E**2)/(2*E**3)
        else:
            n=expit((mu-E)/T); nn=expit((mu-Ep)/T)
            an=expit((-mu-E)/T); ann=expit((-mu-Ep)/T)
            ph+=(1-h)*(n+nn+an+ann)/(E+Ep)
            d=E-Ep
            def ratio(u,v):
                cen=(u+v)/2
                return np.where(abs(d)>1e-8,(u-v)/np.where(abs(d)>1e-8,d,1),-cen*(1-cen)/T)
            ph+=(1+h)*(ratio(n,nn)+ratio(an,ann))
            td-=sig*(M/E*(n+an)-Mp/Ep*(nn+ann))
    return m*m*ph,m*td,el

@lru_cache(None)
def vac(a,r,m,q,N):
    grid=(np.arange(N)+.5)*2*pi/N-pi
    res=np.zeros(3)
    for z in grid:
        res+=[np.sum(x) for x in blocks(grid[:,None],grid[None,:],z,a,r,m,q)]
    return res/(N*a)**3

def uniform(a,r,m,N):
    # CP039 stable two-branch sum, restated so this checkpoint is standalone.
    k=(np.arange(N)+.5)*2*pi/N-pi
    x=np.sin(k[:,None])/a; y=np.sin(k[None,:])/a
    C0=r*(3-np.cos(k[:,None])-np.cos(k[None,:]))/a
    acc=0.
    for t in k:
        sn,c=np.sin(t),np.cos(t); A=sn/a; C=C0-r*c/a
        d2=x*x+y*y+A*A
        E,F=np.sqrt(d2+(C+m)**2),np.sqrt(d2+(C-m)**2)
        U2=2*(c*c+r*r*sn*sn-sn*sn+C*r*a*c)
        X=(A*c+C*r*sn)**2+C*r*a*c*m*m+c*c*m*m
        acc-=np.sum(U2*(1/E+1/F)-8*X/((E+F)*E*F))
    return acc/(N*a)**3

@lru_cache(None)
def gauge_density(a,r,m,q,N):
    # Actual gauge generator tau_z flips tau_x sectors. Vacuum only.
    k=(np.arange(N)+.5)*2*pi/N-pi
    d=np.sin(k[:,None])**2/a**2+np.sin(k[None,:])**2/a**2
    C0=r*(3-np.cos(k[:,None])-np.cos(k[None,:]))/a
    total=0.
    for t in k:
        z=np.sin(t)/a; zp=np.sin(t+a*q)/a
        W=C0-r*np.cos(t)/a
        Wp=C0-r*np.cos(t+a*q)/a
        for sig in (-1,1):
            M=W+sig*m; Mp=Wp-sig*m
            E=np.sqrt(d+z*z+M*M); F=np.sqrt(d+zp*zp+Mp*Mp)
            dsq=d*(1/E-1/F)**2+(z/E-zp/F)**2+(M/E-Mp/F)**2
            total+=np.sum(dsq/(E+F))
    return total/(N*a)**3

def med(a,r,m,q,pF,T,N):
    mu=np.hypot(m,pF)
    # Thermal tails outside a box centered on the midpoint of both Fermi spheres.
    lim0=np.sqrt((mu+38*T)**2-m*m)
    assert a*(lim0+abs(q))<1.2
    # Include lattice corrections to the low-energy Fermi radius in the domain.
    lim=lim0*1.3+abs(q)/2
    g,w=roots_legendre(N)
    kx=lim*(g+1)/2
    ky=kx
    # Even under reflection about -q/2 after summing orientations.
    tot=np.zeros(2)
    for x,wx in zip(lim*(g+1)/2,w):
        vals=blocks(a*kx[:,None],a*ky[None,:],a*(x-q/2),a,r,m,q,mu,T,False)
        tot+=wx*np.array([np.sum(w[:,None]*w[None,:]*v) for v in vals[:2]])
    return tot*lim**3/(2*pi)**3

def khat(a,q):
    return 2*np.sin(a*q/2)/a

def cont_vac(m,mref,q):
    return -m*m/pi**2*quad(lambda x: np.log((m*m+x*(1-x)*q*q)/mref**2),0,1)[0]

def cont_elec(m,mref,q):
    return -1/pi**2*quad(lambda x:x*(1-x)*np.log((m*m+x*(1-x)*q*q)/mref**2),0,1)[0]

def cont_med(m,p,q):
    f=lambda z:z/np.hypot(z,m)*np.log(abs((q+2*z)/(q-2*z)))
    return -2*m*m/(pi*pi*q)*quad(f,0,p,points=[q/2] if q/2<p else [],epsabs=1e-12)[0]

# Explicit periodic real-space diagonalization at a transverse momentum.
z2=np.zeros((2,2));I=np.eye(2)
S=[np.array(s,complex) for s in ([[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]])]
alpha=[np.block([[z2,t],[t,z2]]) for t in S]
beta=np.diag([1,1,-1,-1])
def ring(a,r,m,kx,ky,L,n,h,link=False):
    A=np.zeros((8*L,8*L),complex)
    ringq=2*pi*n/L
    theta=h*np.cos(ringq*np.arange(L))
    site=np.kron((alpha[0]*np.sin(kx)+alpha[1]*np.sin(ky)+beta*r*(3-np.cos(kx)-np.cos(ky)))/a,I)
    hop=(alpha[2]/(2j)-r*beta/2)/a
    for j in range(L):
        p=slice(8*j,8*j+8);k=(j+1)%L;v=slice(8*k,8*k+8)
        th=0 if link else theta[j]
        A[p,p]=site+m*np.kron(beta,S[0]*np.cos(th)-S[1]*np.sin(th))
        b=(theta[k]-theta[j])/2 if link else 0
        A[p,v]=np.kron(hop,np.diag(np.exp(1j*b*np.array([1,-1]))))
        A[v,p]=A[p,v].conj().T
    return np.linalg.eigvalsh(A)

print('Python', sys.version.split()[0], 'NumPy',np.__version__)
a,r,m,kx,ky,L,n=.2,1.,.8,.33,.52,17,3
q=2*pi*n/(L*a)
z=np.arange(L)*2*pi/L
P,Sg,_=blocks(kx,ky,z,a,r,m,q)
P0,S0,_=blocks(kx,ky,z,a,r,m,0)
assert max(abs(P0+S0))<1e-12
target=np.mean(P+Sg)/2
E0=np.sum(ring(a,r,m,kx,ky,L,n,0)[:4*L])/L
for h in [.04,.02,.01,.005]:
    z1=ring(a,r,m,kx,ky,L,n,h)
    z2=ring(a,r,m,kx,ky,L,n,h,True)
    assert max(abs(z1-z2))<5e-13
    got=2*(np.sum(z1[:4*L])/L-E0)/h**2
    print('ring h, curvature, exact',h,got,target)
assert abs(got-target)<2e-7

rows=[]
m,mref,phi_ref=.65,1.2,2.
r=1.
for a,N in [(.24,80),(.14,144),(.08,220),(.05,328)]:
    p0,s0,elec_ref=vac(a,r,mref,0,N)
    reference=uniform(a,r,mref,N)
    bareH=4-reference/phi_ref**2
    bareE=4-elec_ref
    assert max(abs(p0+s0),0)<1e-9
    assert min(bareH,bareE)>0
    for q in (.7,1.6,2.5):
        P,Sg,V=vac(a,r,m,q,N)
        K=4*(P+Sg)/khat(a,q)**2-reference*(m/mref)**2
        K0=cont_vac(m,mref,q)
        v=V-elec_ref
        v0=cont_elec(m,mref,q)
        rows.append(['vacuum_aux_number',a,N,q,0,K,K0,v,v0,bareH,bareE])
        print('vac',a,N,q,K,K0,v,v0,bareH,bareE)
        if a==.05:
            assert abs(K-K0)<.003 and abs(v-v0)<.003

# Match the physical temporal coefficient at q=0 and the physical Maxwell
# term to the continuum slope of C(q)+q^2/g_*^2 at the empty reference.
for a,N in [(.24,80),(.14,144),(.08,220),(.05,328)]:
    P0=gauge_density(a,r,mref,0,N)
    slopes=[(gauge_density(a,r,mref,h,N)-P0)/khat(a,h)**2 for h in (.10,.05)]
    slope=(4*slopes[1]-slopes[0])/3
    bareTime=4-P0/phi_ref**2
    bareMax=4-1/(6*pi*pi)-slope
    assert min(bareTime,bareMax)>0 and abs(slopes[1]-slopes[0])<1e-4
    for q in (.7,1.6,2.5):
        K=gauge_density(a,r,m,q,N)-P0*(m/mref)**2
        K+=(bareMax-4)*khat(a,q)**2
        exact=cont_vac(m,mref,q)+q*q*cont_elec(m,mref,q)
        rows.append(['physical_gauge',a,N,q,0,K,exact,'','',bareTime,bareMax])
        print('actual axial gauge density',a,N,q,K,exact,bareTime,bareMax)
        if a==.05:
            assert abs(K-exact)<.012

pF=.8
for a in [.15,.075,.0375]:
    for q in [.7,1.6,2.5]:
        for T,N in [(.032,48),(.018,80),(.01,112)]:
            value=4*sum(med(a,r,m,q,pF,T,N))/khat(a,q)**2
            exact=cont_med(m,pF,q)
            rows.append(['medium',a,N,q,T,value,exact,'','','',''])
            print('matter',a,N,q,T,value,exact)
        if a==.0375:
            assert abs(value-exact)<.00015

with open(sys.argv[1] if len(sys.argv)>1 else 'checks.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['case','a','N','q','T','K','K_cont','V','V_cont','bareH','bareE'])
    w.writerows(rows)
