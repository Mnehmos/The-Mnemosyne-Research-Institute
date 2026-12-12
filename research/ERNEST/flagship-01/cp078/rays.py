"""Flat positive-band lightfront packets, finite-norm paired covariances."""
import json
import numpy as np
from scipy.special import roots_legendre
from scipy.integrate import simpson
from scipy.optimize import minimize_scalar
from scipy.signal import fftconvolve
from source_cp065 import alpha,beta,g5,sigma
Q=np.r_[g5[None],sigma]; eta=np.array([1.,-1.,-1.,-1.])
I=np.eye(4);pm=(I-alpha[2])/2;pp=I-pm
c0=(2*np.pi)**(-1.5)/np.sqrt(2)
v=np.column_stack((np.kron([1,1],[0,1]),np.kron([1,-1],[1,0])))/np.sqrt(2)
V=alpha[0]@v
U=beta@v

def gauss(n,a,b):
    x,w=roots_legendre(n);return (a+b)/2+(b-a)*x/2, w*(b-a)/2
def bump(u):
    with np.errstate(divide='ignore',over='ignore',invalid='ignore'):
        return np.where(abs(u)<1,np.exp(-1/(1-u*u)),0)
def norm_bump(n,width,center=0.):
    x,w=gauss(n,center-width,center+width)
    f=bump((x-center)/width)
    return x,w,f/np.sqrt(w@(f*f))
def wave_spec(hc=.36,hw=.15,bc=.14,dc=.37,dw=.125,dy=.14):
    n=220
    w0,w,h=norm_bump(n,hw,hc)
    x,bw,b=norm_bump(n,bc)
    D,dwgt,d=norm_bump(n,dw,dc)
    Y,yw,y=norm_bump(n,dy)
    bm=(bw@b)**2
    dm=np.sqrt(2)*(dwgt@(D*d))*(yw@y)
    return dict(w0=w0,w=w,h=h,bm=bm,dm=dm,
                hc=hc,hw=hw,bc=bc,dc=dc,dw=dw,dy=dy,
                btrans=(x,bw,b),dx=(D,dwgt,d),yy=(Y,yw,y))
def full_support(S,m):
    for label,P in [('b',np.sqrt(2)*S['bc']),('d',np.hypot(S['dc']+S['dw'],S['dy']))]:
        # E=(m²+p_perp²+Omega²)/(2 Omega), convex in Omega.
        Emax=max((m*m+P*P+w*w)/(2*w) for w in (S['hc']-S['hw'],S['hc']+S['hw']))
        assert Emax<np.hypot(m,1),(label,Emax)
    assert S['dc']-S['dw']>S['bc']
    return float(Emax),float(np.sqrt(Emax*Emax-m*m))

def axf(F):
    Fg=F@Q[:,None,:,:]
    a=np.trace(Fg,axis1=-2,axis2=-1).real
    x=np.einsum('atij,atji->at',Fg,Fg,optimize=True).real
    return eta@(a*a-x)
def pair_action(K):
    return np.sum(eta[:,None,None,None]*(Q[:,None]@K[None]@Q[:,None].transpose(0,1,3,2)),axis=0)
def pairv(K):
    return np.einsum('tij,tij->t',K.conj(),pair_action(K)).real
def skew(U):
    return U[:,:,0,None]*U[:,None,:,1]-U[:,:,1,None]*U[:,None,:,0]
def coeff(S,m,t):
    e=np.exp(-1j*np.outer(t,S['w0']))
    hh=S['w']*S['h']
    H=e@hh;J=e@(hh/S['w0']);HE=e@(hh*S['w0'])
    # unit-occupation good/dark states, positive-free normalized.
    Bd=c0*S['bm']*(H[:,None,None]*v+m*J[:,None,None]*U)
    Dd=c0*S['dm']*(J[:,None,None]*V)
    f=4*(c0*S['bm'])**2*(H.conj()*HE).real
    FB=Bd@Bd.conj().transpose(0,2,1);FD=Dd@Dd.conj().transpose(0,2,1)
    KB=skew(Bd);KD=skew(Dd)
    k1=pairv(KB)
    k2=2*np.einsum('tij,tij->t',KD.conj(),pair_action(KB)).real
    w=np.conj(J)**2*H**2
    exact=8*c0**4*S['bm']**2*S['dm']**2*w.real
    assert np.max(abs(k2-exact))<2e-14
    assert np.max(abs(axf(FD)))<2e-14
    assert np.max(abs(pairv(KD)))<2e-14
    q1=axf(FB);q2=axf(FB+FD)-q1
    return np.array([f,q1,q2,k1,k2])
def exact_integrals(S):
    a,b=S['hc']-S['hw'],S['hc']+S['hw']
    ef=4*(c0*S['bm'])**2*2*np.pi*np.dot(S['w'],S['h']**2*S['w0'])
    out=[]
    for N in (8001,24001):
        ww=np.linspace(a,b,N);delta=ww[1]-ww[0]
        h=bump((ww-S['hc'])/S['hw'])
        h/=np.sqrt(simpson(h*h,x=ww))
        q=fftconvolve(h,h)*delta;p=fftconvolve(h/ww,h/ww)*delta
        ix=2*np.pi*delta*np.dot(p,q)
        out.append(8*c0**4*S['bm']**2*S['dm']**2*ix)
    return ef,out
def combined(k,q,qd,zeta,phase=1.):
    ad=np.sqrt(qd*(1-qd));ab=np.sqrt(q*(1-q))
    return q*k[0]-3*np.pi*zeta*(q*q*k[1]+qd*q*k[2]+ab*ab*k[3]+phase*ab*ad*k[4])
def optimal(k,qd,zeta):
    # q is tiny; rescale the line search by the leading asymptotic minimizer.
    tau=(3*np.pi*zeta)*np.sqrt(qd*(1-qd))*k[4]/(2*k[0])
    assert tau>0 and tau<.1
    opt=minimize_scalar(lambda v:combined(k,(v*tau)**2,qd,zeta),bounds=(0,4),method='bounded',options={'xatol':2e-12})
    q=(opt.x*tau)**2
    return dict(q=q,best=float(opt.fun),asymptotic_q=tau*tau,
                free=float(q*k[0]),contact=float(opt.fun-q*k[0]),
                reversed_phase=float(combined(k,q,qd,zeta,-1)),
                exchange_only=float(combined([*k[:3],0.,0.],q,qd,zeta)))
def algebra():
    W=V[:,0,None]*V[None,:,1]-V[:,1,None]*V[None,:,0]
    T=v[:,0,None]*v[None,:,1]-v[:,1,None]*v[None,:,0]
    assert np.max(abs(pair_action(T[None])[0]-2*W))<1e-13
    assert np.linalg.norm(pm@v-v)+np.linalg.norm(pp@V-V)<1e-14
    rng=np.random.default_rng(78008);ma=0;sample=[]
    for _ in range(800):
        M=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
        F=M@M.conj().T
        np_=np.trace(F@pp).real;nm_=np.trace(F@pm).real
        c=axf(F[None])[0]
        assert c<=16*np_*nm_+1e-13
        sample.append(c/(np_*nm_))
    return dict(trials=len(sample),max_C_over_nplus_nminus=float(max(sample)),analytical_cap=16.,
                wedge_resid=float(np.max(abs(pair_action(T[None])[0]-2*W))))
def runs():
    m=.25;qd=.5;zeta=.01
    S=wave_spec()
    Emax,Pmax=full_support(S,m)
    ef,cross=exact_integrals(S)
    out=[]
    for T,d in [(180.,.0625),(360.,.0625),(720.,.04)]:
        t=np.linspace(-T,T,2*int(T/d)+1)
        k=coeff(S,m,t)
        it=simpson(k,x=t,axis=1)
        assert abs(it[0]/ef-1)<(1e-8 if T>500 else 1e-5) and abs(it[4]/cross[-1]-1)<1e-8,(T,it,ef,cross)
        out.append(dict(T=T,step=t[1]-t[0],coeffs=it.tolist(),cases=[dict(zeta=z,**optimal(it,qd,z)) for z in (.001,.003,.01,.1)]))
    cs=out[-1]['cases'][2];q=cs['q']
    sample=[]
    for L in (3.,6.,12.,24.,48.,90.,150.):
        window=np.exp(-(t/L)**2)
        # Gaussian compares a finite effective segment, smooth compact is separate.
        compact=bump(t/L)
        compact=(np.e*compact)**2
        ga=simpson(k*window,x=t,axis=1)
        co=simpson(k*compact,x=t,axis=1)
        sample.append(dict(L=L,gaussian=combined(ga,q,qd,zeta),compact=combined(co,q,qd,zeta),
                           compact_free=q*co[0],compact_optimized=optimal(co,qd,zeta)))
    return dict(spectral={key:S[key] for key in ('hc','hw','bc','dc','dw','dy','bm','dm')},
                support_pmax=Pmax,support_energy_max=Emax,
                exact_free=ef,exact_cross=cross,complete=out,finite=sample,algebra=algebra())
if __name__=='__main__':print(json.dumps(runs(),indent=2))
