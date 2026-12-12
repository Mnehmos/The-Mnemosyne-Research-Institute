"""CP069: flat-free spectral comparator, followed by a proper-flat Cauchy diagnostic."""
import json
import numpy as np
from scipy.special import spherical_jn as j
from scipy.integrate import solve_ivp, cumulative_simpson, simpson
from scipy.signal import find_peaks
from numpy.polynomial.legendre import leggauss
from source_cp065 import M, GN, g, shell, dens, checkstress
R=10*np.sqrt(2)/9; X=3/(40*np.pi); k=.5
def phase(r,y):
    return [dens(r,R)/(4*k*X)-M*(1-k*k)/(2*k)-np.sin(2*y[0])/r+4*g*k*X*shell(r,R)[0]**2]
def shape():
    return [solve_ivp(phase,(R,b),[0.],dense_output=True,rtol=4e-14,atol=1e-15,
                      max_step=R/500,method='DOP853').sol for b in (.8*R,1.1*R)]
def gl(n,a,b):
    t,w=leggauss(n);return (a+b)/2+(b-a)/2*t,w*(b-a)/2
def seed(r,sol):
    chi,co,chip=shell(r,R)
    if chi==0:return np.zeros(4),np.zeros(4),co
    t=sol[int(r>=R)](r)[0];tp=phase(r,[t])[0]; c,s=np.cos(t),np.sin(t)
    u=np.sqrt(X)*np.array([chi*c,chi*s,k*chi*c,k*chi*s])
    d=np.sqrt(X)*np.array([chip*c-chi*s*tp,chip*s+chi*c*tp,k*(chip*c-chi*s*tp),k*(chip*s+chi*c*tp)])
    return u,d,co
def analytic_tensor(v,d,r,c):
    a,b,u,w=v;ap,bp,up,wp=d
    A=4*(a*u+b*w)
    H=2*(a*a+b*b-u*u-w*w)+2*(a*(wp+2*w/r)-b*up+u*(bp+2*b/r)-w*ap)
    P=2*(a*wp-b*up+u*bp-w*ap)
    delta=-g*A*A*c
    return np.array([H+delta,P+delta,A])
def run(cap,nr,h,dr):
    sol=shape()
    splits=R*np.array([.8,.97,1.,1.03,1.10])
    rw=np.column_stack([gl(nr,a,b) for a,b in zip(splits[:-1],splits[1:])])
    r,w=rw
    uv=np.array([seed(x,sol)[0] for x in r])
    iw=4*np.pi*w*r*r
    N=np.dot(iw,2*np.sum(uv**2,axis=1))
    p=np.linspace(0,cap,2*int(np.ceil(cap/h/2))+1);E=np.hypot(M,p)
    A=j(0,p[:,None]*r)@(iw*uv[:,0]); B=j(1,p[:,None]*r)@(iw*uv[:,1])
    f=(A[:,None]+B[:,None]*np.array([1.,-1.]))
    # matrix in the upper/lower Dirac index for both helicities
    HH=np.zeros((len(p),2,2,2))
    HH[:,:,0,0]=M; HH[:,:,1,1]=-M
    HH[:,:,0,1]=HH[:,:,1,0]=p[:,None]*np.array([1.,-1.])
    src=f[:,:,None]*np.array([1.,k])
    plus=(src+np.einsum('phis,phs->phi',HH,src)/E[:,None,None])/2
    mi=src-plus
    P=np.eye(2)[None,None,:,:]/2+HH/(2*E[:,None,None,None])
    err=float(np.max(np.abs(P@P-P)))
    er2=float(np.max(np.abs(np.einsum('phi,phi->ph',plus,mi))))
    occ=lambda v: np.sum(v*v,axis=-1)
    theory=(1-((1-k*k)*M+2*k*p[:,None]*np.array([1.,-1.]))/((1+k*k)*E[:,None]))/2
    assert np.max(np.abs(occ(mi)-theory*occ(src)))<1e-14
    assert max(err,er2)<1e-13
    meas=p*p/(2*np.pi**2)
    intp=lambda val: simpson(meas[:,None]*val,x=p,axis=0)
    Np,Nm=intp(occ(plus)),intp(occ(mi))
    Ep,Em=intp(E[:,None]*occ(plus)),intp(E[:,None]*occ(mi))
    kdot=lambda u: np.column_stack(((u[:,0,0]+u[:,1,0])/2,(u[:,0,0]-u[:,1,0])/2,
                                    (u[:,0,1]+u[:,1,1])/2,(u[:,0,1]-u[:,1,1])/2))
    s1=kdot(plus); s0=kdot(src)
    # Simpson weights for uniform p, even number of intervals.
    weights=np.full(len(p),2.);weights[1::2]=4;weights[[0,-1]]=1
    ws=((p[1]-p[0])/3)*weights*meas
    def inverse(sc,rs):
        vw=np.empty((len(rs),4));dw=vw.copy()
        for lo in range(0,len(rs),48):
            rr=rs[lo:lo+48];x=rr[:,None]*p
            for l in range(2):
                vw[lo:lo+len(rr),l::2]=j(l,x)@(ws[:,None]*sc[:,l::2])
                dw[lo:lo+len(rr),l::2]=j(l,x,True)@((ws*p)[:,None]*sc[:,l::2])
        return vw,dw
    rt=np.linspace(.8*R,1.10*R,121)
    a0,d0=inverse(s0,rt); exact=np.array([(seed(x,sol)[0],seed(x,sol)[1]) for x in rt])
    recon=[float(np.max(abs(a0-exact[:,0]))),float(np.max(abs(d0-exact[:,1])))]
    rs=R*np.linspace(1e-7,12.,2*int(np.ceil(6/dr))+1)
    v,d=inverse(s1,rs)
    at,apt=[x[0] for x in inverse(s1,np.array([R]))]
    scalar=np.array([seed(r,sol)[2]**2*dens(r,R) for r in rs])
    def get(scale):
        den,pr,A=np.array([analytic_tensor(scale*a,scale*b,r,1) for a,b,r in zip(v,d,rs)]).T
        den+=scalar;pr+=scalar
        q=cumulative_simpson(8*np.pi*rs**2*den,x=rs,initial=0)/rs
        u=8*np.pi*rs**2*(den+pr)
        peaks=find_peaks(q)[0]
        D,P,Astar=analytic_tensor(scale*at,scale*apt,R,1)
        T=checkstress(scale*at*np.array([1,1j,1,1j]),scale*apt*np.array([1,1j,1,1j]),[0,0,1],R,-g)[2]
        assert max(abs(D-T[0,0]),abs(P-T[3,3]),abs(T[0,3]))<1e-13
        # Random radial matrix check across the shell and far through the tail.
        for i in np.random.default_rng(69).integers(0,len(rs),120):
            S=checkstress(scale*v[i]*np.array([1,1j,1,1j]),scale*d[i]*np.array([1,1j,1,1j]),[0,0,1],rs[i],-g)[2]
            assert max(abs(den[i]-scalar[i]-S[0,0]),abs(pr[i]-scalar[i]-S[3,3]),abs(S[0,3]))<2e-13
        K0=sum(analytic_tensor(scale*at,scale*apt,R,0)[:2])*8*np.pi*R*R
        ib=(rs>=.8*R)&(rs<=1.1*R)
        return dict(scale=scale,R_d=8*np.pi*R*R*D,R_K=8*np.pi*R*R*(D+P),R_K_free=K0,A_R=Astar,
                    qR=np.interp(R,rs,q),min_q=float(min(q)),max_q=float(max(q)),at_max_q=float(rs[np.argmax(q)]/R),
                    last_rq=float(q[-1]*rs[-1]),min_density=float(min(den)),shell_min_K=float(min(u[ib])),
                    tail_norm_after_1p15R=float(simpson(8*np.pi*rs**2*np.sum(v*v,axis=1)*scale**2*(rs>=1.15*R),x=rs)),
                    q_local_peaks=[[float(rs[i]/R),float(q[i])] for i in peaks if q[i]>.5])
    mask=rs<R
    rs2=np.r_[rs[mask],R]
    v2=np.r_[v[mask],at[None,:]]
    d2=np.r_[d[mask],apt[None,:]]
    scall=np.r_[scalar[mask],0.]
    uu=np.array([analytic_tensor(a,b,r,0) for a,b,r in zip(v2,d2,rs2)])
    cub=lambda y: simpson(8*np.pi*rs2**2*y,x=rs2)/R
    C0,C1,C2=cub(scall),cub(uu[:,0]),cub(g*uu[:,2]**2)
    disc=C1*C1-4*C2*(1-C0)
    roots=np.roots([C2,-C1,1-C0])
    scenarios=[get(float(np.sqrt(x.real))) for x in roots if abs(x.imag)<1e-14 and x.real>0]
    density_disc=analytic_tensor(at,apt,R,0)[0]**2-4*g*analytic_tensor(at,apt,R,0)[2]**2/(8*np.pi*R*R)
    return dict(cap=cap,nr=nr,dp=float(p[1]),dr_R=float((rs[1]-rs[0])/R),norm=N,norm_plus=Np.tolist(),norm_minus=Nm.tolist(),
                energy_plus=Ep.tolist(),abs_energy_minus=Em.tolist(),parseval_rel=float((sum(Np+Nm)-N)/N),
                inverse_abs_errors=recon,projector_residuals=[err,er2],
                raw=get(1.),norm_matched=get(np.sqrt(N/sum(Np))),qR_scalar_linear_quartic=[C0,C1,C2],qR_root_comparators=scenarios,qR_discriminant=disc,density_tangent_discriminant=density_disc)
if __name__=='__main__':
    print(json.dumps([run(*a) for a in [(80,32,.1,.008),(160,54,.06,.004),(260,80,.04,.002),(400,112,.03,.001)]],indent=2))
