import json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import roots_legendre
from cp091_source import setup,basis,amps,C
def rk(rhs,span,y0,tol):
    return solve_ivp(rhs,span,y0,rtol=tol,atol=tol/10,dense_output=True,method='DOP853')
def vaidya(tag,r0,tol):
    mass={
      'vacuum_pos':lambda v:(.17,0.),
      'vacuum_neg':lambda v:(-.17,0.),
      'cross_zero':lambda v:(.22-.62*v,-.62),
      'negative_null_cross_positive_mass':lambda v:(.32-.11*v,-.11),
      'positive_null_cross_positive_mass':lambda v:(.13+.12*v,.12),
      'cross_trapping_surface':lambda v:(.52-.55*v,-.55)
    }[tag]
    # Independent geodesic eq plus stress integral and null contraction.
    def df(L,z):
        v,r,A,Q,Cx,Cm,Cy=z;m,md=mass(v);f=1-2*m/r
        x=A*f/2;y=-2/A
        T=md*A*A/(4*np.pi*r*r)
        return (A,x,-m*A*A/r**2,-1.,-4*np.pi*r*T,-2*np.pi*r*r*T*y,-2*m/r**2)
    sol=rk(df,[0.,.42],[0.,r0,1.,0.,0.,0.,0.],tol)
    t=np.linspace(0,.42,251);v,r,A,Q,Cx,Cm,Cy=sol.sol(t);m,_=mass(v);m=np.zeros_like(v)+m;x=(1-2*m/r)*A/2;y=-2/A
    residual=max(np.max(np.abs(r*y-r[0]*y[0]-Q)),np.max(abs(x-x[0]-Cx)),np.max(abs(m-m[0]-Cm)),np.max(abs(y-y[0]-Cy)))
    assert residual<1e-7 and max(y)<0
    return dict(model=tag,tol=tol,res=float(residual),ranges=dict(x=[float(min(x)),float(max(x))],y=[float(min(y)),float(max(y))],m=[float(min(m)),float(max(m))]))
def FLRW(tag,tol):
    if tag=='deSitter':
        F=lambda t:(np.exp(t),np.ones_like(t),np.zeros_like(t))
        chi0=.2; S=0.
    elif tag=='closed_deSitter_bounce':
        F=lambda t:(np.cosh(t),np.tanh(t),1/np.cosh(t)**2)
        chi0=.81; S=1.
    elif tag=='dust_contract':
        F=lambda t:((2-t)**(2/3),-2/(3*(2-t)),-2/(3*(2-t)**2))
        chi0=.2; S=0.
    else:
        F=lambda t:(np.sqrt(2+t),1/(2*(2+t)),-1/(2*(2+t)**2))
        chi0=.2; S=0.
    def bare(t,chi):
        a,H,Ht=F(t)
        r=a*(chi if S==0 else np.sin(chi))
        c=1. if S==0 else np.cos(chi)
        x=(H*r+c)/a;y=a*(H*r-c)
        m=(H*H+S/a**2)*r**3/2
        P=3*H*H+Ht+2*S/a**2 # 4 pi (rho-p)
        N=-Ht+S/a**2 # 4 pi (rho+p)
        return a,r,x,y,m,P,N
    def df(t,Z):
        _,chi,*_=Z;a,r,x,y,m,P,N=bare(t,chi)
        return (a,1/a,a*(-1+r*r*P),a*(-r*N/a**2),a*r*r*(P*x-N*y/a**2)/2,a*(r*P-2*m/r**2))
    start,end=(-.5,1.2) if S else (0.,1.)
    sol=rk(df,[start,end],[0.,chi0,0.,0.,0.,0.],tol)
    t=np.linspace(start,end,251);L,chi,Q,Cx,Cm,Cy=sol.sol(t);a,r,x,y,m,P,N=bare(t,chi)
    err=max(np.max(abs(r*y-r[0]*y[0]-Q)),np.max(abs(x-x[0]-Cx)),np.max(abs(m-m[0]-Cm)),np.max(abs(y-y[0]-Cy)))
    assert err<1e-7
    return dict(model=tag,tol=tol,res=float(err),start=[float(x[0]),float(y[0])],end=[float(x[-1]),float(y[-1])],anti_trapped_count=int(np.sum((x>0)&(y>0))))
def testdirac(R,nq=180):
    W=.689;X,w=roots_legendre(112);t=W*X;r=R+t;S=setup(nq)
    B=basis(R,t,r,S);C0=B[:,0]-B[:,1]
    # Exact angular identity for a CP091 spin-filled j=1/2 multiplet.
    def one(T):
        (ap,bp),*_=amps(T,r,R,S[0],1);(an,bn),*_=amps(T,r,R,S[1],-1)
        diag=2*C/r*np.real(ap.conj()*bp-an.conj()*bn)
        coh=-2*C/r*np.real(ap.conj()*bn+bp.conj()*an)
        return np.array([diag,coh])
    C1=one(t)+one(-t)
    err=float(np.max(np.abs(C0-C1)*r*r))
    assert err<1e-11,err
    J=(4*np.pi*r*r*C1)@w*W
    def asym(t):
        vals=[]
        for k,ww,g in S:
            P=np.exp(-1j*t[:,None]*k)
            vals.append((P@(ww*g),P@(ww*g/k)))
        (g0,gm),(h0,hm)=vals
        return C/2*np.array([np.real(g0.conj()*gm+h0.conj()*hm),-np.real(g0*hm-gm*h0)])
    asymint=4*np.pi*W*(asym(2*t)+asym(np.zeros_like(t)))@w
    occ=.0001;K=occ*J[0]+np.sqrt(occ*(1-occ))*J[1]
    return dict(R=R,nq=nq,angular_reconstruction_error=err,component_integrals=J.tolist(),
                R2_scaled=(R**2*J).tolist(),asymint=asymint.tolist(),physical_cross=float(K),
                needed=R+W,physical_cross_fraction=float(K/(R+W)),
                flat_cross_sup_abs=(np.max(abs(4*np.pi*r*r*C1),axis=1)).tolist())
if __name__=='__main__':
    out={}
    out['vaidya']=[vaidya(s,r,t) for s,r in [('vacuum_pos',.8),('vacuum_neg',.8),('cross_zero',.8),('negative_null_cross_positive_mass',.8),('positive_null_cross_positive_mass',.8),('cross_trapping_surface',.8)] for t in [2e-9,2e-12]]
    out['flrw']=[FLRW(s,t) for s in ['deSitter','closed_deSitter_bounce','dust_contract','radiation_expansion'] for t in [2e-9,2e-12]]
    out['dirac']=[testdirac(R,n) for R,n in [(30,160),(100,180),(100,240),(300,240),(900,360),(2700,480)]]
    assert max(abs(np.array(out['dirac'][-1]['R2_scaled'])-out['dirac'][-1]['asymint']))<.0002
    assert out['flrw'][1]['anti_trapped_count']>0
    print(json.dumps(out,indent=2))
