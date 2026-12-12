"""Signed outward-shell checks for all high-j Pauli multiplets, no axial contact."""
import json,math
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize
from scipy.special import roots_legendre
from angular import inp, tr
from reconstruct import allj

def frame(R,n,nr,out,mu_star=0.,fixed_basis=False):
    m=.25
    p,w,E,a,b=inp(n,m)
    Ecost=E-mu_star
    assert Ecost.min()>0.
    E=E if fixed_basis else Ecost
    off=mu_star if fixed_basis else 0.
    s,w0=roots_legendre(nr)
    x=[0.];wts=[1.];ind=[]
    for lo,hi in zip(np.r_[0.,out[:-1]],out):
        panel=np.linspace(lo,hi,math.ceil((hi-lo)/2)+1)
        for aa,bb in zip(panel[:-1],panel[1:]):
            x.extend((aa+bb)/2+(bb-aa)/2*s)
            wts.extend((bb-aa)/2*w0)
        ind.append(len(x))
    x=np.array(x);wts=np.sqrt(wts)
    Kmax=int(np.ceil(R+max(out)+12*(R+max(out))**(1/3)+18))
    y=np.outer(R+x,p)
    J=allj(y,Kmax)*y
    norm=np.sqrt(2*w/np.pi)
    sectors=[]
    for K in range(1,Kmax+1):
        for sign in (-1,1):
            X=np.vstack([(J[K-(sign<0)]*a*norm)*wts[:,None],
                         (J[K-(sign>0)]*b*norm*(-sign))*wts[:,None]])
            W=np.concatenate([X,X*E],axis=0)
            G=W@W.T
            lam,V=eigh(G)
            kept=lam>1e-14
            if not np.any(kept):
                sectors.append(dict(Z=np.zeros((1,1)),D=np.zeros((1,1)),Cs=np.zeros((len(ind),1,1)),Eshort=np.eye(1),
                                  Vnorm=float(np.linalg.norm(W)),ds=float(np.linalg.norm(W)),K=K,u=1))
                continue
            Q,_=np.linalg.qr(W.T@V[:,kept]/np.sqrt(lam[kept]))
            Y=W@Q
            er=np.linalg.norm(W-Y@Q.T); f=np.linalg.norm(W)
            S=len(x)
            X0=Y[[0,S]];Y0=Y[[2*S,3*S]]-off*X0
            sym=lambda X,E:(X.T@E)+(E.T@X)
            Z=X0.T@np.array([[m,-sign*K/R],[-sign*K/R,-m]])@X0
            D=sym(X0,Y0)
            cm=[]
            for k,L in zip(ind,out):
                ids=np.r_[1:k,S+1:S+k]
                cm.append(sym(Y[ids],Y[2*S+ids]-off*Y[ids])/L)
            sectors.append(dict(Z=Z,D=D,Cs=np.array(cm),Eshort=np.linalg.inv(Q.T@(Q/Ecost[:,None])),
                                Vnorm=f,ds=er,K=K,u=len(Z)))
    return dict(out=out,R=R,m=m,Kmax=Kmax,Es=sectors,n=n,nr=nr,mu_star=mu_star,feature_diagonal_shift=off)

def audit(B,zeta,fixed=None):
    R=B['R'];m=B['m'];oo=B['out'];Kmax=B['Kmax']
    ss=B['Es'];H=max(c["u"] for c in ss)
    mat=np.zeros((len(ss),3+len(oo),H,H))
    for j,c in enumerate(ss):
        d=c['u'];K=c["K"]
        mat[j,:2,:d,:d]=2*K*zeta*np.stack((c["Z"],c["D"]))
        mat[j,2:2+len(oo),:d,:d]=2*K*zeta*c['Cs']
        mat[j,-1]=-1e-3*np.eye(H)
        mat[j,-1,:d,:d]=4*K*zeta/R*c["Eshort"]
        # Padding is zero in every physical operator; positive dummy cost is harmless.
        for i in range(d,H):mat[j,-1,i,i]=1.
    A=mat[:,0].copy();C=mat[:,1:].copy()
    rhs=np.r_[1.,np.ones(len(oo)),2.]
    # Use analytic energy and real q relaxations; numerical projection error
    # allowance is returned separately from the exact compressed dual value.
    def fun(y,tau=None):
        M=A-np.einsum('i,kiab->kab',y,C,optimize=True)
        e,V=np.linalg.eigh(M)
        if tau is not None:
            ep=tau*np.logaddexp(0.,e/tau);f=np.exp(-np.logaddexp(0.,-e/tau))
        else:
            ep=e.clip(0.);f=e>0
        W=(V*f[:,None,:])@V.transpose(0,2,1)
        df=rhs-np.einsum('kiab,kab->i',C,W)
        return float(np.sum(ep)+y@rhs),df
    x=np.r_[.25,np.ones(len(oo))*.10,.2] if fixed is None else np.array(fixed)
    cand=[(fun(x)[0],x)]
    for t in (() if fixed is not None else (2e-4,2e-5,1e-6,2e-8)):
        k=minimize(lambda a:fun(a,t),x,jac=True,bounds=[(0,None)]*len(x),method='L-BFGS-B',
                   options=dict(maxiter=190,ftol=3e-13,gtol=1e-10))
        x=k.x
        cand.append((fun(x)[0],x))
    z,y=min(cand,key=lambda a:a[0])
    # In the full W feature matrix, use an operator norm bound on coefficients:
    # local trace, local density cross, and normalized shell prefixes.
    er=0.
    for c in ss:
        K=c['K']
        h=math.hypot(m,K/R)+(1+2*B["feature_diagonal_shift"])*(y[0]+np.dot(y[1:-1],1/np.asarray(oo)))
        er+=2*K*zeta*h*c['ds']*(2*c["Vnorm"]-0.*c["ds"])
    # All discarded angular sectors, using z-tD plus absolute shell traces.
    L0=math.ceil((R+max(oo)+Kmax)/2)
    RR=R+max(oo)
    bb=(2*L0+3)/RR;a=2/(bb+math.sqrt(bb*bb-4));r=a*a
    K0=Kmax+1
    s1=K0/(1-r)+r/(1-r)**2
    s2=K0*K0/(1-r)+2*K0*r/(1-r)**2+r*(1+r)/(1-r)**3
    angular=16*zeta/(3*np.pi)*RR*RR*r**(Kmax-L0)*((m+2*math.hypot(1,m)*(y[0]+sum(y[1:-1])))*s1+s2/R)
    return dict(R=R,n=B['n'],nr=B['nr'],zeta=zeta,out=oo,Kmax=Kmax,rank=H,
        upper_compressed=z,mu_star=B["mu_star"],projected_frame_trace_allowance=er,omitted_angular_allowance=angular,
        numerical_upper=z+er+angular,y=y.tolist())

if __name__=='__main__':
 for R,zeta in [(480.,.01),(640.,.003)]:
    for n,nr in [(int(.68*R)+32,6),(int(.77*R)+48,8)]:
        print(json.dumps(audit(frame(R,n,nr,(2.,4.,8.,16.)),zeta)),flush=True)
