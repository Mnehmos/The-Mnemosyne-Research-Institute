"""Sharp one-point Pauli bound on A0^2/n (positive Dirac band, no sea)."""
import json
import math
import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import minimize_scalar
from source_cp065 import alpha,beta,g5,sigma

def moments(m):
    # Units Lambda=1. Trace of free positive projector <= two spin states.
    if not m:return .0
    if m<2:
        return 1.5*m*(np.hypot(1.,m)-m*m*np.arcsinh(1/m))
    x,w=roots_legendre(80);q=(x+1)/2
    return float(1.5*np.dot(w,q*q*m/np.hypot(q,m)))

def cap(m,zeta,mode='sharp'):
    eta=moments(m);s=np.sqrt(max(0,1-eta**2))
    frac={'sharp':s*s/(1+s),'density':1.,'off':0.}[mode]
    return float(zeta*frac/(2*np.pi)),float(frac)

def checks():
    rng=np.random.default_rng(75075)
    out=[]
    orient=np.r_[np.eye(3),-np.eye(3)]
    x,q=roots_legendre(160);p=(1+x)/2;w=q/2*p*p/(2*np.pi**2)
    for m in (0.,.01,.25,1.,4.,40.):
        eta=moments(m);s=np.sqrt(1-eta**2)
        c=1/(12*np.pi**2);W=c*(np.eye(4)+eta*beta)
        C=np.concatenate([np.sqrt(ww/6)*.5*(np.eye(4)+(m*beta+v*np.einsum('k,kij->ij',o,alpha))/np.hypot(m,v))
                          for v,ww in zip(p,w) for o in orient],axis=1)
        proj=C@C.conj().T
        er=np.max(abs(proj-W))
        assert er<1e-15,(m,eta,er,proj.diagonal(),W.diagonal())
        d,U=np.linalg.eigh(W);Sq=(U*np.sqrt(d))@U.conj().T;Isq=(U/np.sqrt(d))@U.conj().T
        t=np.sqrt(2*s/(1+s))
        B=Sq@(2*t*g5-t*t*np.eye(4))@Sq
        ee,V=np.linalg.eigh(B);G=V[:,ee>0]@V[:,ee>0].conj().T
        F=Sq@G@Sq
        ni=np.trace(F).real;Ax=np.trace(F@g5).real
        Ai=[np.trace(F@q).real for q in sigma]
        maxfrac=s*s/(1+s)
        assert abs(Ax/ni-t)<2e-12 and abs(Ax*Ax/(ni*4*c)-maxfrac)<3e-13 and max(abs(np.array(Ai)))<1e-15
        dp,Up=np.linalg.eigh(proj)
        isom=C.conj().T@((Up/np.sqrt(dp))@Up.conj().T)
        assert np.max(abs(isom.conj().T@isom-np.eye(4)))<2e-11
        # The finite positive-band eval lift realizes the maximizing local covariance.
        assert np.max(abs((C@isom)@G@(C@isom).conj().T-F))<2e-15
        def fun(t):
            return -np.linalg.eigvalsh(Sq@(2*t*g5-t*t*np.eye(4))@Sq).clip(0).sum()/(4*c)
        opt=minimize_scalar(fun,bounds=(0.,1.),method='bounded',options={'xatol':1e-13})
        assert abs(opt.fun+maxfrac)<1e-12
        randmax=0.
        for _ in range(300):
            M=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
            Q,_=np.linalg.qr(M);occ=rng.random(4)
            X=Sq@(Q*occ)@Q.conj().T@Sq
            a=np.trace(X@g5).real;n=np.trace(X).real
            randmax=max(randmax,a*a/(4*c*n))
        assert randmax<maxfrac+1e-13
        zeta=.01;mu,frac=cap(m,zeta)
        out.append(dict(m=m,eta=eta,s=s,sharp_fraction=frac,numerical_fraction=-opt.fun,occ_at_opt_over_nmax=ni/(4*c),
                        A0_at_opt_over_nmax=Ax/(4*c),random_max=randmax,eval_cov_error=er,
                        zeta=zeta,subtract_per_particle=mu,max_binding_over_free_energy=mu/m if m else None))
    return out
if __name__=='__main__':print(json.dumps(checks(),indent=2))
