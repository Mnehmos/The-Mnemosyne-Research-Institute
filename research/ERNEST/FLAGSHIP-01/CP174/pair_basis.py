"""Exact on-shell packet coefficients + a separate analytic stationary-phase control."""
import json
import math
import numpy as np
from numpy.polynomial.legendre import leggauss
M=.75
RADIUS=.15
m=1.
alpha=1.
KSTAR=math.sqrt(m*m-M*M)
I2=np.eye(2,dtype=complex); I4=np.eye(4,dtype=complex)
S=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
Z=np.zeros_like(I2); G0=np.block([[I2,Z],[Z,-I2]])
G=np.stack([np.block([[Z,s],[-s,Z]]) for s in S])
e0=np.array([0.,0.,1.])
PI=math.pi

def bump(k,c):
    z=np.sum((k-c)**2,axis=-1)/RADIUS**2
    a=np.zeros_like(z); k=z<1
    a[k]=np.exp(1-1/(1-z[k]))
    return a

def grid(n):
    x,w=leggauss(n); phi=2*PI*(np.arange(n)+.5)/n
    a,b=np.meshgrid(x,phi,indexing='ij')
    d=np.stack([np.sqrt(1-a*a)*np.cos(b),np.sqrt(1-a*a)*np.sin(b),a],axis=-1).reshape(-1,3)
    return d,np.broadcast_to(w[:,None]*(2*PI/n),(n,n)).flatten()

def shell(p,q,n=180,parallel=False):
    ep,eq=np.sqrt(1+p@p),np.sqrt(1+q@q)
    et=ep+eq; P=p+q; ss=et*et-P@P
    root=np.sqrt(ss); ks=np.sqrt(max(ss/4-M*M,0.))
    u,w=grid(n); proj=u@P
    shift=ks*proj/(root*(et+root))
    k1=ks*u+(.5+shift[:,None])*P
    k2=-ks*u+(.5-shift[:,None])*P
    k01=et/2+ks*proj/root; k02=et/2-ks*proj/root
    assert max(np.max(abs(k01*k01-np.sum(k1*k1,axis=1)-M*M)),
               np.max(abs(k02*k02-np.sum(k2*k2,axis=1)-M*M)))<5e-13
    assert np.max(abs(k1+k2-P))<1e-14 and np.max(abs(k01+k02-et))<1e-14
    weight=bump(k1,KSTAR*e0)*bump(k2,(1 if parallel else -1)*KSTAR*e0)*w*ks/(16*PI**2*root)
    return ep,eq,weight,k01,k02,k1,k2,u

def exact_pair(p,q,n=180,parallel=False):
    ep,eq,w,k01,k02,k1,k2,_=shell(p,q,n,parallel)
    if not w.any():return np.zeros((2,2),complex)
    d1=M*M-2*(ep*k01-k1@p); d2=M*M-2*(ep*k02-k2@p)
    assert max(d1.max(),d2.max())<0
    c0=w@(k01/d1+k02/d2)
    c1=w@(k1/d1[:,None]+k2/d2[:,None])
    amp=4*alpha*alpha*m*(w.sum()*I4+m*(c0*G0-np.einsum('i,ijk->jk',c1,G)))
    up=np.sqrt(ep+1)*np.concatenate([I2,-np.einsum('i,ijk->jk',p,S)/(ep+1)],axis=1)
    vq=np.sqrt(eq+1)*np.concatenate([np.einsum('i,ijk->jk',q,S)/(eq+1),I2],axis=0)
    return up@amp@vq/np.sqrt(4*ep*eq)

def threshold(n):
    _,_,w,*_,u=shell(np.zeros(3),np.zeros(3),n)
    r=M**4/(2*m*m-M*M)**2
    C=w.sum()*np.eye(3)-(1-r)*np.einsum('s,si,sj->ij',w,u,u)
    assert np.linalg.eigvalsh(C).min()>0
    return C,r,w.sum()

def tangent_control():
    # Quadratic-dispersion comparator B = (p-q)g(p)g(q), g=exp(-p²/2s²),
    # and vacuum-pair stress comparator kernel (p_z-q_z). Common constants omitted.
    s=.3
    res=[]
    for t in [100,300,1000,3000,10000]:
        d=1/s**2+1j*t/m
        J0=(2*PI/d)**1.5
        J2=J0/d
        # Single Cartesian relative component; one branch integral then partner norm.
        C=2*J2*J0
        density=abs(J0)**2*(PI*s*s)**1.5*s*s/2
        res.append(dict(t=t, pop_t3=float(density*t**3), coh_t4_abs=float(abs(C)*t**4)))
    assert abs(res[-1]['coh_t4_abs']/(2*(2*PI)**3*m**4)-1)<4e-6
    return res

if __name__=='__main__':
    results=[]
    o=np.zeros(3)
    for n in [80,160,240]:
        C,r,w=threshold(n); b=exact_pair(o,o,n)
        assert np.max(abs(b))<1e-15
        dm=[]
        for h in [.01,.003,.001]:
            for j in [0,2]:
                q=np.eye(3)[j]*h
                ex=(exact_pair(o,q,n)-exact_pair(o,-q,n))/(2*h)
                # CP166 B=-2 C p_rel and rest external sqrt(4EpEq)=2m.
                pred=2*alpha*alpha*np.einsum('i,ijk->jk',C[:,j],S)
                rel=np.linalg.norm(ex-pred)/np.linalg.norm(pred)
                dm.append(dict(h=h,axis=j,relative_error=float(rel),norm=float(np.linalg.norm(ex))))
                if n==240 and h==.001: assert rel<.002
        ds=[]
        for h in [.01,.05,.1,.2,.3,.4]:
            ds.append(dict(qx=h,pair_norm=float(np.linalg.norm(exact_pair(o,np.array([h,0.,0.]),n)))))
        assert np.linalg.norm(exact_pair(o,np.array([.03,0,0]),n,parallel=True))==0
        results.append(dict(n=n,angular_weight=float(w),r=r,C=C.tolist(),
                            eig=np.linalg.eigvalsh(C).tolist(),derivatives=dm,partner_panel=ds))
    print(json.dumps(dict(M=M,KSTAR=KSTAR,radius=RADIUS,shape_norm_convention='unit peak; absorb external nonzero normalization',
                          pair_checks=results,comparator=tangent_control()),indent=2))
