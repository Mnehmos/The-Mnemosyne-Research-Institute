import json,sys
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline,CubicHermiteSpline,BPoly
from scipy.integrate import solve_ivp
from scipy.special import roots_legendre,spherical_jn,expit
from scipy.optimize import brentq
Z=np.array([[0.,1.],[-1.,0.]])
sx=np.array([[0.,1.],[1.,0.]])
Ar=1j*Z
q=1/(8*np.pi*.01*50.**2)
jet=np.load('jet_profiles.npz');rr=jet['radius']
Us=BPoly.from_derivatives(rr,np.stack([jet['U'],jet['Ur'],jet['Urr']],axis=1).tolist())
Ut=CubicHermiteSpline(rr,jet['Ut'],jet['Utr'])
L1=CubicHermiteSpline(rr,jet['Lt'],jet['Ltr'])
L2=CubicSpline(rr,jet['logLtt'])
def step(x):
    if np.ndim(x)==0 and (x<=0 or x>=1): return float(x>=1)
    z=np.clip(x,1e-8,1-1e-8)
    return expit(1/(1-z)-1/z)
def nodes(l,R,K):
    a=np.arange(max(.2,l),R*K+.24,.22); v=spherical_jn(l,a)
    r=[brentq(lambda x:spherical_jn(l,x),a[j],a[j+1],xtol=2e-12)/R
       for j in np.flatnonzero(v[1:]*v[:-1]<0)]
    return np.array([x for x in r if x<K])
def obs(G):
    DC=G[2:4,:2];EC=G[4:6,:2]
    return np.array([np.trace(EC).real,np.trace(Z@DC).real,
                     .5*np.trace(-1j*DC+Ar@EC).real])
def stress_setup(k,RB,pmax,nq,radii,filters):
    l=abs(k)-(k<0);ll=abs(k)-(k>0);l0=min(l,ll)
    p=nodes(l0,RB,pmax);M=len(p); pr=np.r_[p,-p]
    norm=1/(RB**1.5*abs(spherical_jn(l0+1,RB*p)))
    def both(r):
        z=r[:,None]*p
        a=spherical_jn(l,z);b=-np.sign(k)*spherical_jn(ll,z)
        ar=a+z*spherical_jn(l,z,True);br=b-np.sign(k)*z*spherical_jn(ll,z,True)
        f=np.stack((a,b))*r[None,:,None]*norm
        d=np.stack((ar,br))*norm
        F=np.concatenate([f,f*np.array([1.,-1.])[:,None,None]],axis=2)
        D=np.concatenate([d,d*np.array([1.,-1.])[:,None,None]],axis=2)
        return F,D
    X,w=roots_legendre(nq);r=55+20*X;w*=20
    F,D=both(r)
    h=np.einsum('ij,jrn->irn',Z,D)-k*np.einsum('ij,jrn->irn',sx,F)/r[None,:,None]
    assert float(np.max(abs(h-F*pr)))<1e-9
    cut=step((r-35)/7)*step((75-r)/7)
    F=F*np.sqrt(w)[None,:,None];D=D*np.sqrt(w)[None,:,None]
    # Complex BLAS up-front lead coefficients; no conversion inside the ODE.
    F=F.astype(complex);D=D.astype(complex)
    Fa=F.transpose(0,2,1);Da=D.transpose(0,2,1)
    aa,bb=Us(r),Ut(r);cc,dd=L1(r),L2(r)
    def apply(V,t,T,amp):
        ch=step((t+T)/(.75*T)); u=cut*ch*(aa+t*bb); Wm=np.expm1(cut*ch*(t*cc+.5*t*t*dd))
        fv=F@V; dv=D@V
        def mv(X):return u[:,None]*X+Wm[:,None]*np.stack([1j*X[1],-1j*X[0]])
        return pr[:,None]*V-.5j*amp*((Fa@mv(dv)).sum(0)-(Da@mv(fv)).sum(0))
    v0=[]; raw=[]
    for r0 in radii:
        f,d=both(np.array([r0]));d=d[:,0]/r0-f[:,0]/r0**2;f=f[:,0]/r0
        e=f*pr
        for P in filters:
            s=np.exp(-.5*(pr/P)**4) if P else np.ones_like(pr)
            f1,d1,e1=f*s,d*s,e*s
            a=np.concatenate([f1.T,d1.T,e1.T],axis=1).astype(complex)
            v0.append(a);raw.append([f1,d1,e1])
    v0=np.concatenate(v0,axis=1)
    # Exact independent trace control for rho,p,j in each numerical block, at nonzero coherence.
    cf,cd,ce=raw[0];rng=np.random.default_rng(13)
    y=rng.normal(size=2*M)+1j*rng.normal(size=2*M);y/=np.linalg.norm(y)
    n=cf@y;der=cd@y;en=ce@y
    direct=np.array([np.vdot(n,en).real,np.vdot(n,Z@der).real,.5*np.vdot(n,-1j*der+Ar@en).real])
    a=v0[:,:6].conj().T@y
    assert max(abs(direct-obs(a[:,None]*a[None,:].conj())))<1e-11
    def run(T,tol,amp=1.):
        fun=lambda t,v:(-1j*apply(v.reshape(v0.shape),t,T,amp)).ravel()
        sol=solve_ivp(fun,(0.,-T),v0.ravel(),method='DOP853',rtol=tol,atol=tol/300,max_step=.12)
        assert sol.success
        fw=sol.y[:,-1].reshape(v0.shape)
        gram=float(np.max(abs(fw.conj().T@fw-v0.conj().T@v0))/np.max(abs(v0.conj().T@v0)))
        assert gram<1e-6
        neg=fw[M:]
        G=[neg[:,i:i+6].conj().T@neg[:,i:i+6] for i in range(0,fw.shape[1],6)]
        return np.array(G),gram
    return run
def row(run,k,Tup,rtol):
    out={};err=0
    for T in Tup:
        G,gram=run(T,rtol)
        out[T]=G;err=max(err,gram)
    dif=np.array([out[4]-out[1],out[1]-out[.25]])
    # Orthogonal magnetic multiplicity 2|k|, parity ×2 added later (validated separately).
    ans=np.array([[obs(g)*(2*abs(k))/(4*np.pi*q) for g in v] for v in dif])
    return ans,err
mode=sys.argv[1] if len(sys.argv)>1 else 'main'
if mode=='main':
    settings=[(112,2.8,170,72),(136,4.2,220,72)]
elif mode=='high':
    settings=[(136,5.5,275,24),(168,5.5,275,24)]
elif mode=='filtertail':
    settings=[(136,4.2,220,112)]
elif mode=='sparse':
    settings=[(136,4.2,220,120),(168,5.5,290,120)]
else:raise ValueError(mode)
radii=[50.]; filters=[1.25] if mode=='filtertail' else [0.,1.25]
all=[]
for rb,pmax,nq,kmax in settings:
    if mode=='sparse':
        ks=[1,8,16,32,48,56,64,72,80,88,96,104,112,120]
    elif mode=='filtertail':ks=list(range(73,kmax+1))
    else:ks=list(range(1,kmax+1))
    batch=[]
    for k in ks:
        rf=stress_setup(k,rb,pmax,nq,radii,filters)
        val,gm=row(rf,k,[.25,1.,4.],5e-9)
        if k in [1,16]:
            tr=stress_setup(-k,rb,pmax,nq,radii,filters)
            zz,g=row(tr,-k,[.25,1.,4.],5e-9)
            assert np.max(abs(zz-val))<3e-8
            fla1,_=rf(1,5e-10,0.);fla2,_=rf(4,5e-10,0.)
            assert max(abs(obs(G)).max() for G in fla1-fla2)<5e-10
        batch.append(dict(kappa=k,delta_over_q=val.tolist(),transport_gram_error=gm))
        if mode=='sparse' or k%8==0:
            print(mode,rb,pmax,k,np.round(val,6).tolist(),flush=True)
        data=dict(box=rb,cutoff=pmax,quadrature=nq,radii=radii,filters=filters,rows=batch)
        Path(mode+'.json').write_text(json.dumps(all+[data],indent=2)+'\n')
    all.append(data)
