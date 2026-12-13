import json,sys
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline,CubicHermiteSpline,BPoly
from scipy.integrate import solve_ivp
from scipy.special import roots_legendre,spherical_jn,expit
from scipy.optimize import brentq
from scipy.linalg import eigvalsh
from numpy.polynomial.legendre import legvander
Z=np.array([[0.,1.],[-1.,0.]])
sx=np.array([[0.,1.],[1.,0.]])
Ar=1j*Z
jet=np.load('jet_profiles.npz')
rr=jet['radius']
Us=BPoly.from_derivatives(rr,np.stack([jet['U'],jet['Ur'],jet['Urr']],axis=1).tolist())
Ut=CubicHermiteSpline(rr,jet['Ut'],jet['Utr'])
L1=CubicHermiteSpline(rr,jet['Lt'],jet['Ltr'])
L2=CubicSpline(rr,jet['logLtt'])
fpath=sys.argv[1] if len(sys.argv)>1 else 'probe_coefficients.npz'
def probes_extract(fpath):
    F=np.load(fpath)['covariance']
    Nk=len(F)//2;ks=[-1,1,-16,16,-40,40]
    x,w=roots_legendre(F.shape[-1]);p=(x+1)/2
    elements=[]
    for k in ks:
        l=abs(k)-(k<0);ll=abs(k)-(k>0)
        K=F[abs(k)-1+(Nk if k<0 else 0)]
        candidates=[K@(spherical_jn(ang,50*p)*p*np.sqrt(w/(2*np.pi))) for ang in (l,ll)]
        v=max(candidates,key=np.linalg.norm); nv=np.linalg.norm(v)
        assert nv>1e-9
        elements.append(v/nv)
    np.savez_compressed('probe_coefficients.npz',kappa=ks,x=x,w=w,cart=np.array(elements))
if len(sys.argv)>1:probes_extract(fpath)
probes=np.load('probe_coefficients.npz')
def step(x):
    if np.ndim(x)==0 and (x<=0 or x>=1): return float(x>=1)
    z=np.clip(x,1e-8,1-1e-8)
    return expit(1/(1-z)-1/z)
def nodes(l,R,K):
    a=np.arange(max(.2,l),R*K+.24,.22); v=spherical_jn(l,a)
    r=[brentq(lambda x:spherical_jn(l,x),a[j],a[j+1],xtol=2e-12)/R
       for j in np.flatnonzero(v[1:]*v[:-1]<0)]
    return np.array([x for x in r if x<K])
def basis(k,B,K,nq):
    l=abs(k)-(k<0);ll=abs(k)-(k>0);l0=min(l,ll)
    p=nodes(l0,B,K);M=len(p)
    norm=1/(B**1.5*abs(spherical_jn(l0+1,B*p)))
    def both(r):
        z=r[:,None]*p
        a=spherical_jn(l,z);b=-np.sign(k)*spherical_jn(ll,z)
        ar=a+z*spherical_jn(l,z,True);br=b-np.sign(k)*z*spherical_jn(ll,z,True)
        f=np.stack((a,b))*r[None,:,None]*norm
        d=np.stack((ar,br))*norm
        # first block positive E, second block negative E: flip lower component.
        F=np.concatenate([f,f*np.array([1.,-1.])[:,None,None]],axis=2)
        D=np.concatenate([d,d*np.array([1.,-1.])[:,None,None]],axis=2)
        return F,D
    pr=np.r_[p,-p]
    X,w=roots_legendre(nq);r=55+20*X;w*=20
    F,D=both(r)
    h=np.einsum('ij,jrn->irn',Z,D)-k*np.einsum('ij,jrn->irn',sx,F)/r[None,:,None]
    ode=float(np.max(abs(h-F*pr)))
    assert ode<1e-9
    cut=step((r-35)/7)*step((75-r)/7)
    Zout=both(np.array([B]))[0][1 if k>0 else 0,0]
    assert max(abs(Zout))<1e-10
    # Independent normalization and orthogonality check across chosen signs and root indices.
    inds=np.unique([0,M//2,M-1,M,M+M//2,2*M-1]);X,wg=roots_legendre(950)
    fg=both((X+1)*B/2)[0][:,:,inds]
    gram=np.einsum('arn,r,arm->nm',fg,wg*B/2,fg)
    egram=float(np.max(abs(gram-np.eye(len(inds)))))
    assert egram<2e-8
    p0=np.flatnonzero(probes['kappa']==k)[0]
    x0,w0,v0=probes['x'],probes['w'],probes['cart'][p0]
    vpol=((legvander(np.clip(2*p-1,-1,1),len(x0)-1)*(np.arange(len(x0))+.5))
          @legvander(x0,len(x0)-1).T)@(v0*np.sqrt(w0))
    vpol=vpol*(np.sin(np.pi*np.clip(p,0,1))**2)*(p<1)
    # This intentionally uses a smooth taper of the CP130-derived probe, not its full covariance.
    a0=np.exp(-.5*((p-.78)/.105)**2)*np.sin(np.pi*np.clip(p,0,1))**2*(p<1)
    a0=a0*np.exp(-1j*p*50)*np.ones_like(vpol)
    bothv=np.stack([a0,vpol],axis=1).astype(complex)
    bothv/=np.linalg.norm(bothv,axis=0)
    v0=np.zeros((2*M,2),complex);v0[:M]=bothv
    # Weighted basis gives exact numerical Hermiticity of the projected perturbation.
    F=F*np.sqrt(w)[None,:,None];D=D*np.sqrt(w)[None,:,None]
    aa,bb=Us(r),Ut(r);cc,dd=L1(r),L2(r)
    def make(t,T):
        ch=step((t+T)/(.75*T))
        u=cut*ch*(aa+t*bb); Wm=np.expm1(cut*ch*(t*cc+.5*t*t*dd))
        return u,Wm
    def apply(V,t,T,amp=1.):
        u,dw=make(t,T)
        fv=F@V; dv=D@V
        def mv(X):return u[:,None]*X+dw[:,None]*np.einsum('ab,brd->ard',Ar,X)
        h=pr[:,None]*V-.5j*amp*((F.transpose(0,2,1)@mv(dv)).sum(0)
                             -(D.transpose(0,2,1)@mv(fv)).sum(0))
        return h
    def run(T,rtol,amp=1.,back=True):
        interval=(0,-T) if back else (-T,0)
        fun=lambda t,v:(-1j*apply(v.reshape(2*M,-1),t,T,amp)).ravel()
        sol=solve_ivp(fun,interval,v0.ravel(),method='DOP853',rtol=rtol,atol=rtol/30,dense_output=False)
        assert sol.success
        out=sol.y[:,-1].reshape(v0.shape)
        norm=float(np.max(abs(out.conj().T@out-v0.conj().T@v0)))
        return out,norm,sol.nfev
    flat,n0,_=run(1.,1e-9,0.)
    flaterr=float(np.max(abs(flat-np.exp(1j*pr[:,None])*v0)))
    assert flaterr<1e-8
    # Explicit Hermiticity against a seeded complex vector pair.
    rng=np.random.default_rng(1)
    Vs=rng.normal(size=(2*M,2))+1j*rng.normal(size=(2*M,2))
    b3=Vs.conj().T@apply(Vs,-.45,1.)
    herm=float(np.max(abs(b3-b3.conj().T)));assert herm<2e-8
    return M,run,v0.conj().T@v0,dict(flat_basis_error=ode,basis_gram_error=egram,flat_evolution_error=flaterr,
                      sampled_hermiticity_error=herm)
rows=[]
for B,K,nq,rtol in [(100,2.8,175,8e-8),(112,4.2,240,3e-9),(135,5.5,300,2e-9),(170,5.5,300,2e-9)]:
    for k in [-40,-16,-1,1,16,40]:
        M,run,gprobe,diag=basis(k,B,K,nq)
        for T in [.25,1.,2.,4.]:
            V,un,ne=run(T,rtol)
            pv=V[M:].conj().T@V[M:]
            occ=pv.diagonal().real
            span=eigvalsh(pv,gprobe)
            assert span.min()>-1e-10 and span.max()<1+1e-10
            assert un<2e-6
            rows.append(dict(box=B,cutoff=K,quadrature=nq,tol=rtol,kappa=k,duration=T,
                             leakage=occ.tolist(),two_probe_ritz_range=span.tolist(),gram_transport_err=un,nfev=ne,**diag))
        print(B,K,k,[(r['duration'],r['leakage']) for r in rows[-4:]],flush=True)
        Path('result.json').write_text(json.dumps(rows,indent=2)+'\n')
