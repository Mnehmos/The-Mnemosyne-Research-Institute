import json,sys
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import legvander
from core import Z,Ar,q,roots_legendre,step,spherical_jn,nodes,Us,Ut,L1,L2,obs,solve_ivp
arg=sys.argv[1] if len(sys.argv)>1 else 'weighted'
path=sys.argv[2] if len(sys.argv)>2 else '../cp130/profiles.npz'
src=np.load(path)['covariance'];Nk=len(src)//2
xo,wo=roots_legendre(src.shape[-1]);xf,wf=roots_legendre(116);pf=(xf+1)/2
L=((legvander(xf,len(xo)-1)*(np.arange(len(xo))+.5))@legvander(xo,len(xo)-1).T)*np.sqrt(wf[:,None]*wo)
assert np.max(abs(L.T@L-np.eye(len(xo))))<2e-10
W0=(pf*np.sqrt(wf/(2*np.pi)))[:,None]*L
T=1.
def trloc(a,K):
    return obs(a.conj().T@K@a)
def prep(k,rb,K,nq):
    l=abs(k)-(k<0);ll=abs(k)-(k>0);low=min(l,ll)
    v=src[abs(k)-1+(Nk if k<0 else 0)]
    es,Vs=np.linalg.eigh(v)
    good=es>=1e-7
    def leg(r,pm,nrm,signed):
        yy=r[:,None]*pm
        a=spherical_jn(l,yy); b=-np.sign(k)*spherical_jn(ll,yy)
        da=(a+yy*spherical_jn(l,yy,True))*nrm
        db=(b-np.sign(k)*yy*spherical_jn(ll,yy,True))*nrm
        A=np.stack([a,b])*r[None,:,None]*nrm;D=np.stack([da,db])
        if signed:
            s=np.array([1.,-1.])[:,None,None]
            A=np.concatenate([A,A*s],axis=2);D=np.concatenate([D,D*s],axis=2)
        return A,D
    ps=nodes(low,rb,K);M=len(ps);eps=np.r_[ps,-ps]
    norm=1/(rb**1.5*abs(spherical_jn(low+1,rb*ps)))
    box=lambda r:leg(r,ps,norm,True)
    data=lambda r:leg(r,pf,np.ones_like(pf),False)
    rf=np.array([50.])
    fu,du=data(rf);fu=fu[:,0]/50;du=du[:,0]/50-fu/50
    a=np.concatenate([(fu@W0).T,(du@W0).T,((fu*pf)@W0).T],axis=1).astype(complex)
    ref=trloc(a,v)
    vdiscard=(Vs[:,~good]*es[~good])@Vs[:,~good].conj().T
    discarded=trloc(a,vdiscard)
    fb,db=box(rf);fb=fb[:,0]/50;db=db[:,0]/50-fb/50
    ab=np.concatenate([fb.T,db.T,(fb*eps).T],axis=1).astype(complex)
    X,w=roots_legendre(nq);r=55+20*X;w*=20
    F,D=box(r)
    h=np.einsum('ij,jrn->irn',Z,D)-k*np.einsum('ij,jrn->irn',np.array([[0.,1.],[1.,0.]]),F)/r[None,:,None]
    assert float(np.max(abs(h-F*eps)))<1e-9
    cut=step((r-35)/7)*step((75-r)/7)
    F=(F*np.sqrt(w)[None,:,None]).astype(complex);D=(D*np.sqrt(w)[None,:,None]).astype(complex)
    Fa=F.transpose(0,2,1);Da=D.transpose(0,2,1)
    aa,bb=Us(r),Ut(r);cc,dd=L1(r),L2(r)
    def apply(V,t,amp):
        ch=step((t+T)/(.75*T)); u=cut*ch*(aa+t*bb)
        Wm=np.expm1(cut*ch*(t*cc+.5*t*t*dd))
        fv=F@V; dv=D@V
        def mv(X):return u[:,None]*X+Wm[:,None]*np.stack([1j*X[1],-1j*X[0]])
        return eps[:,None]*V-.5j*amp*((Fa@mv(dv)).sum(0)-(Da@mv(fv)).sum(0))
    fac=(2*abs(k))/(4*np.pi*q)
    if not np.any(good):
        return dict(k=k,rank=0,source= (fac*ref).tolist(),dropped=(fac*discarded).tolist(),sets=[])
    loci=[(58.,79.),(68.,97.)]
    res=[];cols=[ab];projs=[]
    for lo,hi in loci:
        x,wr=roots_legendre(max(300, int(hi*K*1.1)));r=(x+1)*hi/2;wr*=hi/2
        taper=step((hi-r)/(hi-lo))
        seed=Vs[:,good]*np.sqrt(es[good])
        cf=data(r)[0]@(W0@seed); V=cf*taper[None,:,None]
        more=box(r)[0]
        M0=np.einsum('arn,r,arm->nm',V.conj(),wr,V)
        mu,z=np.linalg.eigh(M0)
        keep=mu>1e-7
        J=z[:,keep]
        wv=(more.transpose(0,2,1)@(wr[None,:,None]*V)).sum(0)
        ws=wv@J
        U,S,Vh=np.linalg.svd(ws,full_matrices=False)
        B=U
        if len(S): assert S[-1]>1e-4
        pab=B@(B.conj().T@ab)
        cols.append(pab)
        vec=ws.conj().T@ab
        u0=J.conj().T@seed.conj().T@a
        fc=obs(vec.conj().T@vec)
        ex0=obs(u0.conj().T@u0)
        mm=J.conj().T@M0@J
        miss=float(np.trace(mm-WvGram(ws)).real/max(np.trace(mm).real,1e-15))
        res.append(dict(lo=lo,hi=hi,rank=int(np.sum(keep)),projection_missed_fraction=miss,
                    min_kept_occ=float(min(mu[keep])) if np.any(keep) else None,
                    discarded_compact_trace=float(np.maximum(mu[~keep],0).sum()),
                    continuum_source_retained=(fac*ex0).tolist(),
                    source_after_projection=(fac*fc).tolist(),
                    source_difference_continuum=(fac*(ex0-ref)).tolist()))
    v0=np.concatenate(cols,axis=1)
    def evolve(amp,tol=6e-9):
        fun=lambda t,v:(-1j*apply(v.reshape(v0.shape),t,amp)).ravel()
        sol=solve_ivp(fun,(0.,-T),v0.ravel(),method='DOP853',rtol=tol,atol=tol/500,max_step=.12)
        assert sol.success
        fw=sol.y[:,-1].reshape(v0.shape)
        gram=float(np.max(abs(fw.conj().T@fw-v0.conj().T@v0))/np.max(abs(v0.conj().T@v0)))
        assert gram<1e-6
        neg=fw[M:];x=neg[:,:6]
        out=[]
        for i in range(len(loci)):
            p=neg[:,6+6*i:12+6*i]
            dG=p.conj().T@p-p.conj().T@x-x.conj().T@p
            control=(x-p).conj().T@(x-p)-x.conj().T@x
            assert np.max(abs(dG-control))<2e-11
            out.append((fac*obs(dG)).tolist())
        return out,gram
    if arg=='flatfull':
        x=v0[M:,:6]
        empty=[]
        for i in range(len(loci)):
            pp=v0[M:,6+6*i:12+6*i]
            empty.append((fac*obs(pp.conj().T@pp-pp.conj().T@x-x.conj().T@pp)).tolist())
        err=0.
    else:
        empty,err=evolve(1.)
    if arg!='flatfull' and k in [1,16,40,-1,-16,-40]:
        fl,_=evolve(0.)
    else:fl=[None,None]
    for i,a2 in enumerate(res):
        a2.update(empty_delta=empty[i],flat_empty_delta=fl[i])
    return dict(k=k,rank=int(np.sum(good)),source=(fac*ref).tolist(),dropped=(fac*discarded).tolist(),sets=res,transport_gram=err)
def WvGram(w):return w.conj().T@w
settings=( [(112,2.8,175),(145,4.2,225)] if arg=='weighted' else [(145,4.2,225)] if arg in ['flatfull','negative'] else [(145,4.2,225),(175,5.5,275)] )
ks=list(range(-1,-97,-1)) if arg=='negative' else list(range(1,97)) if arg in ['weighted','flatfull'] else [-40,-16,-1,1,16,40,56,64,72,80,88,96]
out=[]
for rb,K,N in settings:
    a=[]
    for k in ks:
        val=prep(k,rb,K,N);a.append(val)
        if arg!='weighted' or k%8==0:
            print(arg,rb,K,k,val['rank'],[u['empty_delta'] for u in val['sets']],flush=True)
        Path(arg+'.json').write_text(json.dumps(out+[dict(box=rb,cutoff=K,rows=a)],indent=2)+'\n')
    out.append(dict(box=rb,cutoff=K,rows=a))
