"""CP139: same-slab Ward tests for propagated partial-wave stress differences."""
import json, sys
from pathlib import Path
import numpy as np
from scipy.special import spherical_jn, roots_legendre
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from model import SmoothModel,switch

Z=np.array([[0.,1.],[-1.,0.]])
SX=np.array([[0.,1.],[1.,0.]])
AR=1j*Z
R=50.; unit=1/(8*np.pi*.01*R*R)

def nodes(l,RB,K):
    a=np.arange(max(.2,l),RB*K+.24,.24);v=spherical_jn(l,a)
    return np.array([w/RB for j in np.flatnonzero(v[1:]*v[:-1]<0)
      if (w:=brentq(lambda x:spherical_jn(l,x),a[j],a[j+1],xtol=2e-12))/RB<K])

def gradient(t,r,sm):
    U,W,*_=sm.fields(t,r,T=1)
    L=1/float(W);U=float(U)
    metric=np.array([[-1+(L*U)**2, -L*L*U],[-L*L*U,L*L]])
    n=np.array([1.,U]);s=np.array([0.,1/L])
    # data order rho,pr,pt,j; T_ab is represented contravariantly until lowering.
    frame=np.array([np.outer(n,n),np.outer(s,s),np.zeros((2,2)),np.outer(n,s)+np.outer(s,n)])
    flux=np.einsum('iab,bc->iac',frame,metric)*L*r*r
    return frame,flux,metric,L

def ward(sm,ST,dt,dr,h):
    frame,F,g,L=gradient(0,R,sm)
    def deriv(fun):return (fun(-2*h)-8*fun(-h)+8*fun(h)-fun(2*h))/(12*h)
    dFt=deriv(lambda x:gradient(x,R,sm)[1]);dFr=deriv(lambda x:gradient(0,R+x,sm)[1])
    dg=np.array([deriv(lambda x:gradient(x,R,sm)[2]),deriv(lambda x:gradient(0,R+x,sm)[2])])
    a=(dt@F[:,0]+dr@F[:,1]+ST@(dFt[:,0]+dFr[:,1]))/(L*R*R)
    b=.5*np.einsum('ab,vab->v',np.einsum('i,iab->ab',ST,frame),dg)+np.array([0.,2*ST[2]/R])
    return a-b

def setup(k,RB,Pmax,nq,sm):
    l=abs(k)-(k<0); ll=abs(k)-(k>0); l0=min(l,ll)
    p=nodes(l0,RB,Pmax);M=len(p);freq=np.r_[p,-p]
    norm=1/(RB**1.5*abs(spherical_jn(l0+1,RB*p)))
    def both(r):
        zz=r[:,None]*p
        a=spherical_jn(l,zz);b=-np.sign(k)*spherical_jn(ll,zz)
        ar=a+zz*spherical_jn(l,zz,True);br=b-np.sign(k)*zz*spherical_jn(ll,zz,True)
        f=np.stack((a,b))*r[None,:,None]*norm
        d=np.stack((ar,br))*norm
        return (np.concatenate([f,f*np.array([1.,-1.])[:,None,None]],axis=2),
                np.concatenate([d,d*np.array([1.,-1.])[:,None,None]],axis=2))
    x,w=roots_legendre(nq);r=55+20*x;w*=20
    fs,ds=both(r)
    assert np.max(abs(np.einsum('ij,jrn->irn',Z,ds)-k*np.einsum('ij,jrn->irn',SX,fs)/r[None,:,None]-fs*freq))<1e-9
    # radial coefficients cached once per quadrature grid, independent of k.
    caching=setup.__dict__.setdefault('radial_cache',{})
    key=(id(sm),nq)
    if key not in caching:
        caching[key]=sm.radial(r,N=1)[:,:,0]
    v=caching[key]
    u0,ut,l1,l2=v.T
    cut=switch((r-35)/7)[0]*switch((75-r)/7)[0]
    F=(fs*np.sqrt(w)[None,:,None]).astype(complex)
    D=(ds*np.sqrt(w)[None,:,None]).astype(complex)
    Fa=F.transpose(0,2,1);Da=D.transpose(0,2,1)
    def apply(V,t,T,amp):
        h=float(switch(np.asarray((T-abs(t))/(.75*T)))[0])
        u=cut*h*(u0+t*ut); Wm=np.expm1(-cut*h*(t*l1+.5*t*t*l2))
        fv=F@V; dv=D@V
        def mv(X):return u[:,None]*X+Wm[:,None]*np.stack([1j*X[1],-1j*X[0]])
        return freq[:,None]*V-.5j*amp*((Fa@mv(dv)).sum(0)-(Da@mv(fv)).sum(0))
    def columns(t,r,curved=True):
        W=float(sm.fields(t,r,T=1)[1]) if curved else 1.
        f,d=both(np.array([r]));f=f[:,0]*np.sqrt(W)/r;d=d[:,0]*W*np.sqrt(W)/r
        A=-k/r*(SX@f)
        E=(Z@d)+A
        return np.concatenate([f.conj().T,d.conj().T,E.conj().T,A.conj().T],axis=1).astype(complex)
    return freq,M,apply,columns

def obs(G):
    D,E,A=G[2:4,:2],G[4:6,:2],G[6:8,:2]
    return np.array([np.trace(E).real,np.trace(Z@D).real,
                     .5*np.trace(A).real,.5*np.trace(-1j*D+AR@E).real])

def transport(k,grid,sm,h,weightcut,rtol):
    freq,M,apply,col=setup(k,*grid,sm)
    def diff(fun):return (fun(-2*h)-8*fun(-h)+8*fun(h)-fun(2*h))/(12*h)
    V=col(0,R)
    bare_t=diff(lambda dt:col(dt,R))
    bare_r=diff(lambda dr:col(0,R+dr))
    # d/dt [ U(t,past)^dagger V(t) ] = U(t,past)^dagger [ V'(t) + i H(t)V(t) ].
    TV=bare_t+1j*apply(V,0,1,1.)
    mask=np.exp(-.5*(freq/weightcut)**4)[:,None]
    TVfixed=mask*bare_t+1j*apply(mask*V,0,1,1.)
    TVcom=mask*TV
    assert np.max(abs(TVfixed-TVcom-1j*(apply(mask*V,0,1,1.)-mask*apply(V,0,1,1.))))<2e-12
    seed=np.concatenate([V,TV,bare_r,mask*V,TVfixed,mask*bare_r,TVcom-TVfixed],axis=1)
    def integrate(T,amp=1.,arr=seed):
        fun=lambda t,x:(-1j*apply(x.reshape(arr.shape),t,T,amp)).ravel()
        sol=solve_ivp(fun,(0,-T),arr.ravel(),method='DOP853',
                      rtol=rtol,atol=rtol/300,max_step=.15)
        assert sol.success
        U=sol.y[:,-1].reshape(arr.shape)
        gram=np.linalg.norm(U.conj().T@U-arr.conj().T@arr)/np.linalg.norm(arr.conj().T@arr)
        return U,gram
    def blocks(Y):
        V,T,D,F,G,H,E=np.split(Y[M:],7,axis=1)
        aa=[]
        for val,dt,dr,w in [(V,T,D,np.ones((M,1))), (V,T,D,mask[M:]),
                             (F,G,H,np.ones((M,1))), (F,G+E,H,np.ones((M,1)))]:
            Vw=w*val;Tw=w*dt;Dw=w*dr
            no=Vw.conj().T@Vw
            tt=Tw.conj().T@Vw+Vw.conj().T@Tw
            rr=Dw.conj().T@Vw+Vw.conj().T@Dw
            aa.append([no,tt,rr])
        return np.array(aa)
    data=[];gm=0.
    for dur in [.25,1.,4.]:
        tr,g=integrate(dur)
        data.append(blocks(tr));gm=max(gm,g)
    D=[data[2]-data[1],data[1]-data[0]]
    ans=np.array([[[obs(g)*(2*abs(k))/(4*np.pi*unit) for g in ar] for ar in sub] for sub in D])
    # Flat exact signed-phase controls on the whole seed, a separate amp=0 run.
    flat_error=0.
    if abs(k) in [1,16]:
        ff,g=integrate(1.,amp=0.)
        exact=seed*np.exp(1j*freq[:,None])
        flat_error=float(np.max(abs(ff-exact))/max(np.max(abs(seed)),1e-35))
        assert flat_error<3e-8
    return ans,gm,flat_error

def pack(ans,sm,h):
    aa=[]
    for hs in ans:
        rr=[]
        for st,dt,dr in hs:
            wr=ward(sm,st,dt,dr,h)
            rr.append(dict(stress=st.tolist(),dt=dt.tolist(),dr=dr.tolist(),
                           trace=float(-st[0]+st[1]+2*st[2]),ward=wr.tolist(),
                           XZ=[float(st[0]+st[3]),float(st[1]+st[3])]))
        aa.append(rr)
    return aa

if __name__=='__main__':
    sm=SmoothModel()
    mode=sys.argv[1] if len(sys.argv)>1 else 'scan'
    ks=[1,8,16,24,32,40,48,56,64,72,80]
    if mode=='scan': configs=[((112.,2.8,160),.002),((145.,4.2,225),.001)]
    elif mode=='strip':configs=[((145.,4.2,225),.001)];ks=list(range(1,49))
    elif mode=='fine':configs=[((170.,5.5,300),.0005)];ks=[1,8,16,32,48,64,80,96]
    elif mode=="fixedbox":configs=[((145.,2.8,225),.001)];ks=[8,32,64]
    else:raise ValueError(mode)
    out=[]
    for grid,h in configs:
        chan=[]
        for k in ks:
            A,gm,fl=transport(k,grid,sm,h,1.25,7e-9)
            if mode=='scan' and k in (1,16):
                B,_,_=transport(-k,grid,sm,h,1.25,7e-9)
                assert np.max(abs(A-B))<4e-8, np.max(abs(A-B))
            # validated massless parity; sum ±k
            A*=2
            row=dict(k=k,gram=gm,flat=fl,data=pack(A,sm,h),raw=A.tolist())
            chan.append(row)
            W=np.array([[np.linalg.norm(r['ward']) for r in v] for v in row['data']])
            print(mode,grid,k,np.round(W,8).tolist(),flush=True)
            Path(mode+'.json').write_text(json.dumps(out+[dict(grid=grid,h=h,rows=chan)],indent=2)+'\n')
        out.append(dict(grid=grid,h=h,rows=chan))
