import json
import numpy as np
from scipy.special import roots_legendre,spherical_jn
from scipy.linalg import eigh
from scipy.integrate import cumulative_simpson
from scipy.optimize import minimize_scalar
import cp088_control as base

C=1/(2*np.pi**2)
B=(.10,1.20)
def kg(n,rng=B):
    k,w=roots_legendre(n)
    a,b=rng
    return a+(k+1)*(b-a)/2,w*(b-a)/2

def mats(R,K,T,k,w,order):
    x,y=roots_legendre(order)
    t=T*x;r=R+t
    z=k[None,:]*r[:,None];ph=np.exp(-1j*k[None,:]*t[:,None])
    a=spherical_jn(K-1,z);b=spherical_jn(K,z)
    d=a-1j*b
    dp=spherical_jn(K-1,z,derivative=True)-1j*spherical_jn(K,z,derivative=True)
    fac=np.sqrt(w*k)[None,:]*ph
    # Null projector I-alpha_r, outward k^0=1; time plus radial derivative.
    X=fac*d
    Y=1j*fac*k[None,:]*(dp-1j*d)
    return X,Y,y*T*r

def mat(R,K,T,k,w,order=30):
    X,Y,wt=mats(R,K,T,k,w,order)
    V=-(X.conj().T@(wt[:,None]*Y)).real/np.pi
    return (V+V.T)/2

def score(R,K,T,n,order=30):
    k,w=kg(n)
    return float(eigh(mat(R,K,T,k,w,order),eigvals_only=True,subset_by_index=[n-1,n-1])[0])

def expand(R,K,T,k,w,v,z,k2,w2):
    X,Y,wt=mats(R,K,T,k,w,38)
    U,V,_=mats(R,K,T,k2,w2,38)
    A=(U.conj().T@(wt*(Y@v))).real
    B=(V.conj().T@(wt*(X@v))).real
    return -(A+B)/(2*np.pi*z)

def tensors(K,k,w,g,t,r,block=99):
    t,r=np.broadcast_arrays(t,r); shape=t.shape
    t,r=t.ravel(),r.ravel()
    m=(w*k)*g; res=[]
    for q in range(0,len(t),block):
        x=r[q:q+block,None]*k[None,:];p=np.exp(-1j*t[q:q+block,None]*k)
        l,h=spherical_jn(K-1,x),spherical_jn(K,x)
        lp,hp=spherical_jn(K-1,x,derivative=True),spherical_jn(K,x,derivative=True)
        a,b=(p*l)@m,(p*h)@m
        at,bt=(p*l)@(-1j*k*m),(p*h)@(-1j*k*m)
        ar,br=(p*lp)@(k*m),(p*hp)@(k*m)
        c=lambda x,y:x.conj()*y
        rho=(K*C*np.real(1j*(c(a,at)+c(b,bt))))
        pr=K*C*np.real(c(a,br)-c(b,ar))
        J=K*C/2*np.real(-1j*(c(a,ar)+c(b,br))-c(a,bt)+c(b,at))
        pp=(rho-pr)/2
        res.append(np.array([rho,pr,J,pp,rho+pr-2*J,rho+pr+2*J]))
    return np.concatenate(res,axis=1).reshape((6,)+shape)

def direct(R,K,T,n,order=50,rng=B):
    k,w=kg(n,rng)
    z,v=eigh(mat(R,K,T,k,w,order),subset_by_index=[n-1,n-1]); z=float(z[0]);v=v[:,0]
    k2,w2=kg(max(n*2,550),rng)
    out=expand(R,K,T,k,w,v,z,k2,w2)
    nrm=np.linalg.norm(out)
    g=(out/nrm)/np.sqrt(w2*k2)
    # Energy = 2K after this normalizing convention, not number = 2K.
    # Rescale separately if enforcing a single completely filled orbital.
    E=2*K
    occ_norm=float(np.dot(w2,g*g))
    x,y=roots_legendre(order)
    vals=[]
    for j,s in enumerate([1,-1]):
        tt=T*x;rr=R+s*tt
        v0=tensors(K,k2,w2,g,tt,rr)[4+j]
        vals.append(float(-4*np.pi*T*np.dot(y,rr*v0)/E))
    r=np.linspace(0,max(2.8*R,500),int(max(2.8*R,500)/.1)+1)
    P=tensors(K,k2,w2,g,0.,r)
    M=cumulative_simpson(4*np.pi*r*r*P[0],x=r,initial=0)
    compact=np.divide(2*M,r,out=np.zeros_like(r),where=r>0)/E
    a=np.argmax(compact)
    h=.001;TT=np.linspace(-2.,2.,11);rr=R+np.linspace(-3,3,11)
    diff=lambda F:(-F(2*h)+8*F(h)-8*F(-h)+F(-2*h))/(12*h)
    Z=tensors(K,k2,w2,g,TT,rr)
    dt=diff(lambda x:tensors(K,k2,w2,g,TT+x,rr))
    dr=diff(lambda x:tensors(K,k2,w2,g,TT,rr+x))
    ward=[np.max(abs(aa)*rr**2)/K for aa in [dt[0]+dr[2]+2*Z[2]/rr,dt[2]+dr[1]+2*(Z[1]-Z[3])/rr]]
    assert max(ward)<4e-10
    assert np.max(abs(np.array(vals)-z))<1e-8
    return dict(R=R,K=K,T=T,lambda_opt=z,direct=vals,nystrom_norm=float(nrm),
                occupation_norm=occ_norm,energy_fraction_at_R=float(np.interp(R,r,M)/E),
                energy_fraction_2R=float(np.interp(2*R,r,M)/E),integrated_E_frac=float(M[-1]/E),
                min_mass_frac=float(np.min(M)/E),max_compactness_per_GE=float(compact[a]),
                r_at_max=float(r[a]),weak_cap_gain_fraction=float(.1*z/(compact[a]*np.sqrt(.9))),
                ward=[float(z) for z in ward],flux_time_zero_scaled=float(np.max(abs(P[2])*r*r)/K))

def main():
    # Low-angular CP088 reproduction without optimizing band or state.
    rm=100.;t=.4673;model=base.make(rm,110)
    k,w,Q,E,_=model
    M=mat(rm,1,t,k,w,45)
    vec=np.sqrt(k*w)[:,None]*Q
    ratio=2*np.trace(vec.conj().T@M@vec).real/E
    ref=float(np.mean(base.optical(model,rm,t))/E)
    assert abs(ratio-ref)<1e-13
    scans=[];candidates=[]
    for R in [48.,96.,192.,384.]:
        n=max(125,int(R*.51)+68)
        ks=np.unique(np.r_[1,2,4,[int(f*R+.5) for f in [.05,.10,.16,.22,.3,.4,.5,.63,.8,.95,1.07,1.16,1.22,1.35,1.5]]])
        rows=[]
        for K in ks:
            for T in [.15,.3,.5,.75,1.,1.5,2.,3.,4.,6.]:
                sc=score(R,int(K),T,n,30)
                rows.append([int(K),T,sc])
        for K in set([1,max(rows,key=lambda row:row[2])[0]]):
            best=max((x for x in rows if x[0]==K),key=lambda row:row[2])
            fit=minimize_scalar(lambda t:-score(R,K,t,n),bounds=(max(.08,best[1]*.61),best[1]*1.6),method='bounded',options=dict(xatol=1e-7))
            d=direct(R,K,float(fit.x),n+65)
            d['frequency_convergence']=abs(d['lambda_opt']-score(R,K,d['T'],n))
            assert d['frequency_convergence']<5e-7
            candidates.append(d)
        scans.append(dict(R=R,n=n,rows=rows))
    return dict(base_check=abs(ratio-ref),base_ratio=ref,candidates=candidates,scans=scans)
if __name__=='__main__':print(json.dumps(main(),indent=2))
