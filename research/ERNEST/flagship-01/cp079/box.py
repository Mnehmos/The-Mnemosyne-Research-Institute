"""Exact low-particle Fock sectors for a periodic flat contact-interaction test."""
import itertools
import numpy as np
from scipy.linalg import eigh
from source_cp065 import alpha,beta,g5,sigma
Q=np.r_[g5[None],sigma];ETA=np.array([1.,-1.,-1.,-1.])
IV=np.eye(4);PB=(IV-alpha[2])/2
v=np.column_stack((np.kron([1,1],[0,1]),np.kron([1,-1],[1,0])))/np.sqrt(2)

def mask(S):return sum(1<<i for i in S)
def pop(S,i):return S.bit_count() if i is None else int(S&((1<<i)-1)).bit_count()
def ann(s,i):
    if not s&(1<<i):return None,0.
    return s^(1<<i), (-1.)**pop(s,i)
def cre(s,i):
    if s&(1<<i):return None,0.
    return s^(1<<i), (-1.)**pop(s,i)
def prepend(w,B,a,n,N):
    # apply creation for one mode to low-n basis
    z=np.zeros(len(B[n+1]),complex);ix={s:i for i,s in enumerate(B[n+1])}
    for j,s in enumerate(B[n]):
        if a[j]==0:continue
        for i in range(N):
            ss,sign=cre(s,i)
            if sign:z[ix[ss]]+=w[i]*a[j]*sign
    return z

def synth(mode='resonant',beam=+1):
    assert beam in (-1,1)
    localPB=PB if beam==1 else IV-PB
    if mode=='resonant':one=.6;P=[(1,0),(-1,0),(0,1),(0,-1)]
    elif mode=='detuned':one=.30;P=[(2,0),(-2,0),(0,1),(0,-1)]
    elif mode=='enlarged':one=.6;P=[(1,0),(-1,0),(0,1),(0,-1),(1,1),(-1,-1)]
    else:raise ValueError(mode)
    vol=(2*np.pi/one)**3;m=.25
    mom=np.repeat(P,2,axis=0);p=mom*one
    ee=np.sqrt(m*m+np.sum(p*p,axis=1))
    U=[]
    for j,(px,py) in enumerate(p):
        y=v[:,j%2]
        q=y+(m*beta+px*alpha[0]+py*alpha[1])@y/ee[j]
        q/=np.sqrt(2.)
        assert np.linalg.norm((m*beta+px*alpha[0]+py*alpha[1])@q-ee[j]*q)<4e-15
        U.append(q)
    U=np.array(U).T;N=U.shape[1]
    assert np.max(ee)<np.hypot(1.,m)
    B=[list(map(mask,itertools.combinations(range(N),n))) for n in range(5)]
    maps=[{s:i for i,s in enumerate(x)} for x in B]
    pair=list(itertools.combinations(range(N),2))
    T=np.array([U.conj().T@q@U for q in Q])
    pairsum=np.array([mom[i]+mom[j] for i,j in pair])
    loc=np.empty((len(pair),len(pair)),complex)
    for l,(i,j) in enumerate(pair):
        for k,(a,b) in enumerate(pair):
            loc[l,k]=2*np.dot(ETA,T[:,i,a]*T[:,j,b]-T[:,i,b]*T[:,j,a])/vol**2
    assert np.max(abs(loc-loc.conj().T))<5e-14
    conserved=np.all(pairsum[:,None,:]==pairsum[None,:,:],axis=2)
    C=[];h=[];A=[None];A0=[None];ptr=[]
    for q in range(5):
        ns=len(B[q]);Cq=np.zeros((ns,ns),complex);Hq=np.zeros_like(Cq)
        Eq=np.zeros(ns);pq=np.empty((ns,2),int)
        for j,s in enumerate(B[q]):
            z=[k for k in range(N) if s&(1<<k)]
            Eq[j]=sum(ee[z]);pq[j]=mom[z].sum(axis=0)
            for k,(a,b) in enumerate(pair):
                s1,p1=ann(s,a)
                if not p1:continue
                s1,p2=ann(s1,b)
                if not p2:continue
                for h0,(i,l) in enumerate(pair):
                    s2,p3=cre(s1,l)
                    if not p3:continue
                    s2,p4=cre(s2,i)
                    if not p4:continue
                    P0=p1*p2*p3*p4
                    i0=maps[q][s2]
                    Cq[i0,j]+=P0*loc[h0,k]
                    Hq[i0,j]+=-P0*loc[h0,k]*vol*conserved[h0,k]
        assert np.max(abs(Hq-Hq.conj().T))<5e-14
        assert np.max(abs(Hq*np.any(pq[:,None,:]!=pq[None,:,:],axis=2)))<1e-15
        C.append(Cq)
        h.append((Eq,Hq))
        ptr.append(pq)
        if q>0:
            Y=np.zeros((4,len(B[q-1]),len(B[q])),complex)
            Z=np.zeros_like(Y)
            for j,s in enumerate(B[q]):
                for k in range(N):
                    s0,n0=ann(s,k)
                    if n0:
                        ix=maps[q-1][s0]
                        cp=np.sqrt(2/vol)*n0*(localPB@U[:,k])
                        Y[:,ix,j]+=cp;Z[:,ix,j]+=ee[k]*cp
            A.append(Y);A0.append(Z)
    d=np.zeros((2,N));b=np.zeros_like(d)
    for i in range(2):
        d[i,i]=1/np.sqrt(2);d[i,i+2]=-1/np.sqrt(2)
        b[i,i+4]=1/np.sqrt(2);b[i,i+6]=1/np.sqrt(2)
    pv=[np.zeros(len(s),complex) for s in B];pv[0][0]=np.sqrt(.5)
    pv[2]=prepend(d[0],B,prepend(d[1],B,np.array([np.sqrt(.5)]),0,N),1,N)
    bw=[np.zeros(len(s),complex) for s in B]
    for n in [0,2]:
        bw[n+2]=prepend(b[0],B,prepend(b[1],B,pv[n],n,N),n+1,N)
    assert abs(sum(np.vdot(e,e) for e in pv)-1)<1e-14 and abs(sum(np.vdot(e,e) for e in bw)-1)<1e-14
    assert abs(sum(np.vdot(a,b) for a,b in zip(pv,bw)))<1e-14
    if beam==1: assert max(np.linalg.norm(A[n]@pv[n]) for n in (2,4))<1e-14
    return dict(B=B,volume=vol,modes=N,H=h,C=C,A=A,A0=A0,d=pv,b=bw,p=mom,ee=ee,mode=mode,
                Cpair=loc,U=U,plet=P)
def good_inner(box,x,y):
    return sum(np.vdot(box['A'][n]@x[n],box['A'][n]@y[n]) for n in (2,4))
def scale(x,a):return [a*e for e in x]
def add(x,y):return [a+b for a,b in zip(x,y)]
def leading(B):
    d,b=B['d'],B['b']
    Vd=[h@u for (e,h),u in zip(B['H'],d)]
    a=good_inner(B,b,b).real;D=good_inner(B,Vd,b)
    C=good_inner(B,Vd,Vd).real
    L=sum(np.vdot(d[i],B['C'][i]@b[i]) for i in (0,2,4))
    E=float(B['ee'][0])
    ak=sum(np.vdot(B['A'][n]@b[n],B['A0'][n]@b[n]).real for n in (2,4))
    bp=-np.conj(D)/(2*ak);bf=2*np.conj(L)/ak
    applicable=np.max(abs(B['ee']-E))<1e-14
    bound=np.sqrt(3)/(2*E) if applicable else None
    omega_t=abs(D)*np.sqrt(3)/(2*E*np.sqrt(C*a)) if C>0 and applicable else None
    return dict(free_metric=a,D=float(D.real),D_imag=float(D.imag),response_metric=C,local_Ccross=float(L.real),
                local_Ccross_imag=float(L.imag),projected_amp_per_g=[float(bp.real),float(bp.imag)],
                proxy_amp_per_g=[float(bf.real),float(bf.imag)],halfwidth_uniform_all_seeds=bound,
                halfwidth_for_this_b_seed=omega_t,energy=E if applicable else None,initial_bright_free_coeff=ak,degenerate=bool(applicable))
def spectral(box,g):
    out=[]
    for e,V in box['H']:
        h=np.diag(e)+g*V
        u,v=eigh(h)
        out.append((h,u,v))
    return out

def observables(box,mat,p,t):
    s=[]
    for n,u in enumerate(p):
        _,e,V=mat[n]
        e0=e.mean()
        # Stable for small perturbations; absolute phase cancels per number block.
        phase=np.expm1(-1j*(e-e0)*t)
        s.append(u+V@(phase*(V.conj().T@u)))
    nbar=sum(n*np.vdot(a,a).real for n,a in enumerate(s))
    energ=sum(np.vdot(a,h@a).real for (h,*_),a in zip(mat,s))
    pr=0.;f=0.;c=0.
    for i in (0,2,4):
        x=s[i];c+=np.vdot(x,box['C'][i]@x).real
        if i==0:continue
        A0=box['A0'][i];A=box['A'][i]
        y=A@x
        f+=np.vdot(y,A0@x).real
        pr+=np.vdot(y,(A@(mat[i][0]@x))-(mat[i-1][0]@y.T).T).real
    return np.array([f,pr,c,nbar,energ,sum(np.vdot(x,x).real for x in s)])

def validate_contact(B):
    N=B['modes']
    U=B['U'];volume=B['volume']
    # Independent charge-product normal-order check in number-2 sector at the origin.
    basis=B['B'][2];inds={s:i for i,s in enumerate(basis)}
    def charge(A):
        R=np.zeros((len(basis),len(basis)),complex)
        for j,x in enumerate(basis):
            for b in range(N):
                ss,s0=ann(x,b)
                if s0:
                    for a in range(N):
                        e,s1=cre(ss,a)
                        if s1:R[inds[e],j]+=s0*s1*A[a,b]
        return R
    C=np.zeros_like(B['C'][2])
    for s,q in zip(ETA,Q):
        T=(U.conj().T@q@U)/volume
        W=charge(T)
        C+=s*(W@W-charge(T@T))
    err=np.max(abs(C-B['C'][2]))
    assert err<3e-15,err
    return float(err)
