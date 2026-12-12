import json,itertools as it
import numpy as np
from scipy.linalg import eigh
from mix import chiral,model,darkness,summary,loweig
from sector_cp082 import combos,pair_terms,destroy

def energy(e,B):
    return np.array([sum(e[i] for i in range(len(e)) if F&(1<<i)) for F in B])

def extended(e,Cs,Rs,ws,k,phase,N):
    d=len(e)
    B=combos(d,N); E=energy(e,B)
    low=combos(d,N-2) if N>=2 else []
    high=combos(d,N+2)
    Ea=energy(e,low); Eb=energy(e,high)
    fp=lambda r,NN:destroy(r,[(F,0,0) for F in NN],{(F,0,0):i for i,F in enumerate(combos(d,NN[0].bit_count()-1))})
    op=lambda C,X,Y:np.array([[dict(pair_terms(F,C)).get(G,0) for F in X] for G in Y],complex).reshape(len(Y),len(X))
    aa=[op(C,B,low) for C in Cs]; bb=[op(C,high,B).conj().T for C in Cs]
    ua=[-kr*A/(w+Ea[:,None]-E[None,:]) for kr,A,w in zip(k,aa,ws)]
    ub=[-kr*B/(w+Eb[:,None]-E[None,:]) for kr,B,w in zip(k,bb,ws)]
    Ts=np.zeros((len(E),len(E)),complex)
    for i,j in it.product(range(len(ws)),repeat=2):
        u=-(k[j]*aa[j].conj().T@ua[i]+k[i]*bb[i].conj().T@ub[j])/(ws[i]+ws[j]+E[:,None]-E[None,:])
        x=np.sqrt(ws[i]*ws[j])*phase[i].conjugate()*phase[j]
        Ts+=x*(ua[i].conj().T@ua[j]+ub[j].conj().T@ub[i]-u.conj().T)-x.conjugate()*u
    assert np.max(abs(Ts-Ts.conj().T))<1e-9
    Tf=np.zeros_like(Ts)
    Ebm=energy(e,combos(d,N+1))
    # a-branch annihilation vanishes on a persistent dark subspace.
    for r in Rs:
        A=fp(r,high)
        for b,w in zip(ub,ws):
            f=A@b; gram=f.conj().T@f
            Tf+=gram*(E[:,None]+E[None,:])/2-f.conj().T@((Ebm+w)[:,None]*f)
    dark=darkness(np.vstack([fp(r,B) for r in Rs]),E) if N else (np.eye(1),E)
    return Tf,Ts,*dark

def all_forms(m,p,q):
    I=np.eye(2);Z=np.zeros_like(I)
    sig=[np.array(s,complex) for s in [[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]]]
    alpha=[np.block([[Z,s],[s,Z]]) for s in sig]; beta=np.block([[I,Z],[Z,-I]])
    v=np.column_stack((np.kron([1,1],[0,1]),np.kron([1,-1],[1,0])))/np.sqrt(2)
    P=np.repeat(np.array([[p,0],[-p,0],[0,q],[0,-q]]),2,axis=0)
    E=np.sqrt(m*m+np.sum(P*P,axis=1))
    U=np.column_stack([(v[:,j%2]+(m*beta+x*alpha[0]+y*alpha[1])@v[:,j%2]/E[j])/np.sqrt(2) for j,(x,y) in enumerate(P)])
    L=(U[:2]-U[2:])/np.sqrt(2)
    C=-2*L.T@np.array([[0,1],[-1,0]])@L
    mom=P[:,None,:]+P[None,:,:]
    X=np.unique(mom.reshape(-1,2),axis=0)
    F=np.all(abs(X[:,None,None,:]-mom)<1e-12,axis=-1)*C[None,:,:]
    R=[(np.eye(4)-s*alpha[2])@U/np.sqrt(2) for s in [1,-1]]
    return E,F,R,X

def calc(E,F,R,P,M,x=(0,0)):
    W=np.sqrt(M*M+np.sum(P*P,axis=1))
    k=np.sqrt(M/W)
    phase=np.exp(1j*(P@x))
    f,s,D,X=extended(E,F,R,W,k,phase,2)
    f0,s0,_,_=extended(E,F,R,W,k,phase,0)
    proj=lambda H,b:D.conj().T@(H-b[0,0]*np.eye(H.shape[0]))@D
    return proj(f,f0),proj(s,s0),X

def main():
    r=np.random.default_rng(8351);ans=[];err=0.
    for i in range(84):
        m=float(r.uniform(.015,.6));p=float(r.uniform(.5,1.));q=float(p*r.uniform(.06,.95))
        E,F,Rs,P=all_forms(m,p,q)
        M=float(2*max(E)*r.uniform(1.03,4) if i%3 else 2*max(E)*1.025)
        if i%4==0:
            mask=np.linalg.norm(P,axis=1)<1e-12
            f,s,X=calc(E,F[mask],Rs[0],P[mask],M)
            f0,s0,_,_=model(E,F[mask][0],M,Rs[0])
            err=max(err, *(float(np.max(abs(np.linalg.eigvalsh(a)-np.linalg.eigvalsh(b)))) for a,b in [(f,f0),(s,s0),(f+s,f0+s0)]))
        f,s,X=calc(E,F,Rs[0],P,M)
        o=summary(f,s,X)
        ans.append(dict(m=m,p=p,q=q,M=M,stats=o))
    print(json.dumps(dict(samples=ans,single_mode_error=err),indent=2))
    assert err<1e-8
if __name__=='__main__':main()
