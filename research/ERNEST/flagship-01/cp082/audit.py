import itertools as it
import json
import numpy as np
from scipy.linalg import eigh

def combos(d,n):
    return [sum(1<<i for i in x) for x in it.combinations(range(d),n)]

def ann(F,i):
    return (F^(1<<i),(-1)**((F&((1<<i)-1)).bit_count())) if F&(1<<i) else (F,0)
def pair_terms(F,C):
    for i,j in it.combinations(range(C.shape[0]),2):
        if abs(C[i,j])>0:
            G,s=ann(F,i); h,t=ann(G,j)
            if s*t:yield h,s*t*C[i,j]

def sector(e,C,M,k,cap,q):
    B=[(F,a,b) for F in range(1<<len(e)) for a in range(cap+1) for b in range(cap+1)
       if F.bit_count()+2*(a-b)==q]
    ix={x:i for i,x in enumerate(B)}
    E0=np.array([sum(e[i] for i in range(len(e)) if F&(1<<i))+M*(a+b) for F,a,b in B])
    U=np.zeros((len(B),len(B)),complex);S=np.diag([M*(a+b) for F,a,b in B]).astype(complex)
    for col,(F,a,b) in enumerate(B):
        for G,v in pair_terms(F,C):
            for x,w in [((G,a+1,b),np.sqrt(a+1)),((G,a,b-1),np.sqrt(b))]:
                if x in ix:U[ix[x],col]+=w*v
        x=(F,a+1,b+1)
        if x in ix:S[ix[x],col]=-M*np.sqrt((a+1)*(b+1));S[col,ix[x]]=S[ix[x],col]
    H=np.diag(E0)+k*(U+U.conj().T)
    return B,ix,E0,H,S

def destroy(v,B,ix):
    A=np.zeros((len(ix),len(B)),complex)
    for j,(F,a,b) in enumerate(B):
        for i,c in enumerate(v):
            if c:
                G,s=ann(F,i);x=(G,a,b)
                if s and x in ix:A[ix[x],j]+=s*c
    return A

def finite(e,C,rows,M,k,cap,q,energy):
    B,ix,E0,H,S=sector(e,C,M,k,cap,q)
    L=[j for j,(_,a,b) in enumerate(B) if max(a,b)==0 and abs(E0[j]-energy)<1e-12]
    _,jm,_,Hm,_=sector(e,C,M,k,cap,q-1)
    F=np.zeros_like(H)
    un=np.zeros((len(L),len(L)),complex)
    for v in rows:
        phi=destroy(v,B,jm)
        NN=phi.conj().T@phi
        F+=(H@NN+NN@H)/2-phi.conj().T@Hm@phi
        un+=NN[np.ix_(L,L)]
    gap=np.min(abs(E0[np.abs(E0-energy)>1e-12]-energy))
    es,Z=eigh(H)
    inds=np.where(np.abs(es-energy)<gap/2)[0]
    assert len(inds)==len(L)
    Z=Z[:,inds]; Hblock=Z[L,:]@Z[L,:].conj().T
    ev,V=eigh(Hblock)
    iso=(Z@Z[L,:].conj().T)@((V/np.sqrt(ev))@V.conj().T)
    bm=lambda X:iso.conj().T@X@iso
    return bm(F),bm(S),un,[B[i][0] for i in L],float(np.max(abs(H@iso-iso@bm(H))))

def number(v,B):
    # sum over all final fermion masks; no oscillator, on a fixed-N basis
    if B[0].bit_count()==0:return np.zeros((len(B),len(B)),complex)
    Bs=combos(len(v),B[0].bit_count()-1)
    a=destroy(v,[(x,0,0) for x in B],{(x,0,0):i for i,x in enumerate(Bs)})
    return a.conj().T@a

def prediction(e,C,M,rows,B):
    # [phi,D_eff†] creation coefficient. D=sum_{i<j} C_ij c_j c_i.
    weight=C.conj()/(M+e[:,None]+e[None,:])
    ferm=np.zeros((len(B),len(B)),complex)
    for v in rows:
        ww=v@weight
        for E in np.unique(e):
            u=np.where(e==E,ww,0)
            ferm+=(M+E)*number(u.conj(),B) # blocked creation
    scalar=np.zeros_like(ferm)
    O=e[:,None]+e[None,:]
    Fs=combos(len(e),B[0].bit_count()-2) if B[0].bit_count()>=2 else []
    for omega in np.unique(O):
        co=C*(O==omega)
        A=np.array([[dict(pair_terms(F,co)).get(G,0) for F in B] for G in Fs],complex).reshape(len(Fs),len(B))
        pauli=sum((number(row,B) for row in co),start=np.zeros_like(ferm))
        scalar+=omega*((1/(M-omega)**2-1/(M+omega)**2)*(A.conj().T@A)+pauli/(M+omega)**2)
    return ferm,scalar

def calc(e,C,M,rows,q=2,energy=1.3,cap=2,ks=(.004,.002,.001)):
    t=[]
    for k in ks:
        ff,sc,g,B,inv=finite(e,C,rows,M,k,cap,q,energy)
        f0,s0,_,_,_=finite(e,C,rows,M,k,cap,0,0)
        eG,U=eigh(g);D=U[:,eG<1e-10]
        assert D.shape[1]
        pf,ps=prediction(e,C,M,rows,B)
        cb=lambda A:D.conj().T@A@D
        pf,ps=cb(pf),cb(ps)
        af=cb((ff-f0[0,0]*np.eye(len(B)))/k**2)
        ss=cb((sc-s0[0,0]*np.eye(len(B)))/k**2)
        t.append(dict(k=k,ferm_error=float(np.linalg.norm(af-pf,2)),
                      scalar_error=float(np.linalg.norm(ss-ps,2)),minimum_scaled=float(eigh(af+ss,eigvals_only=True)[0]),
                      full_minimum=float(eigh(ff+sc-(f0[0,0]+s0[0,0])*np.eye(len(B)),eigvals_only=True)[0]),
                      subspace_error=inv,ferm_vac_scaled=float(f0[0,0].real/k**2),
                      scalar_vac_scaled=float(s0[0,0].real/k**2)))
    return dict(q=q,energy=energy,dark_dim=D.shape[1],bare_dim=len(B),
                predicted_min=float(eigh(pf+ps,eigvals_only=True)[0]),
                ferm_predicted_min=float(eigh(pf,eigvals_only=True)[0]),
                scalar_predicted_min=float(eigh(ps,eigvals_only=True)[0]),tests=t)

def physical(m=.25,p=.6,arms=4):
    I=np.eye(2);Z=np.zeros_like(I)
    sig=[np.array(s,complex) for s in [[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]]]
    alpha=[np.block([[Z,s],[s,Z]]) for s in sig]; beta=np.block([[I,Z],[Z,-I]])
    IV=np.eye(4)
    v=np.column_stack((np.kron([1,1],[0,1]),np.kron([1,-1],[1,0])))/np.sqrt(2)
    P=np.repeat(np.array([[p,0],[-p,0],[0,p],[0,-p]])[:arms],2,axis=0)
    E=np.sqrt(m*m+np.sum(P*P,axis=1))
    U=np.column_stack([(v[:,j%2]+(m*beta+x*alpha[0]+y*alpha[1])@v[:,j%2]/E[j])/np.sqrt(2) for j,(x,y) in enumerate(P)])
    L=(U[:2]-U[2:])/np.sqrt(2)
    C=-2*L.T@np.array([[0,1],[-1,0]])@L
    C*=np.all(np.abs(P[:,None,:]+P[None,:,:])<1e-12,axis=-1)
    assert np.linalg.norm(C+C.T)<1e-12
    R=[(IV-s*alpha[2])@U/np.sqrt(2) for s in [1,-1]]
    return E,C,R

def main():
    E,C,R=physical()
    vol=(2*np.pi/.6)**3
    phys=[]
    for M in [2.,4.,12.]:
        for ray,rows in enumerate(R):
            physical_k=np.sqrt(3*np.pi*.01*M/(2*vol))
            ans=calc(E,C,M,rows,ks=(physical_k,.002,.001,.00025))
            ans.update(M=M,ray=(1,-1)[ray],physical_k=physical_k,
                       one_particle_pair_matrix_min_singular_value=float(np.linalg.svd(C,compute_uv=False)[-1]))
            assert ans['tests'][0]['full_minimum']>0
            phys.append(ans)
    cap=[calc(E,C,2.,R[0],cap=r,ks=(.008,)) for r in [1,2,3]]
    rng=np.random.default_rng(8205);rnd=[]
    for i in range(28):
        d=4 if i%2 else 6
        e=np.full(d,.65)
        if i%4>=2:e[:d//2]=.45
        W=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
        Cq=(W-W.T)/(2*np.sqrt(d))
        rows=(rng.normal(size=(1,d))+1j*rng.normal(size=(1,d)))/np.sqrt(d)
        n=1 if i%4==3 else 2
        en=float(sum(e[:n]))
        o=calc(e,Cq,3.0,rows,q=n,energy=en,cap=2,ks=(.003,.001))
        rnd.append(o)
    for x in phys+rnd:
        assert x['predicted_min']>-1e-12
        err=max(x['tests'][-1]['scalar_error'],x['tests'][-1]['ferm_error'])
        assert err<5e-5
    em,cm,rm=physical(m=0)
    massless=calc(em,cm,4.,rm[0],energy=1.2,ks=(.001,))
    assert abs(massless['predicted_min'])<1e-12
    return dict(physical=phys,oscillator_cutoff=cap,random=rnd,massless=massless)
if __name__=='__main__':print(json.dumps(main(),indent=2))
