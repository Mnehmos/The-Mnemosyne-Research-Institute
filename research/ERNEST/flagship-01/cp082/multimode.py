"""Independent application of first/second Rayleigh-Schrödinger vectors."""
import json
import itertools as it
import numpy as np
from audit import combos,pair_terms,number

def block(e,ws,cs,phase,k,B):
    d=len(e); P=len(ws); N=B[0].bit_count()
    E0=sum(e[i] for i in range(d) if B[0]&(1<<i))
    B0=list(B); B0x={F:j for j,F in enumerate(B0)}
    low=combos(d,N-2) if N>=2 else []
    high=combos(d,N+2) if N+2<=d else []
    A=[np.array([[dict(pair_terms(F,c)).get(G,0) for F in B0] for G in low],complex).reshape(len(low),len(B0)) for c in cs]
    H=[np.array([[dict(pair_terms(G,c)).get(F,0).conjugate() for F in B0] for G in high],complex).reshape(len(high),len(B0)) for c in cs]
    energies=lambda bits: np.array([sum(e[i] for i in range(d) if F&(1<<i)) for F in bits])
    Ea=energies(low); Eb=energies(high)
    ga=[-ki*AA/(w+Ea-E0)[:,None] for ki,AA,w in zip(k,A,ws)]
    gb=[-ki*BB/(w+Eb-E0)[:,None] for ki,BB,w in zip(k,H,ws)]
    # Scalar local derivative, multiplied by volume.
    raw=np.zeros((len(B0),len(B0)),complex)
    for i,j in it.product(range(P),repeat=2):
        hij=-(k[j]*A[j].conj().T@ga[i]+k[i]*H[i].conj().T@gb[j])/(ws[i]+ws[j])
        wij=(ws[i]*ws[j])**.5*np.conj(phase[i])*phase[j]
        raw+=wij*(ga[i].conj().T@ga[j]+gb[j].conj().T@gb[i]-hij.conj().T)
        raw-=wij.conjugate()*hij
    assert np.max(abs(raw-raw.conj().T))<3e-13
    return raw

def prediction(e,ws,cs,phase,k,B,do_cross=True):
    N=B[0].bit_count()
    d=len(e)
    low=combos(d,N-2) if N>=2 else []
    O=e[:,None]+e[None,:]
    result=np.zeros((len(B),len(B)),complex)
    cross=np.ones((len(ws),len(ws))) if do_cross else np.eye(len(ws))
    for W in np.unique(O):
        assert min(ws)>W
        K=cs*(O==W)[None,:,:]
        factors=k*np.sqrt(ws)*phase/(ws**2-W**2)
        a=np.array([[[dict(pair_terms(x,c)).get(g,0) for x in B] for g in low] for c in K],complex).reshape(len(ws),len(low),len(B))
        # Pauli commutator term as Gram; complex polarization of number().
        factors2=k*np.sqrt(ws)*phase/(ws+W)
        for i,j in it.product(range(len(ws)),repeat=2):
            paired=(4*W**2)*factors[i].conjugate()*factors[j]*(a[i].conj().T@a[j])
            pol=0
            for vi,vj in zip(K[i],K[j]):
                pol=pol+(number(vi+vj,B)-number(vi-vj,B)-
                         1j*(number(vi+1j*vj,B)-number(vi-1j*vj,B)))/4
            result+=cross[i,j]*(paired+(2*W)/(ws[i]+ws[j])*factors2[i].conjugate()*factors2[j]*pol)
    return result

def main():
    rng=np.random.default_rng(8225);rs=[]
    for t in range(48):
        d=4 if t%2 else 6
        W=rng.uniform(2.6,9,size=3)
        e=np.array([.4,.4,.4,.65,.65,.65][:d]) if t%4>=2 else np.full(d,.65)
        f=rng.normal(size=(3,d,d))+1j*rng.normal(size=(3,d,d))
        C=(f-f.transpose(0,2,1))/(2*np.sqrt(d))
        k=rng.uniform(.3,1.4,size=3)
        z=np.exp(1j*rng.uniform(-np.pi,np.pi,size=3))
        B=[x for x in combos(d,2) if abs(sum(e[i] for i in range(d) if x&(1<<i))-sum(e[:2]))<1e-12]
        a=block(e,W,C,z,k,B)-block(e,W,C,z,k,[0])[0,0]*np.eye(len(B))
        b=prediction(e,W,C,z,k,B)
        c=prediction(e,W,C,z,k,B,False)
        rs.append([float(np.max(abs(a-b))),float(np.linalg.eigvalsh(a)[0]),float(np.max(abs(b-c)))])
    print(json.dumps(dict(samples=rs,max_error=max(x[0] for x in rs),least_eigenvalue=min(x[1] for x in rs),
                          largest_coherence=max(x[2] for x in rs)),indent=2))
    assert max(x[0] for x in rs)<1e-11 and min(x[1] for x in rs)>-1e-12
if __name__=='__main__':main()
