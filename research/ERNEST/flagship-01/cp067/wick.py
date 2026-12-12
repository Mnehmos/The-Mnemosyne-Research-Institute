"""Exact Clifford check and explicit Fock-space verification of Wick signs."""
import json,itertools,math
import sympy as sp
import numpy as np
from scipy.sparse import csr_matrix

I=sp.I
id2=sp.eye(2);z2=sp.zeros(2)
sx=sp.Matrix([[0,1],[1,0]]);sy=sp.Matrix([[0,-I],[I,0]]);sz=sp.diag(1,-1)
beta=sp.diag(1,1,-1,-1)
alpha=[z2.row_join(s).col_join(s.row_join(z2)) for s in [sx,sy,sz]]
G=[beta,*[beta@a for a in alpha]]
g5=I*G[0]*G[1]*G[2]*G[3]
eta=[1,-1,-1,-1];G5=[g*g5 for g in G]
sigma,n,d,pi=sp.symbols('sigma n D pi',real=True)
W=(sigma*sp.eye(4)+n*G[0]+d*g5*G[0]-I*pi*g5)/4
targets=[(sp.eye(4),sigma),(G[0],n),(G[0]*g5,d),(I*g5,pi)]
for a,v in targets:assert sp.simplify(sp.trace(a*W)-v)==0
C=sp.expand(sum(s*sp.trace(a*W*a*W)for s,a in zip(eta,G5)))
assert sp.simplify(C+sigma*sigma+pi*pi+(n*n+d*d)/2)==0
H=sp.expand(sum(s*sp.trace(a*W)**2 for s,a in zip(eta,G5)))
assert H==d*d
def explicit_fock():
    J=[np.array((beta*a).evalf()).astype(complex) for a in G5]
    def op(a,N):
        K=2**N;rows=[];col=[];val=[]
        for x in range(K):
            if (x>>a)&1:
                rows.append(x^(1<<a));col.append(x);val.append((-1)**((x&((1<<a)-1)).bit_count()))
        return csr_matrix((val,(rows,col)),shape=(K,K))
    errors=[];checks=0; rng=np.random.default_rng(67043)
    for flavors in [1,2]:
        N=4*flavors;K=2**N
        aa=[op(k,N) for k in range(N)];ad=[x.T.conj() for x in aa]
        M=[np.kron(np.eye(flavors),u)for u in J]
        def one(a):
            v=csr_matrix((K,K),dtype=complex)
            for i,j in itertools.product(range(N),repeat=2):
                if a[i,j]:v+=a[i,j]*(ad[i]@aa[j])
            return v
        AA=[one(a) for a in M]
        ZZ=sum(s*(v@v-one(a@a))for s,v,a in zip(eta,AA,M))
        for rep in range(28):
            C0=np.zeros((N,N),complex)
            vac=np.eye(1,K,0,dtype=complex).ravel();nw=0
            for f in range(flavors):
                v=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4));U,_=np.linalg.qr(v)
                count=int(rng.integers(0,5));nw+=count
                for i in range(count):
                    u=U[:,i]
                    vac=sum((u[j]*ad[4*f+j]@vac for j in range(4)))
                    C0[4*f:4*f+4,4*f:4*f+4]+=np.outer(u,u.conj())
            expect=np.vdot(vac,ZZ@vac)
            wick=sum(s*(np.trace(a@C0)**2-np.trace(a@C0@a@C0))for s,a in zip(eta,M))
            err=max(abs(expect-wick),abs(np.vdot(vac,vac)-1))
            if nw<=1:err=max(err,abs(expect))
            errors.append(err);checks+=1
    assert max(errors)<2e-12
    return dict(cases=checks,full_Fock_max_error=max(errors),one_particle_contact_zero_verified=True)
if __name__=='__main__':
    print(json.dumps(dict(same_flavor_exchange_trace=str(C),same_flavor_direct=str(H),matrix=explicit_fock()),indent=2))
