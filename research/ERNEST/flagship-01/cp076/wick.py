"""Sign, axial exchange functional and fixed-jet Hartree-Fock stress."""
import itertools,json
import numpy as np
from source_cp065 import alpha,beta,g5,sigma
ETA=np.array([1.,-1.,-1.,-1.])
GM=np.r_[g5[None],sigma]
def ops(N):
    I=np.eye(N)
    return np.array([np.kron(I,q) for q in GM]),np.array([np.kron(I,q) for q in alpha]),np.kron(I,beta),np.kron(I,g5)
def wick(F,Q):
    A=np.einsum('aij,ji->a',Q,F).real
    M=sum(e*q@F@q for e,q in zip(ETA,Q))
    direct=np.dot(ETA,A*A)
    x=np.trace(F@M).real
    W=sum(e*a*q for e,a,q in zip(ETA,A,Q))
    return direct-x,2*(W-M),direct,-x,M

def stress(U,D,Ma,ops,g):
    Q,al,B,K=ops
    F=U@U.conj().T
    C,S,hf,x,_=wick(F,Q)
    H=-1j*sum(q@d for q,d in zip(al,D))+Ma@U-g*S@U
    dt=-1j*H
    def inner(A,V):return np.vdot(U,A@V)
    I=np.eye(len(F))
    L=-inner(I,dt).imag-sum(inner(a,d).imag for a,d in zip(al,D))-inner(Ma,U).real+g*C
    de=np.r_[dt[None],D]
    vec=np.r_[I[None],-al]
    sf=np.array([[-.5*(inner(vec[i],de[j]).imag+inner(vec[j],de[i]).imag) for j in range(4)]for i in range(4)])
    T=sf-np.diag(ETA)*L
    Jdiv=2*(inner(I,dt).real+sum(inner(a,d).real for a,d in zip(al,D)))
    Adiv=2*(inner(K,dt).real+sum(inner(a,d).real for a,d in zip(Q[1:],D)))
    Aw=(2j*inner(Ma@K,U)).real
    return C,L,T,Jdiv,Adiv-Aw
def local_checks():
    rng=np.random.default_rng(76001)
    tests={k:0. for k in ('euler','cubic_derivative','map_anticommutant','flux','trace','stress','lagrangian','vector_Ward','axial_Ward')}
    for i in range(440):
        N=1+i%3;n=2+i%7
        Q,al,B,K=op=ops(N)
        def C(*s):return (rng.normal(size=s)+1j*rng.normal(size=s))*.24
        U=C(4*N,n);D=C(3,4*N,n);F=U@U.conj().T
        C0,S,_,_,M=wick(F,Q)
        theta=rng.uniform(.01,2.,N)
        Ma=np.kron(np.diag(theta),beta)
        g=rng.uniform(.05,2.)*(-1. if i%4==0 else 1.)
        cr,L,T,j,a=stress(U,D,Ma,op,g)
        _,_,T0,_,_=stress(U,D,Ma,op,0.)
        def ck(k,v):tests[k]=max(tests[k],float(np.max(abs(v))))
        ck('euler',np.trace(F@S).real-2*C0)
        E=C(4*N,4*N);E=(E+E.conj().T)/2
        h=.1875 # functional is quadratic, central difference exact analytically
        ck('cubic_derivative',(wick(F+h*E,Q)[0]-wick(F-h*E,Q)[0])/(2*h)-np.trace(E@S).real)
        for ai in al:
            z=ai@F+F@ai
            ck('map_anticommutant',ai@M+M@ai+sum(e*q@z@q for e,q in zip(ETA,Q)))
        ck('flux',(T-T0)[0,1:])
        ck('stress',T-T0+g*C0*np.eye(4))
        d=rng.normal(size=3);d/=np.linalg.norm(d)
        ck('trace',(T-T0)[0,0]-d@(T-T0)[1:,1:]@d)
        ck('lagrangian',L+g*C0)
        ck('vector_Ward',j)
        ck('axial_Ward',a)
    assert max(tests.values())<2e-12,tests
    return dict(cases=440,max_residual=tests)
def fock(N):
    Q,*_=ops(N);D=4*N;n=2**D
    o=np.arange(n,dtype=int)
    cs=[]
    for j in range(D):
        A=np.zeros((n,n));sel=o[(o&(1<<j))!=0]
        row=sel^(1<<j)
        A[row,sel]=np.array([(-1)**int(v&(2**j-1)).bit_count() for v in sel])
        cs.append(A)
    def charge(R):
        terms=np.argwhere(abs(R)>0)
        return sum(R[i,j]*(cs[i].T@cs[j]) for i,j in terms)
    v=[charge(a) for a in Q]
    A=sum(e*(x@x-charge(a@a)) for e,x,a in zip(ETA,v,Q))
    return A
def fock_checks():
    rng=np.random.default_rng(76002);out=[]
    for N in (1,2):
        Q,*_=ops(N);D=4*N
        A=fock(N)
        sub=[[(sum(1<<i for i in S),S) for S in itertools.combinations(range(D),k)] for k in range(D+1)]
        err=0.;ranges=[];one=0.
        for i in range(18):
            R=rng.normal(size=(D,D))+1j*rng.normal(size=(D,D));V,_=np.linalg.qr(R)
            occ=(np.arange(D)<i%(D+1)).astype(float) if i<12 else rng.random(D)
            F=(V*occ)@V.conj().T
            X=0.
            for k,group in enumerate(sub):
                for _,S in group:
                    S=list(S)
                    t=np.ones(D,dtype=bool);t[S]=False
                    w=float(np.prod(occ[~t])*np.prod(1-occ[t]))
                    if w==0.:continue
                    u=np.zeros(2**D,complex)
                    for ix,B in group:
                        u[ix]=np.linalg.det(V[np.ix_(B,S)])
                    X+=w*np.vdot(u,A@u).real
            y=wick(F,Q)[0]
            ranges.append(y);err=max(err,abs(X-y))
            if i<12 and sum(occ)==1:one=max(one,abs(X),abs(y))
        assert err<8e-13,(N,err)
        out.append(dict(N=N,cases=18,max_error=err,one_particle_contact=one,range=[min(ranges),max(ranges)]))
    return out
if __name__=='__main__':print(json.dumps(dict(local=local_checks(),fock=fock_checks()),indent=2))
