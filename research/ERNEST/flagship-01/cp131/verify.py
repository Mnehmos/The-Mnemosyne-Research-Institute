import json
import numpy as np
import sympy as s
I=s.I
pauli=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-I],[I,0]]),s.diag(1,-1)]
z=s.zeros(2)
beta=s.diag(1,1,-1,-1)
alpha=[z.row_join(t).col_join(t.row_join(z)) for t in pauli]
gamma=[beta,*[beta*a for a in alpha]]
comm=lambda A,B:A*B-B*A
for a in range(4):
    for b in range(4):
        assert gamma[a]*gamma[b]+gamma[b]*gamma[a] == (2*(1 if a==0 else -1)*s.eye(4) if a==b else s.zeros(4))
h,j,k,l,b,t=s.symbols("k1 k2 k3 k12 k13 k23",real=True)
K=s.Matrix([[h,l,b],[l,j,t],[b,t,k]])
B=[]
# Build boost via tetrad omega_{0j}=-K_ij, omega_{j0}=K_ij independently.
for i in range(3):
    omega=s.zeros(4)
    for p in range(3):
        omega[0,p+1]=-K[i,p];omega[p+1,0]=K[i,p]
    B.append(sum((omega[a,c]*gamma[a]*gamma[c]/4 for a in range(4) for c in range(4)),s.zeros(4)))
D=(-sum((a*b for a,b in zip(alpha,B)),s.zeros(4))).applyfunc(s.simplify)
assert (D-s.trace(K)*s.eye(4)/2).applyfunc(s.simplify)==s.zeros(4)
T=lambda M,B:(M*B-B.adjoint()*M).applyfunc(s.simplify)
Id=s.eye(4)
assert T(Id,D)==s.zeros(4)
for i in range(3):
    assert T(Id,B[i])+T(-alpha[i],D)==s.zeros(4)
for i in range(3):
    for j0 in range(3):
        direct=(I/4*(T(-alpha[i],B[j0])+T(-alpha[j0],B[i]))).applyfunc(s.simplify)
        expect=(I/8*sum((K[j0,c]*comm(alpha[i],alpha[c])+K[i,c]*comm(alpha[j0],alpha[c]) for c in range(3)),s.zeros(4))).applyfunc(s.simplify)
        assert (direct-expect).applyfunc(s.simplify)==s.zeros(4) and (direct.adjoint()-direct).applyfunc(s.simplify)==s.zeros(4)
        diagK=direct.subs({l:0,b:0,t:0})
        if i==j0:assert diagK==s.zeros(4)
        if (i,j0)==(0,1):
            probe=diagK.subs({h:1,j:3,k:3})
            assert probe!=s.zeros(4)
            ev=[float(x) for x,mul in probe.eigenvals().items() for _ in range(mul)]
# Independent finite-dimensional compression control with local rows untouched.
rng=np.random.default_rng(131)
az=lambda n,m:rng.standard_normal((n,m))+1j*rng.standard_normal((n,m))
def sym_sqrt(E):
    e,U=np.linalg.eigh(E)
    assert min(e)>-1e-12
    return (U*np.sqrt(np.maximum(e,0)))@U.conj().T
errs=[]
for n,r in [(10,2),(36,7),(100,20)]:
    V=np.linalg.qr(az(n,r))[0]
    cut=np.r_[np.ones(n//3),np.linspace(.9,0,n-n//3-r),np.zeros(r)]
    W=cut[:,None]*V
    remote=np.r_[np.zeros((n-r,r)),np.eye(r)]
    Vc=W+remote@sym_sqrt(np.eye(r)-W.conj().T@W)
    Q=np.eye(n)-Vc@Vc.conj().T
    C0=np.linalg.qr(az(n,n))[0]
    C=(C0*rng.uniform(0,1,n))@C0.conj().T
    U=np.linalg.qr(az(r,r))[0]
    a=(U*rng.uniform(0,1,r))@U.conj().T
    A=Vc@a@Vc.conj().T
    ce=Q@C@Q; co=ce+A
    ee=np.linalg.eigvalsh(ce);eo=np.linalg.eigvalsh(co)
    gram=float(np.max(abs(Vc.conj().T@Vc-np.eye(r))))
    local=float(np.max(abs(Vc[:n//3]-V[:n//3])))
    assert gram<1e-12 and local==0
    assert min(ee)>-1e-12 and min(eo)>-1e-12 and max(eo)<1+1e-12
    err=float(np.max(abs((co-ce)-A)))
    assert err<1e-12
    errs.append([n,r,gram,local,err,float(min(ee)),float(max(eo))])
result=dict(exact_clifford=True,exact_general_symmetric_K=True,nonzero_shear_probe_eigenvalues=ev,
            compact_completion_controls=errs,
            target_budget_rho_plus_j=1-0.88830167721138,target_budget_p_plus_j=1.08179385546672-1)
print(json.dumps(result,indent=2))
