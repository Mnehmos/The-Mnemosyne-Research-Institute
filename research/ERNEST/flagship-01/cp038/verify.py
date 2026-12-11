"""CP038 finite Hamiltonian reproducibility; synthetic models, not gauge-matched matter."""
import csv,sys
import numpy as np

rng=np.random.default_rng(38014)

def J(n):
    return np.kron(np.eye(n),np.array([[0.,1.],[-1.,0.]]))

def Lmake(K,T,D,B,F,G,W):
    L=np.zeros((len(D)+2,len(D)+2))
    L[0,0],L[1,1]=K,T
    L[2:,2:]=np.diag(D)
    L[0,2:]=L[2:,0]=B
    v=np.r_[0,F,G]
    return L+W*np.outer(v,v)

rows=[]
residual=rate=energy_error=0.
rescued=0
for j in range(300):
    n=int(rng.integers(1,19))
    D=np.repeat(np.exp(rng.uniform(-3,2,n)),2)
    B=rng.normal(size=2*n)/n**.5
    G=rng.normal(size=2*n)/n**.5
    T,W=np.exp(rng.uniform(-2,2,2))
    F=rng.uniform(-5,5)
    wb=1/(1/W+F**2/T)
    contract=lambda u,v:np.dot(u/D,v)
    if j%2==0:
        B-=G*(contract(G,B)/contract(G,G))
    unlock=contract(B,B)
    credit=contract(B,G)**2/(1/wb+contract(G,G))
    margin=np.exp(rng.uniform(-7,0))
    # Half the tests use parity-decoupled static vertices; the others may be Gauss-stabilized.
    K=unlock-credit+margin
    L=Lmake(K,T,D,B,F,G,W)
    sc=L[0,0]-L[0,1:]@np.linalg.solve(L[1:,1:],L[1:,0])
    zmat=np.diag(D)+wb*np.outer(G,G)
    cross=K-B@np.linalg.solve(zmat,B)
    err=max(abs(sc-margin),abs(cross-margin))
    ev=np.linalg.eigvals(J(n+1)@L)
    rate=max(rate,np.max(np.abs(ev.real)))
    assert err<1e-10 and np.linalg.eigvalsh(L)[0]>0 and np.max(np.abs(ev.real))<1e-9
    if j%2==0:
        assert credit<1e-26
    rescued+=int(K-unlock<0)
    residual=max(residual,err)
    A=J(n+1)@L
    ee=np.max(np.abs(A.T@L+L@A))
    energy_error=max(energy_error,ee)
    rows.append(['passive',j,n,K-unlock,credit,sc,np.max(np.abs(ev.real)),np.linalg.eigvalsh(L)[0]])
print('Python',sys.version.split()[0],'NumPy',np.__version__)
print('300 passive models; max Schur discrepancy:',residual)
print('max absolute real part of frequency generator:',rate)
print('max conservation matrix error:',energy_error)
print('positive Gauss-reduced stiffness despite negative unlocked stiffness:',rescued)
assert rescued>0

# Passive transition, negative reduced stiffness: genuine real growth eigenvalue.
L=Lmake(.2,1,np.ones(2),np.array([1.,0]),1,np.array([0.,1.]),1)
r=np.linalg.eigvals(J(2)@L)
assert max(r.real)>0.1
print('negative stiffness, max growth:',max(r.real))
rows.append(['negative_static',0,1,-.8,0,-.8,max(r.real),np.linalg.eigvalsh(L)[0]])

# A semidefinite free direction can give linear growth, not exponential growth.
L=np.diag([0.,1.,2.,2.])
A=J(2)@L
assert max(np.abs(np.linalg.eigvals(A).real))<1e-12
assert np.allclose((np.eye(2)+5*A[:2,:2])@np.array([0,1]),[5,1])
print('zero gap free mode: x(5)=5 for p(0)=1')

# An inverted matter oscillator: static x-only Schur stays positive;
# pure real generator eigenvalues are absent, complex quartet unstable.
c=.2
L=Lmake(1.,1.,-np.ones(2),np.array([c,0]),0.,np.zeros(2),1.)
ev=np.linalg.eigvals(J(2)@L)
assert np.count_nonzero(ev.real>0)==2 and np.all(np.abs(ev.imag)>.99)
assert np.allclose(np.sort(np.abs(ev.real)),abs(np.sqrt(1+1j*c).imag))
print('inverted mode: reduced static curvature',1+c*c,'eigenvalues',ev)
rows.append(['inverted',0,1,1+c*c,0,1+c*c,max(ev.real),np.linalg.eigvalsh(L)[0]])

with open(sys.argv[1] if len(sys.argv)>1 else 'checks.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['case','sample','n','unconstrained_static','Gauss_increment','reduced_static','max_real_or_abs','smallest_energy_eigenvalue'])
    w.writerows(rows)
