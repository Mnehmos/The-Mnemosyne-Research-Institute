"""CP004 sign, stationary gap and null-stress checks. Python 3 + NumPy."""
import csv
from pathlib import Path
import numpy as np
rng=np.random.default_rng(14004)
I=np.eye(4)
p1=np.array([[0,1],[1,0]])
p2=np.array([[0,-1j],[1j,0]])
p3=np.diag([1,-1])
alpha=[np.kron(p1,s) for s in [p1,p2,p3]]
beta=np.kron(p3,np.eye(2))
gamma=[beta]+[beta@a for a in alpha]
g5=1j*gamma[0]@gamma[1]@gamma[2]@gamma[3]
G=[g@g5 for g in gamma]
eta=[1,-1,-1,-1]
ann=np.zeros((4,16,16))
for j in range(4):
    for b in range(16):
        if (b>>j)&1:
            ann[j,b^(1<<j),b]=(-1)**((b&((1<<j)-1)).bit_count())
def op(i,j,k,l):
    return ann[i].T@ann[k].T@ann[l]@ann[j]
O=sum(eta[a]*(beta@G[a])[i,j]*(beta@G[a])[k,l]*op(i,j,k,l)
      for a,i,j,k,l in np.ndindex(4,4,4,4,4))
assert abs(O[3,3]-6)<1e-12 and max(abs(O[b,b]) for b in [0,1,2,4,8])<1e-12
trace_err=0
for _ in range(100):
    s,n=rng.random(2); s*=n
    D=(s*I+n*beta)/4
    wick=lambda A:-sum(t*np.trace(g@A@g@A) for t,g in zip(eta,G))
    prob=np.diag(D@beta).real
    state_weights=np.array([np.prod([prob[j] if (b>>j)&1 else 1-prob[j]
                                              for j in range(4)]) for b in range(16)])
    trace_err=max(trace_err,abs(wick(D)-s*s-n*n/2),abs(state_weights@O.diagonal()-wick(D)))
assert trace_err<1e-12

def state(p,N,m,C):
    n=N.sum()
    lo,hi=m,m+2*C*n
    for _ in range(66):
        M=(lo+hi)/2
        E=np.sqrt(M*M+(p*p).sum(axis=1))
        if M-m-2*C*np.dot(N,M/E)>0: hi=M
        else: lo=M
    M=(lo+hi)/2
    E=np.sqrt(M*M+(p*p).sum(axis=1))
    s=np.dot(N,M/E)
    err=abs(M-m-2*C*s)/max(1,M)
    # use nonsingular, equivalent stationary energy functional also for C=0
    rho=np.dot(N,E)-C*s*s+C*n*n/2
    return rho,E,M,err

max_gap=0
fd=np.zeros(3)
min_tkk=np.inf
free_err=0
hs=np.array([.02,.01,.005])
for j in range(120):
    p=rng.normal(size=(36,3))*10**rng.uniform(-.6,.6,3)
    N=rng.uniform(.1,1,len(p)); N*=10**rng.uniform(-1,1)/N.sum()
    u=rng.normal(size=3);u/=np.linalg.norm(u)
    m=10**rng.uniform(-1,1)
    C=0 if j%6==0 else 10**rng.uniform(-2,1)
    rho,E,M,err=state(p,N,m,C)
    max_gap=max(max_gap,err)
    if C==0: free_err=max(free_err,abs(M-m))
    pu=p@u
    tkk=np.dot(N,E+pu**2/E)+C*N.sum()**2
    min_tkk=min(min_tkk,tkk)
    def strain(e):
        pp=p+np.expm1(e)*pu[:,None]*u
        return state(pp,N*np.exp(e),m,C)[0]
    approx=np.array([(strain(h)-strain(-h))/(2*h) for h in hs])
    fd=np.maximum(fd,abs(approx/tkk-1))
assert min_tkk>0 and max_gap<1e-12 and free_err==0
assert np.all((fd[:-1]/fd[1:]>3.9)&(fd[:-1]/fd[1:]<4.1))
result=[('fock_operator_cases',100),('max_gamma_vs_fock_absolute_error',trace_err),
        ('two_occupied_rest_modes_contact',O[3,3].real),
        ('one_mode_contact',O[1,1].real),('pressure_cases',120),
        ('min_dimensionless_null_stress',min_tkk),
        ('max_scaled_gap_residual',max_gap),('free_limit_mass_error',free_err)]
result.extend((f'max_relative_null_difference_h_{h}',d) for h,d in zip(hs,fd))
with Path(__file__).with_name('cp004_results.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['check','value']);w.writerows(result)
print(*result,sep='\n')
