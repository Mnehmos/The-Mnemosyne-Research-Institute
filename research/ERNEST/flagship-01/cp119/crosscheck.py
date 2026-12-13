import json
import numpy as np
from scipy.integrate import solve_ivp, quad
import scipy.linalg as la
from numpy.polynomial.legendre import leggauss
from verify import solve

z,N,L,y0=.1,1,4.,.2
n=12
q,w=leggauss(n)
x=np.r_[(1+q)/2,1+(L-1)*(1+q)/2]
v=x*np.sqrt(np.r_[w/2,w*(L-1)/2])
S=np.sign(x-1); D=2*(x-1)
A=np.sqrt(2*N/(3*np.pi)); pf=np.sqrt(z/N)/L; c=1/(3*np.pi)
dim=x.size
def direct(closed):
    d=pf*(1-y0); pi=pf*y0
    def m(t,m0):
        p=pi+d*t*t
        Hfactor=(p+pi)*(1-c*(p*p+pi*pi)) if closed else 1-c*p*p
        fac=(2*np.sqrt(d)/(A*p*np.sqrt(Hfactor))) if closed else (2*d*t/(A*p*p*np.sqrt(Hfactor)))
        u=m0.reshape(dim,dim)
        k=-3*p*p/np.pi
        return (-1j*fac*(D[:,None]*u+k*(S*v)[:,None]*(v@u))).reshape(-1)
    row={}
    for tol in [1e-9,3e-11]:
        sol=solve_ivp(m,(0.,1.),np.eye(dim,dtype=complex).reshape(-1),method='DOP853',rtol=tol,atol=tol/50)
        assert sol.success
        u=sol.y[:,-1].reshape(dim,dim)
        W=2*abs(x-1)+2
        val=la.svdvals(np.sqrt(W[:,None]/W)*u)[0]
        Jerr=np.max(abs((u.conj().T*S)@u-np.diag(S)))
        row[str(tol)]=[val,Jerr,sol.nfev]
    assert abs(row["1e-09"][0]-row["3e-11"][0])<4e-7
    if not closed:
        st=solve(z,N,L,y0,n,32768,-1.)["gain"]
        assert abs(st-val)<5e-7
        row["strang"]=st
    return row
print(json.dumps(dict(flat=direct(False),closed_from_turnaround=direct(True)),indent=2))
