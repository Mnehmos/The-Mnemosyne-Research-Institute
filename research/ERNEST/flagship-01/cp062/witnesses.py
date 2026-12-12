"""Numerical controls only: allow the loose all-sign shell bound and test actual q."""
import numpy as np
from scipy.special import roots_legendre
from scipy.linalg import eigh
from scipy.integrate import solve_ivp
from scout import data,dual,ops,frame,B

def run(R,L,s,n,m=36):
    # Reuse fixed high quality thresholds from the scout as an independent mesh check.
    Z,d,j,Q,J,A=data(R,s,n,m)
    t=dual(R,L,s,'free' if R==16 else 'unrestricted')[1]
    mats=np.array([d+j,d-j,Q-A]) if R==16 else np.array([d-j,Q-A])
    S=Z-np.einsum('i,ijk->jk',t,mats,optimize=True)
    l,V=eigh(S,subset_by_index=(n-1,n-1))
    y=V[:,-1]*np.sqrt(R*L)
    norm=lambda O:(y.conj()@O@y).real
    y*=.999999/np.sqrt(max(1,*[norm(x) for x in mats]))
    d0,j0=norm(d),norm(j)
    x,w=roots_legendre(n);p,w=2*(1+x),2*w
    def vals(r):
        D,J=ops(r,p,w)
        return norm(D),norm(J)
    def rhs(r,q):
        den,cur=vals(r)
        return [den-np.sqrt(max(float(q[0]),0)/r)*cur]
    sr=np.linspace(R,s,501)
    sol=solve_ivp(rhs,(R,s),[R],t_eval=sr,rtol=2e-10,atol=2e-11,max_step=(s-R)/500)
    q=sol.y[0]/sol.t
    dd,jj=np.array([vals(r) for r in sr]).T
    print(dict(R=R,n=n,score=norm(Z),d0=d0,j0=j0,
               cut=[norm(x) for x in mats],q_end=q[-1],q_max=max(q),max_q_r=sr[np.argmax(q)],density_min=min(dd),
               current_min=min(jj),current_max=max(jj)),flush=True)
if __name__=='__main__':
    for n in [70,100]:
        for R,L,s in [(6,1,7.46),(9,.75,10.54),(16,.75,17.54)]:
            run(R,L,s,n)
