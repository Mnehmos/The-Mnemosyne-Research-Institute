"""Numerical dual on exact condition family; upper results above 1 are inconclusive."""
import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import minimize
from scipy.linalg import eigh
from scout import ops,frame,B

def run(R,L,s,points,n=55):
    x,w=roots_legendre(n);p,w=2*(1+x),2*w
    xr,wr=roots_legendre(30)
    f=frame(R,p,w);Z=f.T@B(R)@f
    D,J=ops(R,p,w)
    # comparison envelope a= 16 sqrt(3)^-1 H/R throughout the shell
    mats=[D-J]
    for b in np.linspace(R,s,points+1)[1:]:
        r=R+(b-R)*(1+xr)/2; a=16/np.sqrt(3)*L
        ww=wr*np.exp(-a*(r-R)); ww/=ww.sum()
        mats.append(np.einsum('k,kij->ij',ww,np.array([d-j for rr in r for d,j in [ops(rr,p,w)]])))
    mats=np.array(mats)
    def vv(t):
        M=Z-np.einsum('k,kij->ij',t,mats)
        eig,V=eigh(M,subset_by_index=(len(M)-1,len(M)-1))
        v=V[:,0]
        return t.sum()+R*L*max(0,eig[0]), 1-R*L*np.einsum('i,kij,j->k',v.conj(),mats,v).real
    t=np.full(len(mats),.03)
    fit=minimize(vv,t,jac=True,method='L-BFGS-B',bounds=[(0,None)]*len(t),
                 options={'ftol':1e-13,'gtol':1e-8,'maxiter':300})
    print(dict(R=R,n=n,prefixes=points,candidate=fit.fun,status=fit.status,
               weights=fit.x.round(7).tolist()),flush=True)
if __name__=='__main__':
    for R,L,s in [(6,1,7.46),(9,.75,10.54)]:
        for k in [1,4,8,16]:run(R,L,s,k)
