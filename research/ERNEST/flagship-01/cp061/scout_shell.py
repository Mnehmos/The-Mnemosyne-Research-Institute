import sys
from operators import *
from scipy.optimize import minimize
def matrices(R,s,n=180,m=92):
    x,w=roots_legendre(n); P=2*(1+x); W=2*w
    frac,wr=roots_legendre(m)
    S=np.stack([frame(r,P,W) for r in R+(1+frac)*(s-R)/2])
    A=frame(R,P,W);Z=A.T@B(R)@A;Dloc=A.T@D@A
    Q=np.einsum('riq,ij,rjp,r->qp',S,D,S,wr/2,optimize=True)
    return Z,Dloc,Q
def search(R,L,s,n=100,m=70):
    Z,Dr,Q=matrices(R,s,n,m)
    def opt(t):
        x,U=np.linalg.eigh(Z-t[0]*Dr-t[1]*Q)
        u=U[:,-1]
        if x[-1]<=0:return sum(t),np.ones(2)
        return sum(t)+L*R*x[-1], np.ones(2)-L*R*np.array([u@Dr@u,u@Q@u])
    o=minimize(opt,[.32,.12],method='L-BFGS-B',bounds=[(0,None)]*2,jac=True,
               options={'ftol':1e-13,'gtol':1e-8})
    return o.fun,o.x
if __name__=='__main__':
  for R,L,s in [(6,1,7.46),(9,.75,10.54),(12,.75,13.54),(16,.75,17.54)]:
    for a in [R,s-.7,s,s+.7,s+1.4]:
      print(R,L,a,search(R,L,a),flush=True)
