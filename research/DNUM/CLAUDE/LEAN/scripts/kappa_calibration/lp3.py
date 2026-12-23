# Separable calibration LP, smooth basis. Phi = e^s alpha(x,z) + beta(x,z),
# alpha, beta = sum c_{pq} sigma^p z^q, sigma = sqrt(1-x), p in [pmin..pmax], q in [0..qmax].
# Exact derivatives; constraints sampled densely on (x,z) in [0,X]x[-Z,Z].
import numpy as np, sys, itertools, scipy.sparse as sp
from scipy.optimize import linprog
pmin,pmax,qmax,X,Z,Nx,Nz=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5]),int(sys.argv[6]),int(sys.argv[7])
B=[(p,0) for p in range(pmin,pmax+1)]+[(-1,1)]; nb=len(B)
NV=2*nb+1; K=2*nb
def basis(x,z):
    s=np.sqrt(1-x); f=[];fx=[];fz=[]
    for p,q in B:
        f.append(s**p*z**q)
        fx.append(-p/2*s**(p-2)*z**q)          # d sigma^p/dx = p sigma^(p-1) * (-1/(2 sigma))
        fz.append(s**p*q*z**(q-1) if q>0 else 0.0)
    return np.array(f),np.array(fx),np.array(fz)
xs=1-np.linspace(1,np.sqrt(1-X),Nx)**2      # cluster near x=X via sigma-uniform grid
zs=np.concatenate([-np.geomspace(1e-3,Z,Nz),[0.0],np.geomspace(1e-3,Z,Nz)])
R=[];rhs=[]
def row(): return np.zeros(NV)
for x in xs:
    w=1-x; q=np.sqrt(w)
    for z in zs:
        f,fx,fz=basis(x,z); az=abs(z)
        # g1 = a1 + b1 u + c1 v  (alpha block 0:nb)
        a1=row(); b1=row(); c1=row()
        a1[:nb]=-f+fx*x+fz*z*(x+z)/(2*w); b1[:nb]=-fx+fz*(x+z)/(2*w); c1[:nb]=-2*fz
        b1c=1/(2*q)
        a0=row(); b0=row(); c0=row()
        a0[nb:2*nb]=fx*x+fz*z*(x+z)/(2*w); b0[nb:2*nb]=-fx+fz*(x+z)/(2*w); c0[nb:2*nb]=-2*fz
        a0[K]=-z/(2*w); b0[K]=-1/(2*w)
        for sg in (1,-1):
            for (a,b,c) in ((a1,b1,c1),(a1+a0,b1+b0,c1+c0)):
                R.append(-(b+sg*c)); rhs.append(b1c)
                R.append(-(a+(b+sg*c)*az)); rhs.append(b1c*az)
# terminal: alpha(x,0)>=0, alpha+beta>=0 at z=0 ; start alpha+beta=0 at (0,0)
for x in np.linspace(0,X,4*Nx):
    f,_,_=basis(x,0.0); r1=row(); r1[:nb]=-f; R.append(r1); rhs.append(0.0)
    r2=row(); r2[:nb]=-f; r2[nb:2*nb]=-f; R.append(r2); rhs.append(0.0)
f0,_,_=basis(0.0,0.0); eq=row(); eq[:nb]=f0; eq[nb:2*nb]=f0
A=sp.csr_matrix(np.array(R)); c=np.zeros(NV); c[K]=-1
res=linprog(c,A_ub=A,b_ub=np.array(rhs),A_eq=eq[None,:],b_eq=[0.0],bounds=[(-1e3,1e3)]*(2*nb)+[(0,1)],method='highs')
print(sys.argv[1:],res.status,"kappa=",(-res.fun if res.status==0 else res.message[:50]),flush=True)
if res.status==0: np.save("sol3_"+"_".join(sys.argv[1:])+".npy",res.x)
