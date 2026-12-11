# Separable calibration LP for kappa_DEC lower bound: Phi = e^s alpha(x,z) + beta(x,z).
import numpy as np, scipy.sparse as sp, sys
from scipy.optimize import linprog
Nx=int(sys.argv[1]); Nz=int(sys.argv[2]); X=float(sys.argv[3]); Z=float(sys.argv[4])
xs=np.linspace(0,X,Nx); zs=np.linspace(-Z,Z,Nz); hx=xs[1]-xs[0]; hz=zs[1]-zs[0]
n=Nx*Nz; idx=lambda i,j:i*Nz+j
# variables: alpha (n), beta (n), kappa (1)
NV=2*n+1; K=2*n
def Dx(i,j):  # list of (index, coeff) for d/dx at node
    if 0<i<Nx-1: return [(idx(i+1,j),1/(2*hx)),(idx(i-1,j),-1/(2*hx))]
    if i==0: return [(idx(1,j),1/hx),(idx(0,j),-1/hx)]
    return [(idx(i,j),1/hx),(idx(i-1,j),-1/hx)]
def Dz(i,j):
    if 0<j<Nz-1: return [(idx(i,j+1),1/(2*hz)),(idx(i,j-1),-1/(2*hz))]
    if j==0: return [(idx(i,1),1/hz),(idx(i,0),-1/hz)]
    return [(idx(i,j),1/hz),(idx(i,j-1),-1/hz)]
rows=[];cols=[];vals=[];rhs=[];r=0
def add(terms,const):  # constraint sum(terms) + const >= 0  ->  -sum <= const
    global r
    for c,v in terms: rows.append(r);cols.append(c);vals.append(-v)
    rhs.append(const); r+=1
for i,x in enumerate(xs):
    w=1-x; q=np.sqrt(w)
    for j,z in enumerate(zs):
        k=idx(i,j); az=abs(z)
        # g1 (alpha): a1 = -al + al_x x + al_z z(x+z)/(2w); b1 = 1/(2q) - al_x + al_z (x+z)/(2w); c1 = -2 al_z
        def g(off, kap):  # returns dict pieces for function at offset off (0 alpha, n beta)
            a=[];b=[];c=[]
            for (m,v) in Dx(i,j): a.append((off+m,v*x)); b.append((off+m,-v))
            for (m,v) in Dz(i,j):
                a.append((off+m,v*z*(x+z)/(2*w))); b.append((off+m,v*(x+z)/(2*w))); c.append((off+m,-2*v))
            return a,b,c
        a1,b1,c1=g(0,0); a1=a1+[(k,-1.0)]; b1c=1/(2*q); a1c=0.0
        a0,b0,c0=g(n,1); a0=a0+[(K,-z/(2*w))]; b0=b0+[(K,-1/(2*w))]
        for sgn in (1,-1):
            # g1: b+sgn c >=0 ; a + (b+sgn c)|z| >= 0
            add(b1+[(m,sgn*v) for m,v in c1], b1c)
            add(a1+[(m,v*az) for m,v in b1]+[(m,sgn*v*az) for m,v in c1], b1c*az)
            # g0+g1
            B=b1+b0; C=c1+c0; A=a1+a0
            add(B+[(m,sgn*v) for m,v in C], b1c)
            add(A+[(m,v*az) for m,v in B]+[(m,sgn*v*az) for m,v in C], b1c*az)
j0=Nz//2; assert abs(zs[j0])<1e-12
for i in range(Nx):
    add([(idx(i,j0),1.0)],0.0)                       # alpha(x,0)>=0
    add([(idx(i,j0),1.0),(n+idx(i,j0),1.0)],0.0)     # alpha+beta >=0 at z=0
A=sp.csr_matrix((vals,(rows,cols)),shape=(r,NV))
Aeq=sp.csr_matrix(([1.0,1.0],([0,0],[idx(0,j0),n+idx(0,j0)])),shape=(1,NV))
cobj=np.zeros(NV); cobj[K]=-1
bounds=[(-50,50)]*(2*n)+[(0,1)]
res=linprog(cobj,A_ub=A,b_ub=np.array(rhs),A_eq=Aeq,b_eq=[0.0],bounds=bounds,method='highs')
print(Nx,Nz,X,Z,res.status,res.message[:60],"kappa=",-res.fun if res.status==0 else None, flush=True)
if res.status==0: np.save(f"sol_{Nx}_{Nz}_{X}_{Z}.npy",res.x)
