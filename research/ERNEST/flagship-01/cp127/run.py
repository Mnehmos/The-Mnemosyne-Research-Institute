import json
import numpy as np
from scipy.optimize import minimize_scalar
from numpy.polynomial.legendre import leggauss
I=np.eye(2);Z=np.zeros_like(I);Pz=np.diag([1.,-1.])
B=np.diag([1.,1.,-1.,-1.]); Az=np.block([[Z,Pz],[Pz,Z]])
Sx=np.array([[0,1],[1,0]])
def gram(m,n):
    r,w=leggauss(n);r=(r+1)/2;w=w/2*r*r/(2*np.pi**2)
    E=np.hypot(r,m);v=r/E
    z,k=leggauss(6)
    out=np.zeros((12,12))
    for c,a in zip(z,k/2):
        f=np.array([np.ones_like(r),E,c*r])
        P=(np.eye(4)[None,:,:]+(m/E)[:,None,None]*B+c*v[:,None,None]*Az)*.5
        out+=np.einsum('ir,jr,rab,r->iajb',f,f,P,w*a).reshape(12,12)
    return out
def matrices(m,n):
    J=gram(m,n)
    e,U=np.linalg.eigh(J)
    assert min(e)>-1e-12
    h=(U*np.sqrt(np.maximum(e,0)))@U.T
    vv,E,z=np.split(h,3,axis=0)
    sym=lambda M:(M+M.T)/2
    rho=sym(vv.T@E)
    p=sym(vv.T@Az@z)
    flux=sym(vv.T@(z+Az@E))/2
    return rho,p,flux
def solve(m,n):
    rho,p,j=matrices(m,n)
    X=rho+j;Y=-p-j
    def spec(K):
        e,u=np.linalg.eigh(K)
        g=u[:,e>0]@u[:,e>0].T
        return e[e>0].sum(),g
    un,g=spec(Y)
    # Maximize Y subject to Y-X>=0. Its supporting linear functional is Y+t(Y-X), t>=0.
    opt=minimize_scalar(lambda t:spec(Y+t*(Y-X))[0],bounds=(0,12),method='bounded',options={"xatol":1e-13})
    joint=min(un,opt.fun)
    # If a non-unique spectral optimum sits at the kink, get a feasible primal by mixing either side.
    if np.trace(g@(Y-X))>=-1e-12:
        test=g
    else:
        delta=1e-6
        gg=[spec(Y+t*(Y-X))[1] for t in (max(0,opt.x-delta),opt.x+delta)]
        k=[np.trace(q@(Y-X)) for q in gg]
        if k[0]>=0:test=gg[0]
        elif k[1]>=0:test=(k[1]*gg[0]-k[0]*gg[1])/(k[1]-k[0])
        else:raise AssertionError(k)
    a,b=np.trace(X@test),np.trace(Y@test)
    assert b>=a-2e-9 and joint-b<1e-7
    return dict(m=m,n=n,un=un,joint=joint,X=a,Y=b,rho=np.trace(rho@test),p=np.trace(p@test),j=np.trace(j@test),
         threshold=np.sqrt(1/(8*np.pi*joint)))
def massless_exact():
    a=1/(6*np.pi**2);b=1/(8*np.pi**2);c=1/(10*np.pi**2)
    out=0.
    for s in (-1,1):
        l=.5+s;h=s*.5
        u=b*(l*s/6+h/2)
        w=c*(l*l/6+l*h*s/3+h*h/2)
        out+=(np.sqrt((a/2)*w)-u)
    return out
rows=[]
for mass in (0,.1,.25,.5,1.,2.,5.):
    l=[solve(mass,n) for n in (16,32,64)]
    assert abs(l[0]['joint']-l[-1]['joint'])<1e-9
    rows+=l
assert abs(rows[0]['un']-massless_exact())<1e-12
X0=(1/8-2/(9*np.sqrt(10)))/np.pi**2
Y0=(1/(3*np.sqrt(10))-1/24)/np.pi**2
assert abs(rows[0]['X']-X0)<1e-12 and abs(Y0-massless_exact())<1e-12 and X0<Y0
print(json.dumps(dict(exact_massless=massless_exact(),massless_X=X0,results=rows),indent=2))
