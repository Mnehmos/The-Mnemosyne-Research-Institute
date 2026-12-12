"""Frame compression of CP071 local/outward-shell dual at finite or infinite radius."""
import math
import numpy as np
from scipy.special import roots_legendre
from scipy.linalg import eigh
from scipy.optimize import minimize

pi=np.pi; g=3*pi/2
def gauss(n,L):
    p,w=roots_legendre(n);return (p+1)*L/2,w*L/2
def kernels(p,w):
    E=np.hypot(p,1.)
    # The formulas extend analytically across p=0 in p; beta~p/2.
    a=np.sqrt(E+1)/(2*pi*np.sqrt(2)*E)
    b=p/(2*pi*np.sqrt(2)*E*np.sqrt(E+1))
    return E,a*np.sqrt(w),b*np.sqrt(w)
def rows(x,p,a,b,R=np.inf,par=0):
    if par:a,b=b,a
    if np.isfinite(R):
        y=np.outer(x+R,p)
        return np.stack((a*np.sin(y),b*(-np.cos(y)+np.sinc(y/pi))),axis=1)
    y=np.outer(x,p);sn,cs=np.sin(y),np.cos(y)
    return np.stack((np.column_stack((a*cs,a*sn)),np.column_stack((b*sn,-b*cs))),axis=1)/np.sqrt(2)
def axcap(p,w,r):
    E,a,b=kernels(p,w)
    F=rows(np.array([0.]),p,a,b,r,0)[0]
    O=rows(np.array([0.]),p,a,b,r,1)[0]
    G=F@F.T;H=O@O.T
    tr=np.trace(G@H);delta=np.linalg.det(G)*np.linalg.det(H)
    return 2*np.sqrt(.5*(tr+np.sqrt(max(0,tr*tr-4*delta))))
def axial_inf(L):
    return np.sqrt(np.arcsinh(L)**2-np.arctan(L)**2)/(8*pi*pi)
def make_base(R,L,u,eps,hs,n,nx,cap_mode="integrated",sparsify=True):
    finite=np.isfinite(R)
    G=1.;s0=u/(2*G*(1-eps))  # Ecap/R
    xs=np.array(hs)/L
    p,w=gauss(n,L);E,a,b=kernels(p,w)
    Em=E if finite else np.tile(E,2)
    xg,wg=roots_legendre(nx)
    xpart=[];wpart=[];counts=[]
    for lo,hi in zip(np.r_[0,xs[:-1]],xs):
        ns=max(1,int(np.ceil((hi-lo)*L/8-1e-10)))
        knots=np.linspace(lo,hi,ns+1)
        for aa,bb in zip(knots[:-1],knots[1:]):
            xpart.append((bb+aa)/2+(bb-aa)*xg/2)
            wpart.append((bb-aa)*wg/2)
        counts.append(len(xpart)*nx)
    C=[];GMs=[]
    for par in range(2 if finite else 1):
        XX=rows(np.r_[0,np.concatenate(xpart)],p,a,b,R,par)
        fl=np.sqrt(np.r_[1.,np.concatenate(wpart)])
        W=(XX*fl[:,None,None]).reshape((2*(1+counts[-1]),-1))
        W=np.vstack([W,W*Em])
        Gm=W@W.T
        e,V=eigh(Gm)
        abstail=float(np.sqrt(np.sum(np.maximum(e[e<=5e-14],0))))
        ix=(e>5e-14) if sparsify else (e>0)
        Y=V[:,ix]*np.sqrt(e[ix])
        Lr=len(W)//2
        X=Y[:Lr];Y2=Y[Lr:]
        def sym(A,B):M=A.T@B;return M+M.T
        sign=1 if par==0 else -1
        cross=0. if not finite else 1/R
        Z=8*pi*s0*X[:2].T@np.array([[sign,cross],[cross,-sign]])@X[:2]
        D=8*pi*s0*sym(X[:2],Y2[:2])
        shells=np.array([4*pi*sym(X[2:2*(1+k)],Y2[2:2*(1+k)]) for k in counts])
        # Return basis in quadrature l2 for explicit witnesses.
        Q=W.T@V[:,ix]/np.sqrt(e[ix])
        C.append(dict(Z=Z,D=D,Sh=shells,Q=Q,tail=abstail,Gm=Gm))
    if finite:
        if cap_mode=="uniform":
            c=np.sqrt(9*np.arcsinh(L)**2-np.arctan(L)**2)/(4*pi*pi)
            vals=c*c*(1/R-1/(R+xs))
            cR=c
        else:
            rg,wrg=roots_legendre(20)
            def cum(y):
                r=R+y*(rg+1)/2
                return y/2*np.dot(wrg,np.array([axcap(p,w,z) for z in r])**2/r**2)
            vals=np.array([cum(x) for x in xs]);cR=axcap(p,w,R)
        cb=np.minimum(eps,4*pi*g*s0*R*vals)
        RHS=np.r_[(1+8*pi*g*(s0*cR)**2)/R,xs/(2*s0*R)]
    else:cb=np.zeros(len(xs));RHS=np.zeros(1+len(xs))
    return dict(blocks=C,RHS=RHS,cb=cb,radial_end=xs,cutoff=L,grid=(p,w),R=R,u=u,eps=eps,n=n,nx=nx)

def dual(B,y,gradient=True,use_full=False):
    k0=y[0];lam=y[1:]
    const=float(B['RHS']@y)
    shift=float(B['cb']@lam)
    eigs=[]
    for b in B['blocks']:
        H=b['Z']-k0*b['D']-np.tensordot(lam,b['Sh'],axes=(0,0))
        if gradient:
            e,v=eigh(H,subset_by_index=[len(H)-1,len(H)-1])
            eigs.append((e[0],v[:,0],b))
        else:
            e=eigh(H,subset_by_index=[len(H)-1,len(H)-1],eigvals_only=True)
            eigs.append((e[0],None,b))
    e,v,b=max(eigs,key=lambda a:a[0])
    value=const+shift+max(0,e)
    if not gradient:return value
    grad=B['RHS']+np.r_[0,B['cb']]
    if e>0:grad=grad-np.r_[v@b['D']@v,[v@S@v for S in b['Sh']]]
    return value,grad

def optimize(B,hint=None):
    dim=len(B['RHS'])
    x0=np.r_[.25,np.ones(dim-1)*.18]
    starts=[x0,np.r_[.35,np.zeros(dim-2),.30],np.r_[.20,np.ones(dim-1)*.6]]
    if hint is not None:starts.insert(0,hint)
    best=[]
    for y in starts:
        h=minimize(lambda v:dual(B,v),y,method='L-BFGS-B',jac=True,bounds=[(0,None)]*dim,
                   options=dict(maxiter=330,ftol=3e-13,gtol=2e-9,maxls=45))
        best.append((h.fun,h.x))
    val,y=min(best,key=lambda t:t[0])
    return dict(normalized_upper=float(val),upper=float(val*B['R']) if np.isfinite(B['R']) else None,
                y=y.tolist(),rank=[a['Z'].shape[0] for a in B['blocks']],
                frame_discarded_positive_gram_trace=[a['tail']**2 for a in B['blocks']],
                shell_binding_ratio_caps=B['cb'].tolist())
