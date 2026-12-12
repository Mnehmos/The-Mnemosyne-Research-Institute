"""CP073 joint inward/outward shell dual, signed free density and real q."""
import json
import numpy as np
from scipy.special import roots_legendre
from scipy.linalg import eigh
from inherited import gauss,kernels,rows,axcap,optimize,g,pi

def problem(R,L,u,eps,out,inside,n,nx,pure=False):
    p,w=gauss(n,L);E,a,b=kernels(p,w)
    s0=u/(2*(1-eps)) # U/R
    qx,qw=roots_legendre(nx)
    x=[];wx=[];shelves=[]
    for sg,hs in ((1,out),(-1,inside)):
        mk=[]
        for lo,hi in zip(np.r_[0.,np.asarray(hs[:-1])/L],np.asarray(hs)/L):
            ns=max(1,int(np.ceil((hi-lo)*L/8-1e-10)))
            pts=np.linspace(lo,hi,ns+1)
            for ll,hh in zip(pts[:-1],pts[1:]):
                x.extend(sg*((hh+ll)/2+(hh-ll)/2*qx))
                wx.extend((hh-ll)/2*qw)
                mk.extend(range(len(x)-nx,len(x)))
            shelves.append(np.array(mk).copy())
    x=np.r_[0.,x];wx=np.r_[1.,wx]
    blocks=[]
    for par in (0,1):
        # Assemble frame row weights in chunks.
        W=np.empty((4*len(x),n));m=2*len(x)
        for j in range(0,len(x),20):
            zz=x[j:j+20];ww=wx[j:j+20]
            K=(rows(zz,p,a,b,R,par)*np.sqrt(ww[:,None,None])).reshape((2*len(zz),n))
            W[2*j:2*(j+len(zz))]=K;W[m+2*j:m+2*(j+len(zz))]=K*E
        G=W@W.T; del W
        ev,evc=eigh(G);keep=ev>5e-14
        Y=evc[:,keep]*np.sqrt(ev[keep]);X,Yp=Y[:m],Y[m:]
        def sym(A,B):AB=A.T@B;return AB+AB.T
        sg=1-2*par
        Z=8*pi*s0*X[:2].T@np.array([[sg,1/R],[1/R,-sg]])@X[:2]
        D=8*pi*s0*sym(X[:2],Yp[:2])
        Sh=[]
        for mm in shelves:
            idx=np.ravel(np.column_stack((2+2*mm,3+2*mm)))
            Sh.append(4*pi*sym(X[idx],Yp[idx]))
        blocks.append(dict(Z=Z,D=D,Sh=np.array(Sh),tail=float(np.sqrt(np.sum(np.maximum(ev[~keep],0))))))
    og,wg=roots_legendre(24)
    cb=[]
    for h in list(out)+[-h for h in inside]:
        if pure:
            cb.append(0.);continue
        lo,hi=sorted((R,R+h/L))
        rr=(hi+lo)/2+(hi-lo)/2*og
        C=np.array([axcap(p,w,r) for r in rr])
        cb.append(min(eps,4*pi*g*s0*R*(hi-lo)/2*np.dot(wg,C*C/rr**2)))
    fterm=0 if pure else 8*pi*g*(s0*axcap(p,w,R))**2
    rhs=np.r_[(1+fterm)/R,np.array(out)/(L*2*s0*R),np.full(len(inside),1/(2*s0))]
    return dict(blocks=blocks,RHS=rhs,cb=np.array(cb),R=R,n=n,nx=nx,pure=pure,
                inward_mass_fraction_cap=1/(2*s0))

if __name__=='__main__':
 out=(1,2,4,8,12,16,24,32,48,64,96,136,160)
 tests=[
   (1800.,(1,2,4,8),(32,64), True,10),(1800.,(1,2,4,8),(32,64), True,14),
   (5200.,out,(32,64,128), True,10),(5200.,out,(32,64,128), True,14),
   (5200.,out,(32,64,128), False,10),(5200.,out,(32,64,128), False,14),
   (9600.,out,(32,64,128), False,10),(9600.,out,(32,64,128), False,14)
 ]
 for R,out,inside,pure,nx in tests:
    n=int(R*(2.14 if nx==10 else 2.40))+80
    val=optimize(problem(R,4.,2.,0 if pure else .1,out,inside,n,nx,pure))
    print(json.dumps(dict(R=R,L=4.,u=2.,epsilon=0 if pure else .1,n=n,nx=nx,out=out,inside=inside,pure=pure,**val)),flush=True)
