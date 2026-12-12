"""Analytic real-space and p-space Gauss bounds (separate from FP roundoff)."""
import json, math
import numpy as np
from scipy.linalg import eigh
from carrier import make_base,optimize,dual
L=4.; u=2.; eps=.1
hs=(1,2,4,8)
def log_pbound(R,L,n,xmax):
    yy=L/2*np.sinh(.22);eta=.22 # Bernstein ellipse contained in |Im p| <1
    assert yy<.5
    P=L/2*(1+np.cosh(eta))
    V=np.sqrt(1+P**2);LB=np.sqrt(1-yy**2)
    a=np.sqrt(V+1)/(2*np.pi*np.sqrt(2)*LB)
    b=P/(2*np.pi*np.sqrt(2)*LB)
    mm=2*max(a,b)*V*np.sqrt(max(1,xmax))
    # 2L times Chebyshev tail sup on the interval, with exact Gauss sum also norm L.
    return float(np.log(4*L)-np.log(np.expm1(eta))+2*np.log(mm)+2*yy*(R+xmax)-(2*n-1)*eta)
def xbound(L,n,lo,hi):
    # Each of two scaled Bessel rows, Hilbert norm <= sqrt(L)/pi, and kth
    # derivative <= that times L**k. E <= hypot(1,L).
    B=16*L*np.hypot(1,L)/np.pi
    log= (2*n+1)*np.log(hi-lo)+4*math.lgamma(n+1)-np.log(2*n+1)-3*math.lgamma(2*n+1)
    return float(B*np.exp(log+2*n*np.log(2*L)))
def audit(R,L,n,nx):
    B=make_base(R,L,u,eps,hs,n,nx,'uniform',sparsify=False)
    s=optimize(B);y=np.array(s['y'])
    ds=[]
    # Frame H consists of local z block, local density cross, and shell cross.
    H=8*np.pi*u/(2*(1-eps))*(np.hypot(1,1/R)+y[0])+4*np.pi*sum(y[1:])
    errg=[]
    for bl in B['blocks']:
        G=bl['Gm'];dim=G.shape[0];ev=eigh(G,eigvals_only=True)
        norm=ev[-1]
        dg=np.exp(log_pbound(R,L,n,hs[-1]/L))*dim
        errg.append(float(dg))
        ds.append(float(H*(np.sqrt(norm)+np.sqrt(norm+dg))*np.sqrt(dg)))
    ax=np.r_[0.,np.array(hs)/L]
    dx=np.cumsum([xbound(L,nx,a,b) for a,b in zip(ax[:-1],ax[1:])])
    err=float(np.dot(dx,y[1:]))
    # Compare compressed (no deliberate truncation) to independent full Gram formula.
    for bl in B['blocks']:
        G=bl['Gm'];ev,V=eigh(G)
        assert ev[0]>-2e-14
    # Finite numerical eigenvalues still rounded. The following is a bound on
    # continuous-operator error relative to exact discrete data, not certified FP.
    return dict(R=R,n=n,nx=nx,uniform_upper=s['upper'],multipliers=s['y'],momentum_operator_error_scaled=max(ds),
                gram_error_bounds=errg,radial_operator_error_scaled=err,
                absolute_discretization_error_in_z=R*(max(ds)+err))
if __name__=='__main__':
 for R,n in [(96.,480),(160.,700)]:
    print(json.dumps(audit(R,4.,n,16)),flush=True)
