import numpy as np
from scipy.special import roots_legendre
from scipy.integrate import cumulative_simpson
from scipy.optimize import minimize_scalar
from probe import frame,B,D
def control(r,L):
    x,w=roots_legendre(220)
    A=frame(r,2*(1+x),2*w)
    _,R=np.linalg.qr(A.T)
    a=minimize_scalar(lambda t:t+L*r*max(0,np.linalg.eigvalsh(R@(B(r)-t*D)@R.T)[-1]),
                      method='bounded',bounds=(0,1),options={'xatol':1e-12})
    _,U=np.linalg.eigh(R@(B(r)-a.x*D)@R.T)
    v=np.linalg.solve(R,U[:,-1])*np.sqrt(L*r)
    x,w=roots_legendre(620);p=2*(1+x);w*=2
    g=frame(r,p,w); y=v@g
    val=g@y; d=val@D@val
    # Enforce d<=1 to avoid treating a tiny optimization residual as feasibility.
    y*=min(1,1/np.sqrt(max(1,d)))*(.99999999)
    val=g@y
    radii=np.linspace(0,25,2501)
    ds=np.array([(A@y)@D@(A@y) for s in radii for A in [frame(s,p,w)]])
    q=cumulative_simpson(ds,x=radii,initial=0)
    q[1:]/=radii[1:]
    print(dict(r=r,L=L,dual=a.fun,relaxed_d=val@D@val,relaxed_norm=y@y,
               relaxed_z=val@B(r)@val,min_density=ds.min(),
               q_at_r=q[np.argmin(abs(radii-r))],max_sampled_q=q.max(),max_q_radius=radii[q.argmax()]))
if __name__=='__main__':
    for r,L in [(5.3,1),(6,1),(7.5,.75),(8,.75),(9,.75)]:
        control(r,L)
