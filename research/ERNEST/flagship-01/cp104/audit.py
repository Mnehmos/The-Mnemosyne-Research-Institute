import json
import numpy as np
from scipy.integrate import solve_ivp

rt=np.sqrt(3); S=rt/2
def hfun(chi,m):
    x=np.asarray(chi); X=np.maximum(x,1e-8)
    if m>1+1e-9:
        v=np.sqrt(m*m-1)
        H=np.sinh(v*X)/(v*np.sin(X)); J=H*(v/np.tanh(v*X)-1/np.tan(X))
    elif m<1-1e-9:
        v=np.sqrt(1-m*m)
        H=np.sin(v*X)/(v*np.sin(X)); J=H*(v/np.tan(v*X)-1/np.tan(X))
    else:
        H=X/np.sin(X); J=H*(1/X-1/np.tan(X))
    H=np.where(x<1e-5,1+m*m*x*x/6,H)
    J=np.where(x<1e-5,m*m*x/3,J)
    return H,J

def outer(m,eps,T=22,tol=2e-11):
    b=np.pi/2-eps; r_b=np.sin(b); mass=r_b**3
    q_b=np.arctanh(np.cos(b))
    q_f=np.arccosh(np.sqrt((r_b+T/m)/mass))
    def ff(q,Y):
        rr=mass*np.cosh(q)**2
        return [2*rr*(Y[0]**2-m*m-mass/(2*rr**3))]
    sol=solve_ivp(ff,[q_f,q_b],[m],rtol=tol,atol=tol/25,method="DOP853",max_step=.04)
    assert sol.success
    z=sol.y[0,-1]+np.cos(b)/r_b
    low=m+np.cos(b)/r_b; high=np.sqrt(m*m+.5)+np.cos(b)/r_b
    assert low-1e-8<=z<=high+1e-8
    return z,q_b,q_f

def run(m,eps,Q=22,tol=2e-11):
    B=np.pi/2-eps
    hb,hbp=hfun(B,m);z,qa,qf=outer(m,eps,Q,tol)
    C=-z*S/(m*m*(hbp+z*hb)); phi_b=S/m**2+C*hb
    assert phi_b>0 and abs(C*hbp+z*phi_b)<1e-10
    G=-np.sin(B)*C*hbp/rt
    def flow(eta,w):
        a=(1+np.cos(eta))/2; k=-np.tan(eta/2)
        U,Up,V,Vp=w
        return [Up,-2*k*Up-a*a*m*m*U+S/a,Vp,-2*k*Vp+m*m*(1-a*a)*V]
    F=solve_ivp(flow,[0,2*eps],[S/m**2,0,1,0],max_step=max(eps/25,1e-6),rtol=tol,atol=tol/50,
                    dense_output=True,method='DOP853')
    assert F.success
    eta=np.linspace(0,2*eps,601)[:,None]
    xi=np.linspace(0,1,401)[None,:]; chi=(B-eta)*xi
    H,J=hfun(chi,m); U,Up,V,Vp=F.sol(eta[:,0])
    Ph=U[:,None]+C*V[:,None]*H
    Pe=Up[:,None]+C*Vp[:,None]*H
    Pc=C*V[:,None]*J
    k=-np.tan(eta/2)
    Ig=k*np.sin(chi)-np.cos(chi); Og=k*np.sin(chi)+np.cos(chi)
    Di=-np.sin(chi)*(Pe-Pc)/rt; Do=-np.sin(chi)*(Pe+Pc)/rt
    flex=Ig+Di
    out=(Og+Do)
    # Frozen background screen at initial boundary and in the surviving causal cap.
    return dict(m=m,eps=eps,compactness=np.sin(B)**2,impedance=z,
                initial_gradient_norm=float(-C*hbp),initial_boundary_extra_convergence=float(G),
                initial_inward=float(flex[0,-1]),min_time_derivative=float(np.min(Pe)),
                max_time_derivative=float(np.max(Pe)),max_scalar_help_inward=float(np.max(Di)),
                max_sampled_inward=float(np.max(flex)),min_sampled_outgoing=float(np.min(out)),
                max_scalar=float(np.max(abs(Ph))),causal_theta_end=float(B-2*eps),
                independent_matching_residual=float(abs(C*hbp+z*phi_b)))
if __name__=='__main__':
    rows=[run(m,e) for m in (.5,1.,2.,5.,12.) for e in (.16,.06,.02,.006,.001)]
    limits=[run(m,0.000001,36,6e-13) for m in (.5,1.,2.,5.,12.)]
    tight=[run(m,e,42,6e-13) for m,e in [(.5,.006),(2.,.02),(12.,.02)]]
    assert all(x['max_sampled_inward']<0 for x in rows)
    print(json.dumps(dict(main=rows,near_limit=limits,refined=tight),indent=2))
