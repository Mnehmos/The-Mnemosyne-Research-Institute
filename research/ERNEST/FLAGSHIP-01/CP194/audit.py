"""Independent radial angle and continuum matrix checks (not certificates)."""
from math import sqrt
from itertools import product
from concurrent.futures import ProcessPoolExecutor
import json,numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
from star import star
from continuum import evals,mat
def angles(task):
    pc,r,k=task
    mt,_,a0=star(pc);al=mt(r)[0]; e0=a0/al
    mu=np.hypot(1,k/r); eta=.65/abs(k)
    E=np.linspace(e0,.75*mu,41)
    dr=1.e-5
    def run(E,tol):
        w=al*E
        if k>0: h=np.pi/2-(w+a0)*dr/(a0*(2*k+1))
        else: h=(a0-w)*dr/(a0*(2*abs(k)+1))
        def rhs(x,Y):
            al2,rt,_=mt(x);var=al2*k/x
            return (-w+al2*np.cos(2*Y)+var*np.sin(2*Y))/(al2*rt)
        sol=solve_ivp(rhs,(dr,r),h,method='DOP853',rtol=tol,atol=.1*tol,max_step=.08)
        assert sol.success
        return sol.y[:,-1]
    theta=run(E,5e-12)
    num=(run(E+1.e-4,2e-12)-run(E-1.e-4,2e-12))/(2.e-4)
    n=2*E-np.cos(2*theta)-(k/r)*np.sin(2*theta)
    sn=np.sin(2*theta-np.arctan2(k/r,1.))
    assert np.min(n-(E-eta))>=-1.e-8
    assert np.max(np.abs(num))<1/mu and np.min(sn)>.5
    return dict(pc=pc,r=r,signed_k=k,min_N_over_e=float(min(n/E)),
                max_e_slope_times_mu=float(max(abs(num))*mu),min_angle_sine=float(min(sn)))
def kernel(task):
    pc,r,k,m=task
    out=[]; hold={}
    for n,ol,rtol in [(64,12.,2e-9),(96,22.,2e-10)]:
        om,w,g,h,al,_=evals(pc,r,k,m,n,ol,rtol)
        E=om/al
        lo=max(1.10,.79*k*al/r); hi=max(4.2,1.31*k*al/r+.6)
        u=(2*om-hi-lo)/(hi-lo)
        P=np.polynomial.legendre.legvander(u,24)*(1-u*u)[:,None]
        design=P*np.sqrt(w)[:,None]
        Q,qr=np.linalg.qr(design)
        H=(Q.T*om)@Q
        for s in (.1,.5,1.,2.,4.):
            fac=np.exp(-.5*s*s*(E[:,None]-E[None,:])**2)*np.sqrt(np.outer(w,w))/(4*np.pi*r*r*al)
            S,_,_=mat(E,g,h,k/r,m,fac)
            vals,vec=eigh(Q.T@S@Q,H,subset_by_index=[0,0])
            lam=vals[0]
            if n==64:
                c=np.linalg.solve(qr,vec[:,0]); hold[s]=c/np.linalg.norm(c)
            raw=design@hold[s]
            ev=float((raw@S@raw)/np.sum(om*raw*raw))
            out.append(dict(coarse_packet_replay_ratio=ev,sigma=s,n=n,even_lambda_per_H=float(lam),
                            min_diagonal_ratio=float(min(np.diag(S)/np.maximum(np.finfo(float).tiny,(g*g+h*h)*w/(4*np.pi*r*r*al)*E)))))
    return dict(pc=pc,r=r,k=k,mass_sign_basis=m,checks=out)
if __name__=='__main__':
    j=[(p,r,k) for p,r in product([.14,.32],[4,12]) for k in [r,-r,2*r,-2*r,4*r,-4*r]]
    ks=[(.32,4.,4,1),(.32,4.,8,1),(.32,4.,12,-1),(.14,12.,24,1)]
    with ProcessPoolExecutor(max_workers=5) as e:
        a=list(e.map(angles,j));b=list(e.map(kernel,ks))
    print(json.dumps(dict(angle_tests=a,continuum=b),indent=2))
