import json,sys
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_ivp
from scipy.special import expit
from scipy.optimize import brentq
import sympy as s

R=50.; G=.01; q=1/(8*np.pi*G*R*R)
if len(sys.argv)>1:
    p=np.load(sys.argv[1]); r=p["radius"];t=p["stress"][:,:3]
    np.savez_compressed('slice_input.npz',radius=r,stress=t)
else:
    p=np.load('slice_input.npz');r=p["radius"];t=p["stress"]
report=[]
def audit(step,solver):
    rr=r[::step]; ro,pr,j=[CubicSpline(rr,v) for v in t[::step].T]
    reserve=q-ro(R)-j(R)
    def core(x):
        return np.exp(1-1/(1-(x/42)**2)) if x<42 else 0.
    def edge(x):
        u=(x-35)/5
        sw=0 if u<=0 else 1 if u>=1 else expit(1/(1-u)-1/u)
        return sw*reserve*np.exp(-((x-R)/.25)**2)
    eps=.005
    def integ(a,start,end,mu):
        def rhs(x,d):
            U=np.sqrt(max(0,d[0]/x))
            return [8*np.pi*G*x*x*(ro(x)+edge(x)+a*q*core(x)+U*j(x))]
        return solve_ivp(rhs,(start,end),[mu],dense_output=True,method=solver,rtol=5e-11,atol=2e-12,max_step=.13)
    def init(a):
        return 8*np.pi*G*(ro(0)+a*q)*eps**3/3
    amp=brentq(lambda a:integ(a,eps,R,init(a)).y[0,-1]-R,3,7,xtol=2e-12)
    c1=integ(amp,eps,R,init(amp));c2=integ(amp,R,180,R)
    dust=lambda x:edge(x)+amp*q*core(x)
    def C(x):
        return float((c1 if x<=R else c2).sol(x)[0]/x)
    def shear(x):
        U=np.sqrt(C(x))
        return 1.5*U/x-4*np.pi*G*x*(ro(x)+dust(x))/U
    def geom(x):
        f=ro(x);p=pr(x); y=-(p+j(x))
        pt=(f-p)/2
        W=x*x*(C(x)/x**2-(8*np.pi*G/3)*(f+dust(x)-p+pt))
        return dict(r=x,C=C(x),X_over_q=float((f+j(x))/q),Y_over_q=float(y/q),
                    rho_over_q=float((f+dust(x))/q),pr_over_q=float(p/q),pt_over_q=float(pt/q),
                    j_over_q=float(j(x)/q),dimensionless_W=float(W))
    val=geom(R);a=val['X_over_q'];b=val['Y_over_q']
    independent=(1-b)/2+(1-a)/6
    assert abs(independent-val['dimensionless_W'])<5e-12
    setups=[]
    for rf in [85.,120.,180.]:
        for vf in [-.6,0,.6]:
            # v=tanh(theta/2); evolve v/r to remove the regular-centre coordinate degeneracy.
            def rhs(x,wq):
                v=x*wq[0]; ch=(1+v*v)/(1-v*v); sh=2*v/(1-v*v)
                Om=np.exp(wq[1])
                return [-shear(x)*(1-v*v)/(2*x),(1-ch)/x,sh/Om]
            res=solve_ivp(rhs,(rf,eps),[vf/rf,0,0],rtol=3e-10,atol=2e-11,max_step=.17,
                          method=solver,dense_output=True)
            assert res.success
            rs=np.linspace(eps,rf,2001);w,o,T=res.sol(rs)
            v=rs*w; assert max(abs(v))<1
            def direct(x):
                h=.002; rs=x+np.arange(-2,3)*h
                w,o,t0=res.sol(rs)
                A=np.vstack([rs*np.exp(-o),t0,2*np.arctanh(rs*w)])
                ds,dt,dtheta=(A[:,0]-8*A[:,1]+8*A[:,3]-A[:,4])/(12*h)
                g=np.exp(2*o[2])*(ds*ds-dt*dt)
                D=-dtheta+np.sinh(A[2,2])/x
                return float(g),float(D-shear(x))
            tests=[direct(z) for z in (10,25,49.99,50.01,65,80)]
            maxerr=max(abs(x[0]-1) for x in tests)
            maxs=max(abs(x[1]) for x in tests)
            assert maxerr<3e-6 and maxs<3e-6
            setups.append(dict(outer_radius=rf,outer_v=vf,max_abs_v=float(max(abs(v))),Omega_R=float(np.exp(res.sol(R)[1])),
                   min_Omega=float(np.exp(o).min()),max_Omega=float(np.exp(o).max()),centre_w=float(w[0]),
                   target_v=float(R*res.sol(R)[0]),g_rr_error=maxerr,shear_error=maxs))
    kappa=3*val['dimensionless_W']
    val.update(reserve_ratio=float(reserve/q),needed_reference_pt_minus_Z_over_q=kappa,
               minimum_max_component_norm_over_q=abs(kappa)/3,core_amp=amp)
    return dict(step=step,solver=solver,target=val,samples=[geom(z) for z in [10,25,49,50,51,60,80,120,180]],embeddings=setups)

# Analytical controls in symbols for curvature decomposition and angular Einstein source.
m0,x,pt,pr0,rho,curv=s.symbols('m r pt pr rho kappa',nonzero=True)
Tr=-rho+pr0+2*pt
Rc=curv*(pt-Tr/2)
S=-curv*Tr
W=2*m0/x**3-Rc+S/6
assert s.simplify(W-(2*m0/x**3-curv*(rho-pr0+pt)/3))==0
assert s.simplify(W.subs({m0:curv*rho*x**3/6,pt:pr0}))==0
assert s.simplify(W.subs({rho:0,pr0:0,pt:0})-2*m0/x**3)==0
for step,solver in [(2,"RK45"),(1,"DOP853")]:
    report.append(audit(step,solver))
    print(json.dumps(report[-1]['target']),flush=True)
Path('result.json').write_text(json.dumps(report,indent=2)+'\n')
