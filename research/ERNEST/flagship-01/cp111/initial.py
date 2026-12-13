"""Exact constrained spherical starts and one-sided interface audit. No evolution."""
import json
from math import sqrt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigvalsh
from evolve import eos,nbar_log_relative,rt
def example(dc,ds,L,U0,z,edge='linear',tol=2e-11):
 u=lambda r:-U0*r*np.exp(-(r/L)**2)
 def D(r):
    x=np.maximum(0.,1-(np.asarray(r)/L)**2)
    return dc*(x if edge=='linear' else x*x)
 def S(r):
    d=D(r); return (d-3*eos(float(d),ds,z)[0])/rt
 q=solve_ivp(lambda r,q:[-np.exp(-r)*r*S(r),np.sinh(r)*r*S(r)],
             [L,0],[0,0],dense_output=True,rtol=tol,atol=tol/50,max_step=.035)
 C=-q.y[1,-1]
 ph0=q.y[0,-1]
 ph2=(ph0-S(0))/3
 def fg(r):
    if r<.0003:return ph0+.5*ph2*r*r,ph2*r
    if r>L:
        f=C*np.exp(-r)/r
        return f,(-1-1/r)*f
    a,b=q.sol(r); b+=C
    f=(np.exp(-r)*b+np.sinh(r)*a)/r
    g=(-np.exp(-r)*b+np.cosh(r)*a-f)/r
    return f,g
 def mass(r,y):
    f,g=fg(r);V=3/8*np.expm1(-2*f/rt)**2;W=u(r);N=np.exp(f/rt)
    G2=1+W*W-2*y[0]/r
    if G2<=0: raise ValueError("slice has an areal neck; cannot use this gauge")
    DJ=float(D(r));d=DJ/N**4
    # Rest normalization n(D)~D at vanishing density; integrate difference to avoid log cancellation.
    if DJ>0:
        nz=DJ*np.exp(nbar_log_relative(DJ,1e-8*ds,ds,z)-np.log(DJ/(1e-8*ds)))
    else:nz=0
    return np.array([r*r*(d+.5*G2*g*g+V),r*r*nz/(N**3*np.sqrt(G2))])
 ep=1e-6;M=solve_ivp(mass,[ep,6.],[*(mass(ep,[0])[0:2]*ep/3)],rtol=tol,atol=tol/100,
     max_step=.04,dense_output=True)
 assert M.success
 r=np.linspace(.0005,4,1800); v=M.sol(r)[0];G=np.sqrt(1+u(r)**2-2*v/r)
 p=np.array([fg(a) for a in r]);J=G*(1-r*p[:,1]/rt);N=np.exp(p[:,0]/rt)
 yout=u(r)+J;yin=u(r)-J
 # One-sided physical vacuum slope s_J(c_s^2), not a coordinate derivative.
 ml=M.sol(L)[0];gl=np.sqrt(1+u(L)**2-2*ml/L);fl,gfl=fg(L);nl=np.exp(fl/rt)
 slope0= -(nl*gl)*(2*dc/L)*(2/(3*ds)) if edge=='linear' else 0.
 errs=[]
 for h in [1e-4,5e-5,2.5e-5]:
    approx=-nl*gl*eos(float(D(L-h)),ds,z)[1]/h
    errs.append(float(approx-slope0))
 if edge=='linear':assert slope0<0 and abs(errs[-1])<abs(errs[0])
 assert min(yout)>0 and max(yin)<0
 # Central derivative of the scalar field and Euler pressure determine instantaneous central acceleration.
 # pi0=0 by construction; this is not an adiabatically tracked or fully evolved spherical state.
 N0=np.exp(ph0/rt); de=dc/N0**4;pc,cs=eos(dc,ds,z);V0=3/8*np.expm1(-2*ph0/rt)**2
 Vp=(1.5/rt)*np.exp(-4*ph0/rt)*np.expm1(2*ph0/rt)
 pressure_hpp=-2*dc*(1 if edge=='linear' else 2)*cs/((dc+pc)*L*L)
 H=2*(de+V0)/3
 pi_dot=3*ph2-Vp+(dc-3*pc)/(rt*N0**4)
 u_dot=-(H/2+pc/N0**4-V0)+ph2/rt-pressure_hpp
 central=N0*N0*(u_dot-U0*U0-pi_dot/rt)
 collapsed=N0*N0*(-U0*U0-2*de/3+2*V0/3+Vp/rt-2*ph2/rt-pressure_hpp)
 assert abs(central-collapsed)<2e-14
 return dict(eos=z,taper=edge,dc=dc,ds=ds,L=L,U0=U0,phi0=ph0,Hc0=-N0*U0,
    limiting_edge_gradient=slope0,edge_difference_errors=errs,M_ADM_proxy=float(M.y[0,-1]),
    baryon=float(M.y[1,-1]),min_outgoing=float(min(yout)),max_ingoing=float(max(yin)),
    max_initial_compactness=float(max(2*v/r)),
    central_H_derivative=float(central),pressure_derivative_part=float(-N0*N0*pressure_hpp))
def acoustic():
    # Principal symbol in (Pi,Phi,S,b), on constraint surface.
    d=[]
    for c2 in (1e-7,1e-4,.01,.1,.3,.60,2/3):
       cs=np.sqrt(c2);a=2*c2/(rt*(1-c2))
       M=np.array([[0.,1,0,0],[1,0,0,0],[0,0,0,-1],[2*c2/rt,0,-c2,0.]])
       T=np.array([[1.,0,0,0],[0,1,0,0],[a,0,1,0],[0,-a,0,1.]])
       D=T@M@np.linalg.inv(T)
       K=np.diag([1.,1.,c2,1.])
       err=np.max(np.abs(K@D-D.T@K))
       vals=np.sort(np.linalg.eigvals(M));assert err<1e-13 and max(abs(vals-[-1,-cs,cs,1]))<1e-12
       d.append(dict(c2=c2,split=a,sym_error=float(err),speeds=vals.tolist(),condition=float(np.linalg.cond(T.T@K@T))))
    return d
if __name__=='__main__':
 grids=[(D,.05,L,.14,z,shape) for z in ['switch','control'] for D in [.02,.08,.18] for L in [.8,1.5] for shape in ['linear','quadratic']]
 res=[example(*p) for p in grids]
 pair=[example(*p,tol=4e-13) for p in [grids[0],grids[-2]]]
 for j,k in zip(pair,[res[0],res[-2]]):
    assert max(abs(j[h]-k[h]) for h in ['baryon','M_ADM_proxy','central_H_derivative'])<1e-7
 out=dict(rows=res,refined=pair,acoustic=acoustic())
 with open('initial.json','w') as f:json.dump(out,f,indent=2)
 for j in [res[0],res[-2]]:print(j)
 print(len(res),'constraint slices',len([j for j in res if j['limiting_edge_gradient']<0]),'physical-vacuum slopes')
