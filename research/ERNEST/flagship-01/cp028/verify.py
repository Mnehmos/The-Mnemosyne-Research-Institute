"""CP028 reproducibility: python verify.py with NumPy, SciPy and SymPy."""
import csv
from math import sqrt, cos, sin, pi, log
from pathlib import Path
import numpy as np
import scipy
import sympy as S
from scipy.integrate import solve_ivp

H,K,R,V,mu,g=S.symbols('H K R V mu gamma')
D=R/6-2*H**2-K
Q=H**2+K
eq={H:D,K:-2*H*K,R:V,V:(mu-R)/(6*g)-3*H*V,mu:-3*H*mu}
def d(f):
    return sum(S.diff(f,k)*v for k,v in eq.items())
delta=(R-mu)/mu
C=3*(1+2*g*R)*Q-mu-g*R**2/2+6*g*H*V
assert S.simplify(d(d(delta))-3*H*d(delta)+(1/(6*g)-3*D)*delta-3*D)==0
assert S.simplify(d(C)+4*H*C)==0
bmin=1-.018*1.575-.135*.575
assert .405<log(1.5) and .018<.135**2 and 1.575/(2*bmin)-1<-.11
print(f'SymPy {S.__version__}, SciPy {scipy.__version__}; normalized trace, constraint propagation and analytic bootstrap constants verified.')

def run(g,H0,e0,theta,tol,raw):
    L=sqrt(6*g)
    delta0,v0=e0*cos(theta),e0*sin(theta)
    Q0=1+H0**2
    b=1+g*(18*H0**2-6*Q0)*(1+delta0)-L*H0*v0
    mu0=6*Q0/(b+sqrt(b*b+6*g*Q0*(1+delta0)**2))
    R0=mu0*(1+delta0)
    Z0=mu0*(v0-3*L*H0*(1+delta0))
    def rhs(u,y):
        a,H,z,v=y
        K=a**-2
        mu=mu0*a**-3
        R=z if raw else mu*(1+z)
        D=R/6-2*H**2-K
        if raw:
            return [L*a*H,L*D,v,mu-R-3*L*H*v]
        return [L*a*H,L*D,v,3*L*H*v-z+3*L**2*D*(1+z)]
    def stop(u,y): return .003-g*(y[1]**2+y[0]**-2)
    stop.terminal=True
    stop.direction=-1
    y0=[1,H0,R0,Z0] if raw else [1,H0,delta0,v0]
    sol=solve_ivp(rhs,[0,5/L],y0,rtol=tol,atol=tol/40,max_step=.6,method='DOP853',events=stop,dense_output=True)
    assert sol.success and len(sol.t_events[0])==1
    ustop=sol.t[-1]
    a,H,z,v=sol.sol(np.unique(np.r_[np.linspace(0,ustop,3001),sol.t]))
    K=a**-2
    Q=H*H+K
    mu=mu0*a**-3
    if raw:
        R=z
        Z=v
        z=(R-mu)/mu
        v=Z/mu+3*L*H*(1+z)
    else:
        R=mu*(1+z)
        Z=mu*(v-3*L*H*(1+z))
    D=R/6-2*H*H-K
    E=np.hypot(z,v)
    bound=(1+e0)*np.exp(3*L*(H0-H))-1
    constraint=3*(1+2*g*R)*Q-mu-g*R*R/2+L*H*Z
    assert max(D/Q)<-.11 and max(H)<0 and np.max(E-bound)<1e-10
    assert (1+H0**2)*.7**2<1
    return [ustop*L,float(a[-1]),max(E),max(D/Q),max(abs(constraint)/(3*Q)),E[-1]]

dpath=Path(__file__).with_name('sweep.csv')
with dpath.open('w',newline='') as out:
    w=csv.writer(out)
    w.writerow('gamma H0 seed phase method rtol t_end a_end max_relative_amplitude max_D_over_Q max_rel_constraint final_amp'.split())
    rows=[]
    for g in [1e-3,1e-4,1e-5,1e-6]:
        for H0 in [-.08,-.7]:
            for e0,p in [(0,0),*((.05,p) for p in [0,pi/2,pi,3*pi/2])]:
                best=run(g,H0,e0,p,1e-11,False)
                other=run(g,H0,e0,p,1e-9,True)
                for method,tol,v in [('relative',1e-11,best),('raw',1e-9,other)]:
                    w.writerow([g,H0,e0,p,method,tol,*v])
                assert max(abs(best[i]-other[i]) for i in (0,1,2,5))<2e-6
                rows.append((g,H0,e0,p,*best))
    print(f'{len(rows)} exact-theory trajectories, two formulations/tolerances each.')
    print('Worst (closest to zero) D/Q:', max(r[7] for r in rows))
    print('Maximum e for tracking-only:',max(r[6] for r in rows if r[2]==0))
    print('Maximum e with seeds:',max(r[6] for r in rows if r[2]>0))
    print('Max relative constraint residual in relative runs:',max(r[8] for r in rows))
