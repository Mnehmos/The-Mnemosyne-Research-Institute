"""CP026. Reproduce: python verify.py (Python 3, sympy, scipy)."""
import csv
from math import sqrt
from pathlib import Path
import scipy
import sympy as S
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

p=Path(__file__).resolve().parent
H,K,D,b=S.symbols('H K D b',real=True)
Q=H**2+K
rho=6*b*Q**2
trace=-24*b*Q*(H**2+D)
press=(trace+rho)/3
assert S.simplify((S.diff(rho,H)*D-2*H*K*S.diff(rho,K))+4*H*rho+H*trace)==0
assert S.simplify(rho+press+8*b*Q*(D-K))==0
y,x,w=S.symbols('y x w',real=True)
crit=-1+S.Rational(2,3)*(1-2*y)/(1-y)
assert S.simplify(crit+(1+y)/(3*(1-y)))==0
assert S.simplify(2-3*(1-y)/(1-2*y)+(1+y)/(1-2*y))==0
assert S.simplify(-1+2*(1-y)/(1-2*y)-1/(1-2*y))==0

def experiment(y0,s):
    f=(4*y0*(1-y0))**(1/3)
    threshold=sqrt(2*y0)/f
    has_trap=s>threshold
    r=(1-y0)*s*s
    xf_cross=(r+sqrt(r*r+4*y0/s**2))/2
    def q(x):
        m=(1-y0)/x**3
        return 2*m/(1+sqrt(max(0,1-4*y0*m)))
    def eq(t,z):
        x,h=z
        q_num=h*h+x**-2
        return x*h,x**-2-1.5*(1-y0)*x**-3/(1-2*y0*q_num)
    def stop(t,z):
        xx,hh=z
        # Terminate before the pole on branches where the surface is not trapped.
        return 1-(hh*hh+xx**-2)*xx**2*s*s if has_trap else 0.499-y0*(hh*hh+xx**-2)
    stop.terminal=True
    stop.direction=-1
    if has_trap:
        root=brentq(lambda z:q(z)*z*z*s*s-1, f,1,xtol=1e-15)
        assert abs(root-xf_cross)<3e-14
        x_stop=root
    else:
        x_stop=((1-y0)*y0/(.499*(1-.499)))**(1/3)
        assert q(f)*f*f*s*s<1+1e-12
    res=[]
    for tol in (1e-7,1e-9,1e-11):
        sol=solve_ivp(eq,(0,2),(1,0),events=stop,rtol=tol,atol=tol/10,method='DOP853',max_step=.05)
        assert len(sol.t_events[0])==1,sol.message
        xx,hh=sol.y_events[0][0]
        assert hh<0
        qq=hh*hh+xx**-2
        xxn,hh_n=sol.y
        qn=hh_n**2+xxn**-2
        residual=max(abs((qn-y0*qn**2)*xxn**3/(1-y0)-1))
        dc=1.5*(1-y0)*xxn**-3/(1-2*y0*qn)
        assert min(dc)>0
        assert max(abs((hh_n*xxn*s-sqrt(1-s*s))/xxn)-(sqrt(1-s*s)/xxn+abs(hh_n*s)))<1e-10
        res.append([tol,sol.t_events[0][0],xx,abs(xx-x_stop),residual,y0*qq])
    assert res[-1][3]<2e-9 and res[-1][4]<3e-9
    return f,threshold,has_trap,x_stop,res

cases=((1e-10,.3),(1e-7,.3),(1e-5,.3),(1e-3,.3),(1e-2,.3),(1e-2,.7))
print(f'sympy={S.__version__} scipy={scipy.__version__}; symbolic Ward, null stress, threshold and pressure tests passed.')
with (p/'events.csv').open('w',newline='') as f:
    out=csv.writer(f)
    out.writerow('y0 sin_chi x_fold min_s_fold trap x_exact rtol t_event x_event absolute_x_error max_constraint_error y_event'.split())
    for y0,s in cases:
        xf,threshold,trap,x,res=experiment(y0,s)
        for row in res:
            out.writerow([y0,s,xf,threshold,trap,x,*row])
        print(f'y0={y0:g} s={s:g} min_s={threshold:.9g} trap={trap} x={x:.11g} y_stop={res[-1][-1]:.9g} error={res[-1][3]:g} residual={res[-1][4]:g}')
    assert abs(experiment(1e-10,.3)[3]-.09)<2e-8
