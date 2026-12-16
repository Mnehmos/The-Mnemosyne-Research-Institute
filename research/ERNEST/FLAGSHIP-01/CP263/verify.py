"""CP263 replay; scipy numerical audit of the analytic LTB result."""
from math import sin, cos, acos, sqrt, tan, pi
import csv
import numpy as np
from scipy.special import expit
from scipy.integrate import quad,solve_ivp
from scipy.optimize import brentq,minimize_scalar

def f(z):
    if z<=0: return 1.
    if z>=1: return 0.
    return float(expit(1/z-1/(1-z)))

zmax=brentq(lambda z:f(z)-1/3,.4,.8,xtol=1e-15)
Kmax=3*quad(f,0,zmax,epsabs=1e-13)[0]-zmax
assert abs(quad(f,0,1)[0]-.5)<1e-13
rows=[]
for b,c,d,wc in [(1,1,2,.2),(1,1,2,.3),(2,1,3,.5),(1,.2,1.4,.35)]:
 expected=2*sqrt(b*b-wc*Kmax)-c
 for e in [.16,.08,.04,.02,.01,.005]:
    eta0=c*e
    a0=cos(eta0/2)**2
    h=tan(eta0/2)/a0
    xc=a0*cos(b*e)
    w=wc*e**2
    x0=a0*cos(d*e)
    assert x0<xc
    mu0=1/(2*a0**3)
    Cc=2*mu0*xc**2
    assert Cc*(1+w/xc)**2<1 # analytic whole-slice sufficient condition
    def fields(z):
      x=xc+w*z
      integ=quad(lambda q:(xc+w*q)**2*f(q),0,min(z,1),epsabs=3e-13)[0]
      M=mu0*(xc**3+3*w*integ)
      return x,M,2*M/x,sqrt(M/(mu0*x**3))
    def clock(z):
      x,M,C,s=fields(z)
      eh=2*acos(sqrt(a0*C))
      return (eh+sin(eh)-eta0-sin(eta0))/(2*s)
    # The continuum bracket and leading minimum are analytical. The following
    # optimization is only a numerical check, and is scanned independently.
    u=minimize_scalar(clock,bounds=(0,1),method='bounded',options=dict(xatol=1e-12))
    zz=np.linspace(0,1,401)
    scan=np.array([clock(z) for z in zz])
    assert float(scan.min())-2e-12 <= u.fun+1e-5*e
    core=clock(0.)
    assert 0<u.fun<core and clock(1.)>u.fun
    assert abs(core-((2*b*e+sin(2*b*e))-(eta0+sin(eta0)))/2)<1e-12
    maxerr=0.
    for z in [0,.25,float(u.x),.75,1.,1.5]:
      x,M,C,s=fields(z)
      t=clock(z)
      A=solve_ivp(lambda t,y:[y[1],-M/y[0]**2],[0,t],[x,-h*s*x],rtol=2e-12,atol=2e-14)
      B=solve_ivp(lambda t,y:[y[1],-M/y[0]**2],[0,t],[x,-h*s*x],rtol=5e-14,atol=5e-16)
      assert A.success and B.success
      maxerr=max(maxerr,abs(B.y[0,-1]-2*M))
      assert abs(A.y[0,-1]-2*M)<2e-12
      assert abs(B.y[0,-1]-2*M)<4e-13
    # Affine focusing ledger on the inward ray, well within the unchanged core.
    end=max(eta0+.2,2*b*e+.10)
    r=lambda y:cos(y/2)**2*sin(pi/2-d*e-(y-eta0))
    V=lambda y:a0/cos(y/2)**2*(-tan(y/2)*sin(pi/2-d*e-(y-eta0))-cos(pi/2-d*e-(y-eta0)))
    aff=lambda y:cos(y/2)**4/a0
    rho=lambda y:3/(8*pi*cos(y/2)**6)
    assert end < eta0+pi/2-d*e and V(end)<V(eta0)<0
    ledger=abs(V(end)-V(eta0)+quad(lambda y:4*pi*r(y)*rho(y)*a0,eta0,end)[0])
    assert ledger<8e-16
    I=quad(lambda y:r(y)*aff(y),eta0,brentq(lambda y:(y+sin(y)-eta0-sin(eta0))/2-u.fun,eta0,2*b*e))[0]
    need=-V(eta0)/(4*pi*I)/(3/(8*pi))
    need_lim=2*(d+c/2)/(3*expected)
    rows.append((b,c,d,wc,e,u.x,u.fun/e,expected,core/e,need,need_lim,maxerr,ledger))
    if e<=.01:
      assert abs(u.fun/e-expected)<.003 and abs(need/need_lim-1)<.004
with open('results.csv','w',newline='') as o:
 w=csv.writer(o,lineterminator='\n')
 w.writerow('b c d width eps zstar tstar_over_eps first_coefficient core_t_over_eps stress_ratio stress_limit max_radial_ode_error affine_ledger_error'.split())
 w.writerows(rows)
print(f'zstar limit {zmax:.12f}; Kmax {Kmax:.12f}; verified {len(rows)} tapers, {12*len(rows)} independent shell integrations.')
