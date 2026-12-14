"""CP185 consistency checks. Numerical calculations do not prove the theorem."""
import json, math, cmath
import numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.special import spherical_jn as jn,spherical_yn as yn
from pathlib import Path
J=np.array([[0.,1.],[-1.,0.]])
Z=np.diag([1.,-1.])
X=np.array([[0.,1.],[1.,0.]])

def tov(pc):
 def fun(s,y):
  p,h=y
  return [-s*(1+2*p)*(h+p)/(1-2*s*s*h),(1+p-3*h)/s]
 def surface(s,y):return y[0]
 surface.terminal=True
 s=1e-6
 a=(1+4*pc)/3
 out=solve_ivp(fun,[s,2],[pc-.5*(1+2*pc)*a*s*s,(1+pc)/3],events=surface,dense_output=True,method='DOP853',rtol=1e-12,atol=1e-13,max_step=.02)
 ss=out.t_events[0][0];h=out.y_events[0][0,1]
 C=2*ss*ss*h; scale=ss/18
 def metric(r):
  chi=r*scale
  p,h=out.sol(max(s,chi))
  return 1/math.sqrt(1-2*chi*chi*h),math.sqrt((1-C)/(1+2*p))
 def optical(r):return quad(lambda q:metric(q)[0]/metric(q)[1],0,r,epsabs=3e-12,epsrel=3e-12)[0]
 return metric,optical,dict(compactness=C,rho_s=scale**2/(4*math.pi),alpha0=metric(0)[1])

def basis(k,z,der=False):
 L=k if k>0 else -k-1
 sg=np.sign(k);l=L-sg
 def f(fn,l):
  return fn(l,z)+z*fn(l,z,derivative=True) if der else z*fn(l,z)
 return np.array([[f(jn,L),f(yn,L)],[sg*f(jn,l),sg*f(yn,l)]])
# All numerical diagnostics are finite-frequency tests, not uniform estimates.
def phase_wrap(a):return math.remainder(a,2*math.pi)
def evolve(k,w,stop,metric,eps,tol,cart=False,m=1.):
 a0=metric(0)[1];r0=a0*eps/w;n=abs(k)
 # The regular component scales as r^n. The signed subleading ratio is O(r).
 if k>0:
  y0=np.array([(w/a0+m)*r0/(2*n+1),1.])
 else:
  y0=np.array([1.,(m-w/a0)*r0/(2*n+1)])
 def rhs(r,Y):
  a,b=metric(r); local=w/b
  if cart:
   g,h=Y;K=k/r
   return (a*((local+m)*h-K*g),a*((m-local)*g+K*h))
 if cart:
  fun=rhs; y=y0
 else:
  def fun(r,Y):
   a,b=metric(r);q=Y[0]
   return [a*(-w/b+m*math.cos(2*q)+(k/r)*math.sin(2*q))]
  y=[math.atan2(y0[1],y0[0])]
 sol=solve_ivp(fun,(r0,stop),y,rtol=tol,atol=tol*.1,method='DOP853',max_step=a0*(.7 if tol>2e-11 else .40)/w)
 assert sol.success
 if cart:
  g,h=sol.y[:,-1];q=math.atan2(h,g)
 else:q=sol.y[0,-1]
 return cmath.exp(-2j*phase_wrap(q))

def run():
 out={}; btest=[]
 for k in (-5,-3,-1,1,3,5):
  for z in (.65,1.,2.,7.,31.,160.):
   U=basis(k,z)
   eq=np.linalg.norm(basis(k,z,True)-(J-k*Z/z)@U)/max(1,np.linalg.norm(U))
   det=abs(abs(np.linalg.det(U))-1)
   btest.append((eq,det))
 assert max(x[0] for x in btest)<1e-12
 assert max(x[1] for x in btest)<1e-11
 for pc in (.14,.32):
  met,opt,summary=tov(pc); assert .5<summary['alpha0']<.85
  r=4.; xo=opt(r)
  assert xo>r and met(r)[1]>.5
  rows=[]
  for k in (-3,-1,1,3):
   L=k if k>0 else -k-1
   x=[]
   for w in (8,32,128,512):
    ex=evolve(k,w,r,met,1e-5,3e-10)
    pred=-(-1)**L*cmath.exp(2j*w*xo)
    ef=-(-1)**L*cmath.exp(2j*w*r)
    y=dict(kappa=k,omega=w,ratio=[ex.real,ex.imag],optical_error=abs(ex-pred),areal_wrong_phase_error=abs(ex-ef))
    if w in (32,128):
     ec=evolve(k,w,r,met,2e-6,8e-12,cart=True)
     y['independent_cartesian_error']=abs(ex-ec)
     assert abs(ex-ec)<2e-6
    x.append(y)
   assert x[-1]['optical_error']<x[0]['optical_error']/25
   rows+=x
  out[str(pc)]=dict(star=summary,r=r,x=xo,rows=rows)
 return dict(wronskian_max_abs_error=max(x[1] for x in btest),ode_max_relative_error=max(x[0] for x in btest),profiles=out)
if __name__=='__main__':
 o=run()
 Path('result.json').write_text(json.dumps(o,indent=2)+'\n')
 print('controlled phase integrations:',sum(len(v['rows']) for v in o['profiles'].values()))
