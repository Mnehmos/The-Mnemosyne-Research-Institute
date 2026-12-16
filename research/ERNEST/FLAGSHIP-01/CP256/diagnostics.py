import json,math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
from scipy.special import roots_legendre
from exact import *
def local(r,t,C,D):
 z=D+1j*t; x=r*r;g=x+z*z
 h=C@(z/g**2);j=C@(1/g**2);hx=C@(-2*z/g**3);jx=C@(-2/g**3)
 W=4*(np.conj(h)*j+2*x*(np.conj(h)*jx-np.conj(j)*hx)).real
 Y=4*(np.conj(h)*j).real
 # −Im(a*ar+b*br)/r² = −8r Im(h*hx + r² j*jx).
 K=-8*r*(np.conj(h)*hx+x*np.conj(j)*jx).imag
 return 4*(W+2*Y),4*W,4*Y,4*K,8*(W+Y-K),8*(W+Y+K)
def spec_E(C,D):return float(16*np.pi**2*C@(6/(D[:,None]+D[None,:])**4)@C)
def run(a):
 W=np.array([.6,.8,1.,1.5,2.3,3.5,5.,8.]);C=np.array(list(map(float,a['coeffs'])));ell=float(F(a['ell']));y=float(F(a['prefix_y']))
 Ee=spec_E(C,W)
 I,ie=quad(lambda z:ell**2*(1-z)*local(ell*(1-z),ell*z,C,W)[4],0,y,limit=300,epsabs=1e-12,epsrel=1e-12)
 iex=np.mean(a['prefix_approx']);assert abs(I-iex)<2e-11
 def mass(r,t):return quad(lambda q:4*np.pi*q*q*local(q,t,C,W)[0],0,r,limit=400,epsabs=4e-10,epsrel=4e-11)[0]
 Es=[mass(np.inf,t) for t in [0,ell*y*.25,ell*y*.5,ell*y,ell]]
 assert max(abs(Ee-v) for v in Es)<1e-7
 # Independent flat stress conservation check. f=T_tr, so M_t=4pi r² f.
 tmp=[]
 for r,t in [(0.6,.2),(1.3,.25),(1.63,.75),(2.,ell*y*.5),(3.,ell*y*.7)]:
  target=4*np.pi*r*r*local(r,t,C,W)[3]; errs=[]
  for h in [2e-3,1e-3,5e-4]:
   d=(mass(r,t+h)-mass(r,t-h))/(2*h);errs.append(abs(d-target))
  tmp.append([r,t,target,errs])
 def den(x):return 2*mass(x,0)/(x*Ee)
 rs=np.geomspace(.035,30,250); ar=np.array([den(v) for v in rs]); ii=np.argmax(ar)
 z=minimize_scalar(lambda x:-den(x),bounds=(rs[ii-1],rs[ii+1]),method='bounded')
 ext=[]
 for ye in [.1,.2,.3,.4,.5,.6,.8,1.]:
  av=quad(lambda zz:ell**2*(1-zz)*local(ell*(1-zz),ell*zz,C,W)[4],0,ye,limit=300,epsabs=2e-10)[0];ext.append([ye,av])
 lin=float(-4*np.pi*I/Ee)
 return dict(name=a['name'],energy=Ee,energy_integrals=Es,max_energy_discrepancy=max(abs(Ee-v) for v in Es),prefix_quad=I,quad_integration_error_estimate=ie,exact_difference=I-iex,ray_full_budget=ext,conservation_flux=tmp,first_order_gain_per_GE=lin,initial_2M_over_R_per_E_sampled_max=-z.fun,initial_2M_over_R_radius=z.x,first_order_gain_at_weak_proxy_0p1=float(lin*.1/(-z.fun)))
if __name__=='__main__':
 a=[run(x) for x in json.load(open('witnesses.json'))];print(json.dumps(a,indent=2));json.dump(a,open('diagnostics.json','w'),indent=2,sort_keys=True)
