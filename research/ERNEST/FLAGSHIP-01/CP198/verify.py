"""CP198: exact outward helicity components, local tensor, scaled incoming pulse."""
import json
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
from scipy.special import spherical_jn
from parent197 import poly,pack,C,rule,r0
def profile(n):
 b=1/64
 a,w=map(np.concatenate,zip(*(rule(n,j-b,j+b) for j in [1,2,3])))
 cc=np.repeat([1,2,3],n)
 h=np.repeat([-2,9,-6],n)*(1-((a-cc)/b)**2)**7
 h/=np.sqrt(np.dot(w,h*h))
 return a,w,h*np.exp(-1j*a/r0)
def stress(k,t,r,a,w,h,full):
 p=k*k/(2*a)
 E=np.hypot(p,1.);dE=1/(E+p)
 c=np.sqrt((1+1/E)/2);d=p/np.sqrt(2*E*(E+1))
 amp=w*h*k/(np.sqrt(2)*a)
 ts=[];rs=[]; vs=[]
 for l,arg in [(k-1,c),(k,d)]:
  S,Sr=poly(l,p*r,True)
  fac=amp*arg*C/(2j*r)
  # Reduced phases avoid E-p cancellation.
  go=fac*np.exp(1j*p*(r-r0-t)-1j*dE*t)
  U=go*S; Ur=go*(1j*p*S+(Sr-S)/r)
  if full:
   go2=(-1)**l*fac*np.exp(-1j*p*(r+r0+t)-1j*dE*t)
   U-=go2*S.conj()
   Ur-=go2*(-1j*p*S.conj()+(Sr.conj()-S.conj())/r)
  vs.append(np.sum(U));rs.append(np.sum(Ur));ts.append(np.sum(-1j*E*U))
 U,L=vs;Ut,Lt=ts;Ur,Lr=rs
 rho=-np.imag(U.conj()*Ut+L.conj()*Lt)
 flow=.5*np.imag(U.conj()*Ur+L.conj()*Lr-U.conj()*Lt-L.conj()*Ut)
 Pr=np.imag(U.conj()*Lr+L.conj()*Ur)
 Pt=(rho-Pr-(abs(U)**2-abs(L)**2))/2
 return np.array([rho,flow,Pr,Pt,rho+Pr+2*flow])
def direct_spinor_test(a,w,h):
 k=9;t=.02;r=4.03
 p=k*k/(2*a);E=np.hypot(p,1.)
 c=np.sqrt((1+1/E)/2);d=p/np.sqrt(2*E*(E+1))
 amp=w*h*k/(np.sqrt(2)*a)*C*p*np.exp(-1j*E*t-1j*p*r0)
 U=[];TT=[];RR=[]
 for l,b in [(k-1,c),(k,d)]:
  part=amp*b*(1j)**l
  U.append(np.sum(part*spherical_jn(l,p*r)))
  TT.append(np.sum(part*(-1j*E)*spherical_jn(l,p*r)))
  RR.append(np.sum(part*p*spherical_jn(l,p*r,derivative=True)))
 z=np.array(U);zt=np.array(TT);zr=np.array(RR)
 alpha=np.array([[0,1],[1,0]])
 B=-np.imag(z.conj()@(np.eye(2)+alpha)@(zt-zr))
 got=stress(k,t,r,a,w,h,True)
 return float(abs(B-got[-1]))

def run(n):
 a,w,h=profile(n)
 t=np.linspace(-.0625,.0625,41); r=r0+t
 # Same outgoing events, with independent projector and total tensor.
 out=[]
 for k in [32,128,512,2048,8192]:
  P,D=pack(k,t,a,w,h,ray=1,contract=1)
  slow=-np.imag(P.conj()*D)
  A=np.array([stress(k,tj,rj,a,w,h,False) for tj,rj in zip(t,r)])/k**4
  out.append(dict(k=k,slow_range=[float(slow.min()),float(slow.max())],
    min_scaled=A.min(axis=0).tolist(),max_scaled=A.max(axis=0).tolist(),
    max_scaled_radial_difference=float(np.max(abs(A[:,:3]-A[:,0,None])))))
 # Full exact regular modes, not the high-k separated branch: conservation cross check.
 t0,r1,k=.02,4.03,9
 err=[]
 for dh in [1.e-5,5.e-6,2.5e-6]:
  st=stress(k,t0,r1,a,w,h,True)
  qt=(stress(k,t0+dh,r1,a,w,h,True)-stress(k,t0-dh,r1,a,w,h,True))/(2*dh)
  qr=(stress(k,t0,r1+dh,a,w,h,True)-stress(k,t0,r1-dh,a,w,h,True))/(2*dh)
  err.append([float(abs(qt[0]+qr[1]+2*st[1]/r1)),float(abs(qt[1]+qr[2]+2*(st[2]-st[3])/r1))])
 # Counterpropagating pulse has real spectrum after canceling alignment phase.
 b=w*h*np.exp(1j*a/r0)/(np.sqrt(2)*a)
 def pulse(s):
  ph=np.exp(-1j*s/a)
  B=ph@b;D=ph@(b/a)
  return float(C*C/(2*r0**2)*np.real(B.conj()*D))
 E0=float(np.dot(w,abs(h)**2/(2*a)))
 whole=C*C*np.pi/r0**2*E0
 xs=np.linspace(0,20,500)
 idx=next(i for i,s in enumerate(xs) if pulse(s)>=0)
 root=brentq(pulse,xs[idx-1],xs[idx])
 central=2*quad(pulse,0,root,epsabs=2e-18)[0]
 return dict(rows=out,physical_m9_matrix_error=direct_spinor_test(a,w,h),
   conservation_abs=err,scaled_mean_energy=E0,pulse_at_zero=pulse(0),central_scaled_half_width=root,central_impulse=central,
   whole_impulse=whole,through_center=whole/2,through_negative_lobe=whole/2+central/2,relative_negative_lobe=-central/whole,
   impulse_per_total_energy=central/E0)
a=run(95);b=run(145)
assert abs(a['central_impulse']-b['central_impulse'])<1.e-15
assert max(a['conservation_abs'][-1])<3e-5 and b['physical_m9_matrix_error']<1.e-10
print(json.dumps(dict(coarse=a,fine=b),indent=2))
