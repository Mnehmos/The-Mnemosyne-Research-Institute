"""CP197: crossing-window asymptotics and opposite contraction at the very same events."""
import json,numpy as np
from parent196 import C,rule,profile,r0,T

def poly(l,z,quick):
 v=np.ones_like(z,dtype=complex); S=v.copy(); D=np.zeros_like(v)
 for j in range(1,l+1):
  v=v*1j*(l+j)*(l-j+1)/(2*j*z)
  S+=v; D-=j*v
  if quick and j>5 and np.max(abs(v))<1e-18 and l*(l+1)/(2*np.min(z))<j:break
 return S,D

def pack(k,t,a,w,h,ray=1,contract=1,parity=-1,flip=False,fast=False,quick=True):
 # Negative parity orbital indices (k-1,k), positive parity reverses them.
 t=np.asarray(t)[:,None]; p=k*k/(2*a[None,:]); r=r0+ray*t; z=p*r
 E=np.hypot(p,1.); bE=1/(E+p)
 c=np.sqrt((1+1/E)/2); d=p/np.sqrt(2*E*(E+1))
 l,j=(k-1,k) if parity<0 else (k,k-1)
 A,L=poly(l,z,quick);B,M=poly(j,z,quick)
 out=c*A-contract*d*B; Dx=contract*(c*L-contract*d*M-out)/r
 freq=bE+(1-ray)*p; d_at=bE+(1-contract)*p
 ph=C/(2j*r)*np.exp(-1j*freq*t+(2j*p*r0 if flip else 0))
 v=ph*out; der=ph*(Dx-1j*d_at*out)
 if fast:
  alt=(-1)**l*(c*A.conj()+contract*d*B.conj())
  dalt=contract*((-1)**l*(c*L.conj()+contract*d*M.conj())-alt)/r
  F=C/(2j*r)*np.exp(-1j*(bE+(1+ray)*p)*t-(0 if flip else 2j*r0*p))
  v-=F*alt; der-=F*(dalt-1j*(bE+(1+contract)*p)*alt)
 w=(w*(h.conj() if flip else h))*k/(np.sqrt(2)*a)
 return v@w,der@w

def qgate(t,q):
 return np.maximum(0.,1-(t/T)**2)**3*t**q
def pair(v,d,w,gate):
 return float(-np.dot(w*gate**2,np.imag(v.conj()*d)))
def packet_derivative(a,h):
 H=h*np.exp(1j*a/r0); x=(a-np.where(a<.8,.4,1.2))/.05
 D=H*(-10*x/(.05*(1-x*x)))
 return np.sqrt(2)*a*H,-2*np.sqrt(2)*a*a*(H+a*D)

def rows(n):
 a,w,h=profile(n); t,wt=rule(n,-T,T);r=r0+t
 s0,sw0=rule(24,-1,1); mids=np.arange(-576,577,8)
 s=(mids[:,None]+4*s0).ravel(); sw=np.tile(4*sw0,len(mids))
 F,Fp=packet_derivative(a,h); u=.5/a
 limit0=C*C*np.pi/r0**2*np.dot(w,abs(F)**2*u/(2*a*a))
 limit1=C*C*np.pi/(4*r0**2)*np.dot(w,abs(Fp)**2*u/(2*a*a))
 f=np.exp(1j*a[None,:]/r[:,None]); H=f@(w*h); I=f@(w*h*a)
 lim={q:float(C*C/4*np.dot(wt*qgate(t,q)**2/r**6,(H.conj()*I).real)) for q in [0,1]}
 local_lim=C*C/(4*r**2)*((f@(w*h/a)).conj()*(f@(w*h/a**2))).real
 out=[]
 for k in [32,128,512,2048,8192,32768,131072,262144]:
  Tvec=s/k**2
  pp=[]
  for sign in [-1,1]:
   slow=pack(k,t,a,w,h,parity=sign)
   opp=pack(k,Tvec,a,w,h,ray=-1,contract=-1,parity=sign)
   pp.append(dict(slow0=pair(*slow,wt,qgate(t,0)),slow1=pair(*slow,wt,qgate(t,1)),
       opp0=pair(*opp,sw/k**2,qgate(Tvec,0)),opp1=pair(*opp,sw/k**2,qgate(Tvec,1)),
       # g0=t*b(t), g_k=g0+lambda*b/k, same at t=0 as weak positive pedestal.
       weak={str(L):dict(slow=pair(*slow,wt,qgate(t,0)*(t+L/k)),
                         opp=pair(*opp,sw/k**2,qgate(Tvec,0)*(Tvec+L/k)))
           for L in [.0001,.001]}))
  wr,dr=pack(k,t,a,w,h,ray=1,contract=-1)
  other=-np.imag(wr.conj()*dr)/k**4
  out.append(dict(k=k,parities=pp,both_g0=[pp[0]['slow0']+pp[1]['opp0'],pp[1]['slow0']+pp[0]['opp0']],
     both_g1=[pp[0]['slow1']+pp[1]['opp1'],pp[1]['slow1']+pp[0]['opp1']],
     opp0_over_k2=pp[0]['opp0']/k**2,opp1_times_k2=pp[0]['opp1']*k**2,
     min_local_other_over_k4=float(other.min()),local_limit_error=float(np.max(abs(other-local_lim)))))
 # Compare exact full parity/time reversal and non-truncated Hankel evaluation
 # on moderate oscillation nodes; no high-k branch called fully integrated.
 a,w,h=profile(1200);t=np.linspace(-.0529,.0529,45)
 checks=[]
 for p in [-1,1]:
  A,D=pack(12,t,a,w,h,parity=p,fast=True,quick=False)
  B,E=pack(12,-t,a,w,h,ray=-1,contract=-1,parity=p,flip=True,fast=True,quick=False)
  U,V=pack(12,t,a,w,h,parity=p,fast=True,quick=True)
  checks.append([float(np.max(abs(np.imag(A.conj()*D)-np.imag(B.conj()*E)))),
                 float(np.max(abs(A-U))),float(np.max(abs(D-V)))])
 return dict(limit0=limit0,limit1=limit1,slow_limit=lim,local_min=float(np.min(local_lim)),
             rows=out,time_reverse_and_poly_checks=checks)
if __name__=='__main__':
 a=rows(150);b=rows(200)
 assert np.max(b['time_reverse_and_poly_checks'])<1e-10
 assert abs(a['limit1']-b['limit1'])<1e-10
 assert abs(a['slow_limit'][1]-b['slow_limit'][1])<1.e-16
 print(json.dumps(dict(coarse=a,fine=b),indent=2))
