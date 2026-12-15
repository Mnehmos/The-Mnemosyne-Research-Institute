"""CP196 high angular free wavepackets. Exact finite Hankel polynomials."""
import numpy as np,json
from scipy.special import roots_legendre,spherical_jn
C=1/(np.sqrt(2)*np.pi)
r0=4.; T=.8
def rule(n,lo,hi):
 x,w=roots_legendre(n)
 return lo+(x+1)*(hi-lo)/2,w*(hi-lo)/2
def poly(l,z):
 t=np.ones_like(z,dtype=complex); S=t.copy(); D=np.zeros_like(t)
 for j in range(1,l+1):
  t=t*1j*(l+j)*(l-j+1)/(2*j*z)
  S+=t; D-=j*t
 return S,D
def profile(n):
 # Two fixed positive-frequency bumps. Use exact separate intervals.
 a0,w0=rule(n,.35,.45); a1,w1=rule(n,1.15,1.25)
 a,w=np.r_[a0,a1],np.r_[w0,w1]
 b=(1-((a-np.r_[np.full(n,.4),np.full(n,1.2)])/.05)**2)**5
 b[n:]*=-.56
 b=b/np.sqrt(np.dot(w,b*b))
 return a,w,b*np.exp(-1j*a/r0)
def packed(k,m,t,a,w,b,eps=1,fast=True):
 # U=k^-1 f(u)exp(-ip*r0), f(u)=h(a)|da/du|^1/2;
 # dp*U -> k sqrt(|du/da|) h(a) da, u=p/k^2=1/(2a).
 t=np.asarray(t)[:,None]; a=a[None,:]; u=.5/a
 p=k*k*u; r=r0+eps*t; z=p*r
 E=np.hypot(p,m); bE=m*m/(E+p)
 c=np.sqrt((1+m/E)/2); d=p/np.sqrt(2*E*(E+m))
 A,L=poly(k-1,z);B,M=poly(k,z)
 slow=c*A-eps*d*B; sd=eps*(c*L-eps*d*M-slow)/r
 phase=C/(2j*r)*np.exp(-1j*(bE+(1-eps)*p)*t)
 Y=phase*slow; D=phase*(sd-1j*(bE+(1-eps)*p)*slow)
 if fast:
  # The regular Bessel mode also contains the opposite traveling branch.
  fastamp=(-1)**(k-1)*(c*A.conj()+eps*d*B.conj())
  fd=eps*((-1)**(k-1)*(c*L.conj()+eps*d*M.conj())-fastamp)/r
  phase=C/(2j*r)*np.exp(-2j*r0*p-1j*(bE+(1+eps)*p)*t)
  Y-=phase*fastamp;D-=phase*(fd-1j*(bE+(1+eps)*p)*fastamp)
 factor=(w*b)*k*np.sqrt(2)*u.ravel()
 return Y@factor,D@factor
def gate(t):return np.maximum(0,1-(t/T)**2)**6
def expectation(t,tweights,Y,D):
 return float(-np.dot(tweights*gate(t),np.imag(Y.conj()*D)))
def check_bessel():
 rng=np.random.default_rng(196); sol=[]
 for l in [0,1,2,5,10,20,60]:
  z=rng.uniform(max(4,l*l/2),max(7,l*l),18)
  P,_=poly(l,z)
  v=(np.exp(1j*z)*P-(-1)**l*np.exp(-1j*z)*P.conj())/(2j)
  sol.append(float(np.max(abs(v-(1j)**l*z*spherical_jn(l,z)))))
 assert max(sol)<5e-11
 return max(sol)
def verify(n):
 a,w,b=profile(n); t,wt=rule(n,-T,T); r=r0+t
 q=np.exp(1j*a[None,:]/r[:,None])
 Y=-C/2*(q@(w*b))/r**2
 D=-2*Y/r+C*1j/2*(q@(w*b*a))/r**4
 goal=expectation(t,wt,Y,D)
 assert goal<0
 out=[]
 for k in [8,16,32,64,128,256,512]:
  for m in [0.,1.,3.]:
   yy,dd=packed(k,m,t,a,w,b,fast=False)
   v=expectation(t,wt,yy,dd)
   row=dict(k=k,m=m,outgoing_branch=v,ratio=v/goal,
            max_amplitude_error=float(np.max(abs(yy-Y))),max_deriv_error=float(np.max(abs(dd-D))))
   # Full oscillatory integral only where direct quadrature can be independently converged.
   if k<=16 and m==1:
    p,wp,bp=profile(3000 if k==16 else 900)
    yy,dd=packed(k,m,t,p,wp,bp)
    row['full_outgoing']=expectation(t,wt,yy,dd)
   out.append(row)
 # Opposite ray fast pulse checked on scaled time window; asymptotic infinite-window law in report.
 ss,sw=rule(420,-170,170)
 ope=[]
 opp_limit=C*C*np.pi/r0**2*np.dot(w,abs(b)**2/(2*a))
 for k in [32,64,128,256]:
  yy,dd=packed(k,1.,ss/k**2,a,w,b,eps=-1,fast=False)
  v=expectation(ss/k**2,sw/k**2,yy,dd)/k**2
  ope.append(dict(k=k,scaled_core=v,ratio=float(v/opp_limit)))
 return dict(goal=goal,bessel_error=check_bessel(),rows=out,opposite_core=ope,opposite_limit=float(opp_limit),
             mean_scaled_energy=float(np.dot(w,abs(b)**2/(2*a))))
a=verify(220); b=verify(280)
assert abs(a['goal']-b['goal'])<1e-15
assert max(abs(x['outgoing_branch']-y['outgoing_branch']) for x,y in zip(a['rows'],b['rows']))<2e-14
print(json.dumps(dict(full=b,absolute_coarse_fine=abs(a['goal']-b['goal'])),indent=2))
