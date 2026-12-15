"""CP199: log-band variational eigenvalues and independent time-domain sign check."""
import json,numpy as np
from scipy.linalg import toeplitz,eigh
from scipy.special import roots_legendre
from scipy.integrate import quad

def rule(n,lo,hi):
 x,w=roots_legendre(n)
 return lo+(x+1)*(hi-lo)/2,w*(hi-lo)/2
def avg_band(D,N):
 h=D/N;d=np.arange(1,N,dtype=float)
 def f(a):
  v=np.zeros_like(a);k=a>0;v[k]=a[k]*np.log(a[k]);return v
 exact_cauchy=2*(f(d+1)+f(d-1)-2*f(d))
 x1,w1=rule(48,-1,0);x2,w2=rule(48,0,1)
 x,w=np.r_[x1,x2],np.r_[w1,w2]
 X=h*(d[:,None]+x[None,:])
 R=1/np.tanh(X/2)-2/X
 K=toeplitz(np.r_[0.,exact_cauchy+h*(R@((1-abs(x))*w))])
 # Make the Galerkin averages of the odd kernel antisymmetric.
 K=np.tril(K,-1)-np.triu(K,1)
 return np.eye(N)*.5-1j*K/(4*np.pi)

def witness(D):
 def rem(z):
  if z==0:return 2*np.pi/D
  return 2*np.sin(np.pi*z/D)/np.expm1(z)
 v=quad(lambda z:(1-z/D)*rem(z),0,D,epsabs=5e-14,epsrel=5e-14)[0]
 return .5-D/(2*np.pi**2)-v/(2*np.pi)

def chrono_check():
 # Independent direct fast pulse with F(u)=1 on [1,2] and i/2 on [4,5].
 # The relative i lowers the prefix; a real spectrum gives exactly .5 at the origin.
 E0=1.5+.25*4.5
 def mode(s,c,span=1.):
  v=span*np.sinc(span*s/np.pi)
  d=span*span*((span*s)*np.cos(span*s)-np.sin(span*s))/(span*s)**2 if s else 0.
  phase=np.exp(-2j*c*s)
  return phase*v,phase*(2*c*v+1j*d)
 def pulse(s,phase):
  U,A=mode(s,1.5);V,B=mode(s,4.5)
  return float(np.real(np.conj(U+phase*V)*(A+phase*B))/(2*np.pi*E0))
 a,w=rule(100,1,2);b,q=rule(100,4,5)
 cross=np.sum(w[:,None]*q[None,:]*(a[:,None]+b[None,:])/(b[None,:]-a[:,None]))
 accepted=.5-cross/(4*np.pi*E0)
 rows=[]
 # Compare exact kernel to pure time-domain quadrature of the *odd* cross term.
 # Even same-band parts give .5 exactly, verified separately by convergence in time.
 for M in [50,200,800]:
  vals=[]
  for ph in [.5j,-.5j]:
   z=[quad(lambda s:(pulse(-s,ph)-pulse(s,ph))/2.,j,j+1,epsabs=1e-12)[0] for j in range(M)]
   vals.append(.5+float(np.sum(z)))
  rows.append(dict(cut=M,leading_phase=vals[0],conjugate_phase=vals[1]))
 assert accepted<.5 and abs(rows[-1]['leading_phase']-accepted)<5e-6
 return dict(exact=accepted,conjugate=1-accepted,rows=rows)

def main():
 out=[]
 for D in [1.,3.,6.,9.,10.,12.,20.,40.,80.]:
  values=[]
  for n in [128,256,512]:
   M=avg_band(D,n)
   x,y=eigh(M,subset_by_index=[0,0],check_finite=False)
   values.append(float(x[0]))
  assert np.all(np.diff(values)<1e-9)
  assert values[-1]>=-D/(2*np.pi**2)-1e-10
  base=.5-D/(2*np.pi**2)
  # Offset lower estimate from the 1D sign-kernel first-eigenvalue gap.
  gap=D/(3*np.pi**2)
  low=max(-D/(2*np.pi**2),base-np.pi**2/(6*D)-1/(4*(gap-.5))) if gap>.5 else -D/(2*np.pi**2)
  assert values[-1]>=low-1e-10
  out.append(dict(D=D,min_finite=values,bandwidth_lower=low,explicit_carrier=witness(D),leading_center=base))
 print(json.dumps(dict(results=out,sign_check=chrono_check()),indent=2))
if __name__=='__main__':main()
