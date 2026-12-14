import json, math
import numpy as np
from scipy.linalg import eigvalsh
from numpy.polynomial.hermite import hermgauss
X,W=hermgauss(44)
def calc(r,s,cut,n,start=0):
 p=start+(np.arange(n)+.5)*cut/n
 e=np.hypot(1,p);z=p*r
 g=np.sqrt((e+1)/(np.pi*e))*np.sin(z)/(r*np.sqrt(2*np.pi))
 h=-np.sqrt((e-1)/(np.pi*e))*(np.sin(z)/z-np.cos(z))/(r*np.sqrt(2*np.pi))
 t=(e[:,None]+e[None,:])/2
 G=np.exp(-.5*s*s*(e[:,None]-e[None,:])**2)
 m=math.hypot(1,1/r);kappa=-1
 outer=np.outer
 M=-outer(g,g)+outer(h,h)-kappa/r*(outer(g,h)+outer(h,g))
 S=outer(g,h)-outer(h,g)
 A=(2*t*(outer(g,g)+outer(h,h)+1j*S)+M)*G*cut/n
 assert np.max(abs(A-A.conj().T))<1e-13
 value=eigvalsh(A,overwrite_a=False,check_finite=False)
 sign=eigvalsh(A.conj(),check_finite=False)
 assert np.max(abs(value-sign))<2e-12
 # Exact filtered square at each momentum with Hermite quadrature in the feature midpoint.
 tt=e[:,None]+X[None,:]/(np.sqrt(2)*s)
 L=np.hypot(m,2*tt)
 w=np.where(tt>=0,m*m/(L+2*tt),L-2*tt)
 # For real Fourier amplitudes, imaginary antisymmetric part drops in their diagonal projector.
 y2=g*g+h*h
 q=-g*g+h*h-2*kappa/r*g*h
 wt=(y2[:,None]-q[:,None]/L)/2
 isolated=float(np.sum(w*wt*W[None,:])*cut/n/np.sqrt(np.pi))
 th=max(1e-13,5*n*np.finfo(float).eps*float(np.max(np.abs(value))))
 deficit=float(-np.sum(value[value<-th]))
 return dict(cut=cut,start=start,n=n,isolated_negative_trace=isolated,full_negative_sum=deficit,
  minimum=float(value[0]),negative_count=int(np.count_nonzero(value<-th)),numerical_threshold=th,
  soft_spectrum_sign_conjugacy=float(np.max(abs(value-sign))),m=m)
out={}
for s in (.35,1.):
 rows=[]
 for L in (8,16,32,64):
  for dq in (.25,.125):
   rows.append(calc(2,s,L,int(L/dq)))
 out[str(s)]=rows
 for dq in (.25,.125):
  q=[z for z in rows if z['n']==int(z['cut']/dq)]
  assert all(b['isolated_negative_trace']>a['isolated_negative_trace'] for a,b in zip(q,q[1:]))
  assert all(z['full_negative_sum'] <= z['isolated_negative_trace']+1e-9 for z in q)
q=out['1.0']
assert abs(q[-2]['full_negative_sum']-q[-1]['full_negative_sum'])<1e-5
# Every band has trace <= K. Check optimal log split on finite integer schedules,
# with random exact integer occupation counts. No replacing H by dGamma(e^s).
from random import Random
rng=Random(183)
for z in range(800):
 n=[rng.randrange(0,5) for _ in range(17)]
 M=sum((1<<j)*Ni for j,Ni in enumerate(n))
 if not M:continue
 levels=M.bit_length()
 low=sum(bool(i) for i in n[:levels])
 high=sum(bool(i) for i in n[levels:])
 assert low+high<=levels+M/(1<<levels)
out['sliding']={str(s):[calc(2,s,16,n,B) for B in (32,128,512,2048,8192,32768) for n in (96,192)] for s in (.35,1.)}
print(json.dumps(out,indent=2))
