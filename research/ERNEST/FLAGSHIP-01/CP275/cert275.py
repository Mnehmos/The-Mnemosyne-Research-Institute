"""Exact sign bound, analytic decay rate and independent recurrence convergence."""
from fractions import Fraction as F
from pathlib import Path
import json,math,numpy as np
D=Path(__file__).resolve().parent
glo,ghi,elo,ehi=map(lambda i:F(i,1000),(1414,1415,2236,2237))
assert glo*glo<2<ghi*ghi and elo*elo<5<ehi*ehi
lower=(1-ghi)/(1+glo)**2+2*(elo-ghi)*(1+1/ghi)/2/(ehi+ghi)**2
assert lower>F(33,1000)
E=lambda p:np.hypot(1,p)
V=lambda p:np.array([1,(1-1j*p)/E(p)])/np.sqrt(2)
def sm(p,q):return np.vdot(V(p),V(q))
def checked(kmax):
 def b(g):
  v=np.zeros(kmax+1,complex);v[0 if g==0 else 1]=1 if g==0 else 1j
  Rat=[]
  for n in range(1,kmax):
   k=-sm(-1,n-1)/sm(1,n+1)
   Rat.append(float(abs(k)));v[n+1]=k*v[n-1]
  p=np.arange(-kmax,kmax+1);a=np.r_[v[:0:-1].conj(),v];f=a/(E(p)+E(1))
  w=(E(p)-E(1))*abs(f)**2
  pressure=(np.vdot(V(-1),V(0)[::-1])*f[kmax]+np.vdot(V(1),V(2)[::-1])*f[kmax+2])*np.sqrt(2)
  return dict(defect=float(w.sum()),pressure1=[float(pressure.real),float(pressure.imag)],tail_coeff_norm=float(np.linalg.norm(a[:3])),last_ratio=Rat[-1])
 return [b(0),b(1)]
out={'rational_even_defect_lower_exact':str(lower),'rational_even_defect_lower':float(lower),'ratio_inf':math.sqrt(2.)-1,
'annulus_tau_upper':-.5*math.log(math.sqrt(2.)-1),'data':{k:checked(k) for k in (6,20,60,120)}}
assert out['data'][120][0]['defect']>.1 and out['data'][120][1]['defect']>.1
assert out['data'][120][0]['pressure1'][0]>.28
(D/'cert275.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
print(out)
