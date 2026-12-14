from fractions import Fraction as F
from math import exp,sqrt,pi,tan
from scipy.integrate import quad
from scipy.optimize import brentq
import json
def exp_recip_bound(x,n=120):
 v=F(1);t=F(1)
 for j in range(1,n+1):t*=x/j;v+=t
 return 1/v
def envelope(s,d):
 x=2*s*s*d*d;b=4*s*s*d
 return exp_recip_bound(x)*(1+3/b+6/b**2+6/b**3)/(4*s**3*d*d)
def cap(s):
 return F(8,18)*sum(envelope(s,d) for d in (F(3,4),F(5,4)))
def up(p,n=12):
 scale=10**n
 q=-((-p.numerator*scale)//p.denominator)
 return str(q//scale)+'.'+str(q%scale).zfill(n)
def feat(e,s,sign):
 d=e+sign/4
 return 4*s*sqrt(2/pi)*exp(-2*s*s*d*d)*quad(lambda u:u*exp(-4*s*s*d*u-2*s*s*u*u),0,12,epsabs=1e-13)[0]
def flat(e,k,sign):
 return k*k*(e-sign)/(pi*e)
def radial_boxes(L,s,sign):
 q=0.; count=0; local=0.; maxprefix=0.;Pmax=0.
 for j in range(1,int(12*L/pi)+1):
  x=j*pi if sign==-1 else brentq(lambda z:tan(z)-z,j*pi+1e-9,(j+.5)*pi-1e-9)
  k=x/L;e=sqrt(1+k*k)
  if sign==-1:v=2*x*x/(L**3)/(1+k*k/(1+e)**2)
  else:v=2*(1+x*x)/(L**3)/(1+k*k/(e-1)**2)
  local+=v;maxprefix=max(maxprefix,local/e**3)
  if e<=2:Pmax=local
  q+=v*feat(e,s,sign);count+=1
 return dict(radius=L,modes=count,mass_below_2=Pmax,max_prefix_divided_by_E3=maxprefix,candidate_trace=q)
out={}
for s in map(F,['1','1.25','1.5','2','2.5','3','4']):
 b=cap(s);R={}
 for pc,rho in [(F('.14'),F('.000116253')),(F('.32'),F('.000163678'))]:
  ratio=F('0.01')*b/(rho*(1+2*pc));R[str(float(pc))]=up(ratio)
 out[str(float(s))]=dict(cap=up(b),ratio_bound_weak=R['0.14'],ratio_bound_strong=R['0.32'])
assert float(out['1.5']['ratio_bound_weak'])<1
assert float(out['2.0']['ratio_bound_strong'])<.02
flatout={}
for s in [1.0,1.5,2.0]:
 r={}
 for sign in [-1,1]:
  exact=quad(lambda k:flat(sqrt(1+k*k),k,sign)*feat(sqrt(1+k*k),s,sign),0,12,epsabs=1e-13)[0]
  box=[radial_boxes(L,s,sign) for L in [18,36,72]]
  for v in box:
   assert v['max_prefix_divided_by_E3']<8
   v['relative_trace_error']=abs(v['candidate_trace']-exact)/exact
  assert box[-1]['relative_trace_error']<2e-9
  r[str(sign)]=dict(flat_density_trace=exact,boxes=box)
 flatout[str(s)]=r
data={'certified_ratios':out,'flat_continuum_control':flatout,'scope':'central proper-time Gaussian, ordinary positive-energy spherical sector only'}
t=json.dumps(data,indent=2)+'\n'
open('result.json','w').write(t)
print(json.dumps(out,indent=2))
