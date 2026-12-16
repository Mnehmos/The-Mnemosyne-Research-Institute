"""Independent sine-arc, spectral and adversarial trajectory checks."""
import sys,json
from pathlib import Path
import numpy as np
from scipy.integrate import cumulative_simpson,simpson
from scipy.linalg import eigvalsh
from scipy.optimize import brentq
from bound import area,tri
q=np.linspace(0,1,1201)
rng=np.random.default_rng(267)
errors=[]
for j in range(300):
 L,P=10**rng.uniform(-2,2,2)
 r=0. if j%10==0 else 10**rng.uniform(-2,2)
 s=L*q
 th=np.pi/2 if r==0 else brentq(lambda x:r*x-np.sqrt(L*P)*np.cos(x),0,np.pi/2,xtol=1e-15)
 d=np.sqrt(P/L)*1j*np.exp(2j*th*(q-.5))
 a=r+cumulative_simpson(d,x=s,initial=0)
 calc=simpson(np.imag(a.conj()*d),x=s)
 expect=area(L,P,r)
 errors.append(abs(calc/expect-1))
 assert abs(simpson(abs(d)**2,x=s)/P-1)<1e-13
 assert expect<=tri(L,P,r)+1e-13*max(1.,expect)
assert max(errors)<2e-10
for n in (16,32,64,128,256):
 i=np.arange(n);K=.5j/n*np.sign(i[:,None]-i[None,:]);v=eigvalsh(K,subset_by_index=[n-1,n-1])[0]
 assert abs(v-(.5/n)/np.tan(.5*np.pi/n))<1e-13 and v<1/np.pi
for j in range(500):
 L,P,r=10**rng.uniform(-1,1,3);dim=3;s=L*q
 c0=np.array([r,0.,0.]);co=rng.normal(size=(4,dim))+1j*rng.normal(size=(4,dim))
 d=np.exp(2j*np.pi*q[:,None]*np.arange(4)[None,:])@co
 d*=np.sqrt(P/simpson(np.sum(abs(d)**2,axis=-1),x=s))
 a=c0+cumulative_simpson(d,x=s,axis=0,initial=0)
 value=simpson(np.sum((a.conj()*d).imag,axis=-1),x=s)
 assert abs(value)<=area(L,P,r)+1e-10
print('300 saturating arcs, five operator spectra and 500 complex-vector tests passed.')
if Path('compact.json').exists() and Path('weak.json').exists():
 w=json.load(open('weak.json'));c=json.load(open('compact.json'))
 assert len(w)==6 and len(c)==5 and all(x['wedge_overrun_max']<1e-7 for x in w+c)
 assert all(0<=x['max_both_open']==0 and x['phase_identity_err']<2e-6 and x['co_ode_err']<4e-5 for x in w+c)
 assert all(x['first_loss']['actual']<=x['first_loss']['sharp_wedge'] for x in c if 'first_loss'in x)
 assert all(x['wedge_deadline'] is None or x['actual_loss'] is not None and x['wedge_deadline']>=x['actual_loss'] for x in c)
 print('Eleven sourced transport and flux receipts passed.')
 if len(sys.argv)>1:
  p=Path(sys.argv[1])
  def eq(a,b):
   if isinstance(a,dict):assert a.keys()==b.keys();[eq(a[k],b[k])for k in a]
   elif isinstance(a,list):assert len(a)==len(b);[eq(x,y)for x,y in zip(a,b)]
   elif isinstance(a,float):assert abs(a-b)<2e-9+abs(b)*1e-8,(a,b)
   else:assert a==b,(a,b)
  eq(w,json.load(open(p/'weak.json')));eq(c,json.load(open(p/'compact.json')))
