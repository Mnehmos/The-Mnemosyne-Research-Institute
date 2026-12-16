"""Analytic full-phase local envelope, plus equal-time ray comparison."""
import sys,json
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
root=Path(__file__).resolve().parent;p=root/'cp268/cp267/parent/original241'
sys.path.insert(0,str(p))
from reconstruct import make
from cp236 import derv,bq
parts,k,L,*_=make()
phase,cv,geo,ext,_=min((r for r in parts if r[3]),key=lambda r:r[3][0]['F'])
ce=ext[0]['s']
x=np.linspace(-.24,.24,9601);R,_=geo.sol(ce+x)
u,v,up,vp=derv(k,L,cv,ce+x)
A=(u-v)/np.sqrt(2);C=(u+v)/np.sqrt(2);Z=A.conj()*C
B0,Q=bq(u,v,up,vp)
assert np.max(abs(Q-4*np.imag(Z)))<1e-13
qr=-4*B0/R**2+2*Q/R**3
maxQ=4*abs(Z)
cap=2*(maxQ-Q)/R**3
lo=qr-cap
m=len(x)//2;i=np.argmin(lo)
L0=dict(center_q=float(qr[m]),center_lower=float(lo[m]),center_max_reduction=float(cap[m]),grid_minimum_lower=float(lo[i]),at_x=float(x[i]),minimum_unmodified=float(np.min(qr)),points=len(x))
print('exact launch formula; sampled envelope',L0,flush=True)
z=json.loads((root/'result270.json').read_text())
rows=z['rows'];d={}
for h in sorted({r['dx'] for r in rows}):
 Z=[r for r in rows if r['dx']==h]
 base=next(r for r in Z if r['eta']==0)
 b=np.array(base['trace'])
 dd=[]
 for r in Z:
  a=np.array(r['trace'])
  t=min(base['center_first_K_loss'],r['center_first_K_loss'])
  af=CubicSpline(a[:,0],a[:,-1]);bf=CubicSpline(b[:,0],b[:,-1])
  uu=np.linspace(0,t,1001)
  dd.append(dict(eta=r['eta'],common_cut=t,delta_at_cut=float(af(t)-bf(t)),baseline_at_cut=float(bf(t)),
    candidate_at_cut=float(af(t)),max_positive_difference=float(np.max(af(uu)-bf(uu)))))
 d[str(h)]=dd
(root/'launch270.json').write_text(json.dumps(dict(launch=L0,equal_time=d),sort_keys=True,indent=2)+'\n')
print(json.dumps(d),flush=True)
