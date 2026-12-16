import json
from fractions import Fraction as F
import numpy as np
from model import *
data=json.load(open('screen.json'))
chosen=[(1,'0.0156','541/25','22/45'),(10,'0.0204','16','97/200'),(13,'0.0112','249/10','49/100'),(16,'0.00009','189/5','61/125'),(69,'0.0145','541/25','22/45')]
res=[]
for i,bb,ell,y0 in chosen:
 k=data[i]; d=np.array(k['W']);P,_=whitening(d);l=float(F(ell));y=float(F(y0));J=integral(l,y,d)
 vl=[]
 for (kind,a),v in k['dual_sparse']:
  if kind=='rho':B=tensor(l*(1-a),l*a,d)[0]
  else:B=radial_launch(a,d)[0 if kind=='pt0' else 1]
  vl.append((v*np.linalg.norm(P.T@B@P),kind,a,v,B))
 vl.sort(key=lambda x:-x[0]);beta=float(F(bb));kept=[]
 for _,kind,a,v,B in vl:
  st=str(F(str(a)).limit_denominator(10**8));mu=str(F(str(v)).limit_denominator(10**14))
  kept.append([kind,st,mu]); J-=float(F(mu))*B
  low=float(np.linalg.eigvalsh(P.T@J@P)[0])
  if low>beta+max(1e-6,beta*1e-3):break
 print(i,len(kept),low,beta,flush=True)
 res.append(dict(name=i,widths=[str(F(str(q))) for q in d],ell=ell,yend=y0,beta=bb,dual=kept,diagnostic_eig=low))
json.dump(res,open('duals.json','w'),indent=2)
