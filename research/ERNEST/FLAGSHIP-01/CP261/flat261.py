import numpy as np,json,sys
from pathlib import Path
import scipy.integrate as si, scipy.optimize as so
sys.path.insert(0,str(Path(__file__).parent/'cp257'))
import explore253 as e
W=np.array([.6,.8,1,1.5,2.3,3.5,5,8.])
C=np.array(next(x['coeffs']for x in json.load(open(Path(__file__).parent/'witness_inputs.json')) if x['ell']=='3'),float)
def modes(x,t,CF=C):
 return np.einsum('ij,j...->i...',CF,np.array([e.fa(d,x,t)for d in W]))
def stress(x,t,CF=C):
 return np.array([e.stress(a,x)for a in modes(x,t,CF)]).sum(0)
def source(l,t,sg=-1,CF=C):
 r=l+sg*t
 if r==0:return 0.
 return r*stress(r,t,CF)[-2 if sg<0 else -1]
def budget(l,t,sg=-1,CF=C):
 return si.quad(lambda s:source(l,s,sg,CF),0,t,epsabs=1e-12,epsrel=2e-11,limit=300)[0]
def audit(l=3):
 t=np.linspace(.001,l,351); I=[budget(l,q)for q in t]
 zeros=[float(so.brentq(lambda z:budget(l,z),a,b,xtol=5e-14))for a,b,A,B in zip(t,t[1:],I,I[1:])if A*B<0]
 R=[]
 for i in range(len(t)-1):
  if source(l,t[i])*source(l,t[i+1])<0:
   x=so.brentq(lambda z:source(l,z),t[i],t[i+1],xtol=5e-14)
   R.append([float(x),float(budget(l,x))])
 return dict(ell=l,I=[(q,budget(l,q))for q in (.75,.875,.9,1.,1.1,1.2,1.3,1.35,l)],outputs=[(q,budget(l,q,+1))for q in (.9,1.35)],
             zero=zeros,extrema=R)
if __name__=='__main__':
 A=[audit(x)for x in (2.95,3,3.05)]
 print(json.dumps(A,indent=2));json.dump(A,open('flat.json','w'),sort_keys=True,indent=2)
