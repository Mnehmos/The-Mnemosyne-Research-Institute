# Separate infeasibility from a negative margin: zero objective with signed
# moment/density multipliers. If the certificate is negative, even the convex
# set of density matrices with the stipulated moments is empty at these nodes.
from pathlib import Path
import sys,json,numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent/'cp243'))
from method import make,op,block,E0,M
from scipy.linalg import svd
from bands import dual
def main():
 z,k,L,aux,_=make()
 _,c,g,j,_=min((r for r in z if r[3]),key=lambda r:r[3][0]['F']);s0=j[0]['s']
 d=json.load(open('cp243/resource.json'));mu=d['omega'];v=d['variance'];q=(v+mu**2)/mu
 s,w,A,B=aux;U,e,V=svd(block(s,w,k,A,B,g.sol(s)[0]),full_matrices=False,check_finite=False)
 groups=[('separated',(.18,.52),(2.80,5.50)),('intermediate_gap',(.18,.52),(1.25,5.50)),('high_only',None,(.60,7)),('broad',None,(.18,12))]
 rows=[]
 for name,a,b in groups:
  select=(e>=b[0])&(e<=b[1])
  if a:select|=(e>=a[0])&(e<=a[1])
  f=e[select]
  for width in [.12,.24,.48]:
   x=s0+np.linspace(-width/2,width/2,11)
   _,_,D,t,*_=op(c,g,k,L,U[:,select],V.T[:,select],np.sqrt(E0/(2*M*f)),x)
   mz=np.concatenate([D,np.diag(mu/f)[None],np.diag(f/q)[None]]);qz=np.r_[t,[1,1]]
   A0=np.zeros((len(f),len(f)))
   for tau in [0,.05]:
    ub,vec,cert=dual(A0,A0[None],mz,np.zeros(1),qz,np.r_[[tau]*len(t),[1e-9,1e-9]])
    rows.append(dict(family=name,width=width,relative_density_tolerance=tau,zero_objective_upper=float(ub),certificate=cert))
    print(name,width,tau,ub,flush=True)
 Path('feasible.json').write_text(json.dumps(rows,indent=2)+'\n')
if __name__=='__main__':main()
