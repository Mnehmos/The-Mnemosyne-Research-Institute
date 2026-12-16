"""Alternate scheme: project the two center algebraic regularity identities each RK stage."""
import numpy as np,json
from pathlib import Path
import evolve as e
base_rhs=e.rhs
def enforce(H,dx):
 H=H.copy()
 rx=(-H[0,2]+8*H[0,1]).real/(6*dx)
 px=(-H[2,2]+8*H[2,1]).real/(6*dx)
 H[1,0]=np.log(rx);H[3,0]=px/rx
 return H
def regular(H,dx,g,scheme,ret=False):
 H=enforce(H,dx)
 out=base_rhs(H,dx,g,0.,ret=ret)
 return out
def advance(H,dt,dx,g,sc):
 H=enforce(H,dx)
 a=regular(H,dx,g,sc);b=regular(H+dt*a/2,dx,g,sc);c=regular(H+dt*b/2,dx,g,sc);d=regular(H+dt*c,dx,g,sc)
 return enforce(H+dt/6*(a+2*b+2*c+d),dx)
e.rhs=regular;e.step=advance
if __name__=='__main__':
 z=[]
 weak=e.construction(20,60,.01,.05,.025)
 for a,b in [((.025,4,.05,0.,10.,-1.,True),None),((.0125,4,.05,0.,10.,-1.,True),None),
             ((.025,4,.05,.025,10.,-1.,False),weak),((.0125,4,.05,.025,10.,-1.,False),weak),((.00625,4,.05,.025,10.,-1.,False),weak)]:
  r=e.one(*a,init=b);z.append(r);print({k:u for k,u in r.items() if k!='rows'},flush=True)
  Path('center_control.json').write_text(json.dumps(z,indent=2)+'\n')
