import json
import numpy as np
from caps import universal,kinematics
from relaxed_shell import frame,audit
def coefficients(m,zeta):
    c=universal(m)
    return zeta*c/(2*np.pi),c
if __name__=='__main__':
 for R,zeta,k in [(480.,.01,0),(480.,.01,1),(640.,.003,0),(640.,.003,1),
                  (1280.,.01,0),(1280.,.01,1),(2560.,.003,0),(2560.,.003,1),
                  (480.,.1,0),(480.,.1,1)]:
    n,nr=(int(.68*R)+32,6) if k==0 else (int(.77*R)+48,8)
    mu,f=coefficients(.25,zeta)
    out=audit(frame(R,n,nr,(2.,4.,8.,16.),mu),zeta)
    print(json.dumps(dict(mode='exchange_cap_all_flavors',ratio=f,binding_per_free_energy=mu/.25,**out)),flush=True)
