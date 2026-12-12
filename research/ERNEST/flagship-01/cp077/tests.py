import json
import numpy as np
from pairing import caps
from relaxed_shell import frame,audit
if __name__=='__main__':
 for R,zeta,k in [(480.,.01,0),(480.,.01,1),(640.,.003,0),(640.,.003,1),
                  (1280.,.01,0),(1280.,.01,1),(2560.,.003,0),(2560.,.003,1),
                  (480.,.1,0),(480.,.1,1)]:
    n,nr=(int(.68*R)+32,6) if k==0 else (int(.77*R)+48,8)
    p=caps(.25,1,zeta)
    mu=p['mu_universal']
    z=audit(frame(R,n,nr,(2.,4.,8.,16.),mu),zeta)
    print(json.dumps(dict(mode='paired_cap_all_flavors',fraction=p['universal_frac'],binding_per_free_energy=mu/.25,**z)),flush=True)
