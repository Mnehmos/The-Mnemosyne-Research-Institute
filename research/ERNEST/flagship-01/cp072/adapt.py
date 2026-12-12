import json
import numpy as np
from carrier import make_base,optimize
hs=(1,2,4,8,12,16,24,32,48,64,96,136,160)
for R,n,nx in [(np.inf,190,16),(np.inf,240,20),(5200.,11650,14),(5200.,13900,16),(9600.,20900,14)]:
    y=optimize(make_base(R,4.,2.,.1,hs,n,nx))
    print(json.dumps(dict(run="adaptive",R=R if np.isfinite(R) else None,n=n,nx=nx,hs=hs,**y)),flush=True)
