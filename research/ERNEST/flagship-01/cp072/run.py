import json,sys
import numpy as np
from carrier import make_base, optimize,dual
for hs in [(1,2,4,8),(1,2,4,8,12,16),(1,2,4,8,12,16,24,32)]:
 for n,nx in [(88,14),(152,21)]:
    B=make_base(np.inf,4.,2.,.1,hs,n,nx)
    y=optimize(B)
    print(json.dumps(dict(run='limit',hs=hs,n=n,nx=nx,**y)),flush=True)
if len(sys.argv)>1 and sys.argv[1]=='limit':sys.exit()
for R in [64.,96.,192.,384.,768.,1200.,1600.,2400.]:
    n=int(R*4*.67)+80
    hs=(1,2,4,8)
    a=make_base(R,4.,2.,.1,hs,n,16)
    b=optimize(a)
    print(json.dumps(dict(run='finite',R=R,hs=hs,n=n,nx=16,**b)),flush=True)
for R in (768.,1200.,1600.,2400.):
    n=int(R*4*.64)+65;hs=(1,2,4,8,12,16,24,32)
    a=make_base(R,4.,2.,.1,hs,n,16)
    print(json.dumps(dict(run='finite_wide',R=R,hs=hs,n=n,nx=16,**optimize(a))),flush=True)
