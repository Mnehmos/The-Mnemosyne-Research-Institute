import json
from carrier import optimize,make_base
checks=[(1,2,4,8,12,16,24,32),(1,2,4,8,12,16,24,32,48,64,96,136,160)]
for h in checks:
    R=5200.
    for n,nx in [(11650,14),(13900,16)]:
        b=make_base(R,4.,2.,0.,h,n,nx)
        b["RHS"][0]=1/R
        print(json.dumps(dict(R=R,n=n,nx=nx,hs=h,**optimize(b))),flush=True)
