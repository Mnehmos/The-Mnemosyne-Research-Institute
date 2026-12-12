import json
from audit import regional
cases=[(48.,4.,2.),(64.,4.,2.),(96.,4.,2.),(96.,4.,1.25),(96.,4.,1.),(96.,2.,2.)]
for R,L,u in cases:
    for n in (int(R*L*.65)+46,int(R*L*.88)+52):
        y=regional(R,L,n,u,int(R*L*1.25)+68,"global")
        print(json.dumps(y),flush=True)
