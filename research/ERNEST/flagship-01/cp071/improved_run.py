import json
from audit import regional
cases=[(48.,4.,2.),(64.,4.,2.),(96.,4.,2.),(96.,4.,1.25),(96.,4.,1.),(128.,4.,2.),(160.,4.,2.),(192.,4.,2.)]
for R,L,u in cases:
    mode="integrated"
    for n,nr in [(int(R*L*.65)+46,int(R*L*1.12)+64),(int(R*L*.88)+52,int(R*L*1.38)+72)]:
        y=regional(R,L,n,u,nr,mode)
        print(json.dumps(y),flush=True)
