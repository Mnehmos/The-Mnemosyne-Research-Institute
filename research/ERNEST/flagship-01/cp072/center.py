import json
from witness import witness
for R,hs in [(1800.,(1,2,4,8)),(5200.,(1,2,4,8,12,16,24,32))]:
    print(json.dumps(witness(R,hs,center=True)),flush=True)
