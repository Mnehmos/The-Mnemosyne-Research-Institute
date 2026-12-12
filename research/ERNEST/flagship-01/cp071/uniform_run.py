import json
from audit import regional
for R in (64.,96.,160.):
    print(json.dumps(regional(R,4.,int(4*R*.73)+48,2.,int(5*R)+64,'uniform')),flush=True)
