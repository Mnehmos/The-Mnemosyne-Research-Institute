"""Independent finite-difference curvature and both local margins."""
from pathlib import Path
import json
import numpy as np
exec(Path("run.py").read_text().rsplit('\nans=[]\nfor step,nn,end',1)[0])
out=[]
for nn,h in [(80,.02),(116,.005),(172,.002)]:
    pts=np.array([R-2*h,R-h,R,R+h,R+2*h])
    tab,_,_=profile(pts,nn)
    fl=tab[:,0]+tab[:,2]
    de=(fl[0]-8*fl[1]+8*fl[3]-fl[4])/(12*h)
    ro,pr,j=tab[2,:3]
    out.append(dict(h=h,nn=nn,curvature=2/R**2+8*np.pi*z*R*de,X=(ro+j)/d['q'],Y=(-pr-j)/d['q']))
assert max(i['curvature'] for i in out)<-.015
Path('local.json').write_text(json.dumps(out,indent=2)+'\n')
print(out)
