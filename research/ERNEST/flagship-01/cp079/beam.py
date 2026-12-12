import json
import numpy as np
from scipy.special import roots_legendre
from box import synth,spectral,observables,add,scale
a=synth('resonant',+1);b=synth('resonant',-1);zeta=.01;g=3*np.pi*zeta/2
d=[h@u for (e,h),u in zip(a['H'],a['d'])]
seed=add(a['d'],scale(d,-g/(2*float(a['ee'][0]))))
seed=scale(seed,1/np.sqrt(sum(np.vdot(y,y).real for y in seed)))
H=spectral(a,g)
x,w=roots_legendre(100)
rows=[]
for T in (.20,1.,2.):
    z=dict(T=T)
    for B,k in ((a,'forward'),(b,'opposite')):
        z[k]=float((w/2)@np.array([observables(B,H,seed,t*T)[1] for t in x]))
    rows.append(z)
print(json.dumps(rows,indent=2))
