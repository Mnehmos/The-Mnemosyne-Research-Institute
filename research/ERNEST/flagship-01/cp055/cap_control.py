"""Independent scalar central lapse scale from radial density, with peak refinement."""
import csv,numpy as np
from scipy.integrate import simpson
from scipy.optimize import minimize_scalar
from probe import Driver
def once(name,dr):
    D=Driver(name);W=D.W
    r=np.linspace(1e-5,4*W+.1,2*int(np.ceil((4*W+.1)/(2*dr)))+1)
    def face(t):
        A,P=D.field(t+r);B,Q=D.field(t-r)
        dt=(P-Q)/r
        dx=(P+Q-(A-B)/r)/r
        return 4*np.pi*simpson(r*(dt*dt+dx*dx),x=r)
    t=np.linspace(-3*W,3*W,1121);v=np.array([face(e) for e in t])
    i=np.argmax(v); s=minimize_scalar(lambda x:-face(x),bounds=(t[i-1],t[i+1]),method='bounded',options={'xatol':1e-10})
    assert -s.fun>D.energy/W
    return name,dr,float(t[i]),float(v[i]),float(s.x),float(-s.fun),D.energy/W
with open('cap_control.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow('shape dr sample_t sample_peak opt_t opt_peak far_tail_ceiling'.split())
    for n in ['bump','winner']:
        for h in [.02,.008,.003]:
            x=once(n,h);w.writerow(x);f.flush()
