"""Distinguished-limit diagnostic, not nonlinear time evolution."""
import json,numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
from reproduce import edge
r=np.sqrt(3.)
sharp=json.load(open('cp105-sharp-reference.json'))
data=json.load(open('results.json'))['rows']
out=[]
for a in sharp:
    m=a['m'];b,p,phi,q=[a[f] for f in ['r_b','P','phi_b','q_b']]
    z=np.exp(-2*phi/r)
    V=3*m*m/8*(1-z)**2
    F=1.5*m*m/r*z*(1-z)
    H=(1-p*p)/b**2
    Dstar=.75*(H-q*q/3-2*V-2*F/r)
    u=brentq(lambda zeta:1.5*z*z*edge(zeta)[0]-Dstar,0.,1.)
    kernel=lambda y:-z*z*q*edge(y)[1]  # D_J=1.5 * edge, and d/dl = -(1/w)d/dzeta
    C=kernel(u)
    wtest=[x for x in data if x['m']==m][0]
    real=wtest['width']*wtest['minimum']['A4']
    assert abs(real/C-1)<.012
    wave=[.5*quad(lambda y: kernel(y)*max(t-abs(u-y),0.),0.,1.,
            points=[u,max(0.,u-t),min(1.,u+t)],epsabs=1e-11)[0] for t in [.05,.25,.5,1.,2.]]
    assert all(x>0 for x in wave)
    out.append(dict(m=m,zeta_limit=u,predicted_scaled_derivative=C,width_times_derivative=real,rescaled_acceleration=wave))
print(json.dumps(out,indent=2))
json.dump(out,open('edge_limit.json','w'),indent=2)
