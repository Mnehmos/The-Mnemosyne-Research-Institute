"""Where the finite fourth-order subtraction resides as m decreases."""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import quad_vec
from run import jets,ct,geo
def evaluate(m,t,xlo,xhi):
    a,*aj=jets(t);mi=m*np.r_[a,aj]
    MM=mi[0]
    def f(x):
        k=x*MM;w=np.hypot(k,MM)
        _,_,A,B=ct(k,*mi)
        return k*k*MM/(np.pi**2*a**4)*np.array([w*A,k/3*(k/w*A+MM/w*B)])
    return quad_vec(f,xlo,xhi,epsabs=1e-13,epsrel=2e-10)[0]
all=[]
for t in [0.,.25,.6]:
    a,*aj=jets(t)
    full=np.array(geo(*(np.r_[a,aj])))/(np.pi**2*a**4)
    for m in [.25,.04,.006,.002]:
        dat={}
        for z in [.5,1.,2.,5.,10.,100.]:
            dat[str(z)]=evaluate(m,t,0,z).tolist()
        physical=.08
        retained=evaluate(m,t,physical/m,np.inf)
        tot=evaluate(m,t,0,np.inf)
        assert np.max(abs(tot-full))<2e-12
        all.append(dict(t=t,m=m,full=full.tolist(),scaled_bands=dat,
                        fixed_physical_k_floor=physical,retained=retained.tolist(),
                        signed_pressure_fraction=float(retained[1]/full[1])))
Path('band.json').write_text(json.dumps(all,indent=2)+'\n')
for z in all:
    if z["t"]==.25:print(z['m'],z['full'],z['retained'],z['signed_pressure_fraction'])
