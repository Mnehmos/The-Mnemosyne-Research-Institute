"""CP144 dimensionless dispersive response: direct angular tower vs zeta expansion."""
import json
import numpy as np
from scipy.integrate import quad
from scipy.special import beta,zeta

def t_series(q,M=850):
    m=np.arange(3,M)
    return float(sum(beta(m,1.5)*zeta(2*m-3)*q**m))

def tower(q,N=64):
    def shell(n):
        # Set u=1-v^2 to expose the threshold endpoint.
        return quad(lambda v: 2*v*v*(1-v*v)**2/(1-q*(1-v*v)/n**2),
                    0,1,epsabs=3e-13,epsrel=3e-13)[0]/n**3
    tail=beta(3,1.5)*(zeta(3)-sum(n**-3 for n in range(1,N+1)))
    return q**3*(sum(shell(n) for n in range(1,N+1))+tail)

if __name__=="__main__":
    pts=[-.9,-.1,.01,.2,.5,.9,.97,.999,.9999,.999999]
    rows=[]
    for q in pts:
        s=tower(q,256)
        if abs(q)<=.97:
            assert abs(s-t_series(q))<2e-11
        rows.append(dict(q=q,S=s,S_coarse=tower(q,48),
            chi_b4=(q/36-s/2)/np.pi**2))
    edge=tower(1,512)
    cusp=(edge-tower(.999999,512))/np.sqrt(1-.999999)
    safe=1/(1/(36*np.pi)+edge/(2*np.pi))
    conservative=1/(1/(36*np.pi)+(16/15)*zeta(3)/(2*np.pi))
    assert abs(cusp-np.pi)<.016
    assert edge<16/15*zeta(3)
    assert abs(beta(3,1.5)-16/105)<1e-14
    print(json.dumps(dict(rows=rows,threshold_S=edge,cusp=cusp,
      complex_disk_safe_g=safe,closed_form_conservative_g=conservative,
      slow_codec=-zeta(3)/(840*np.pi**2)),indent=2))
