"""Independent radial Parseval and four-by-four stress checks of factor 2."""
import json
import numpy as np
from scipy.special import roots_legendre,spherical_jn as j
from scipy.integrate import simpson
from source_cp065 import checkstress

def normalization():
    n=256;x,w=roots_legendre(n);p=2*(x+1);w*=2;E=np.hypot(1,p)
    A=np.sqrt((1+1/E)/2);B=np.sqrt((1-1/E)/2)
    b=np.exp(-.8/p-.8/(4-p))
    F=np.vstack([b*np.cos(2.9*p), .9*b*np.sin(1.6*p)])
    F/=np.sqrt(np.sum(F*F*w))
    F*=np.sqrt(w)
    # One per magnetic state => pair has norm 2, not one.
    F*=np.sqrt(2)
    def eval(r,der=False):
        r=np.atleast_1d(r)
        xx=np.outer(r,p)
        Z=p*np.sqrt(w)/(2*np.pi)
        f,o=F
        if der:Z=Z*p
        return np.array([j(0,xx,der)@(Z*A*f),j(1,xx,der)@(Z*A*o),
                         j(0,xx,der)@(Z*B*o),j(1,xx,der)@(Z*B*f)]).T
    vols=[]
    for cap in (40.,70.,100.):
        rr=np.linspace(0.,cap,4001)
        v=eval(rr);dens=np.sum(v*v,axis=1)
        per_column=4*np.pi*simpson(rr*rr*dens,x=rr);vols.append(per_column)
    assert abs(vols[-1]-1)<2e-8
    err=0.
    for r in np.geomspace(.07,32.,100):
        v,vp=eval(r)[0],eval(r,True)[0];a,b,c,d=v
        T0=checkstress(v*[1,1j,1,1j],vp*[1,1j,1,1j],[0,0,1.],r,0.)[2]
        Q=2*(a*a+b*b-c*c-d*d)+4*(a*d+b*c)/r
        err=max(err,abs(T0[0,0]-T0[3,3]-Q),abs(T0[0,3]))
    assert err<2e-13
    return dict(caps=[40,70,100],per_column_spatial_norm=vols,pair_spectral_norm=float(np.sum(F*F)),radial_stress_Ward_max_abs=err,stress_cases=100)
if __name__=='__main__':print(json.dumps(normalization(),indent=2))
