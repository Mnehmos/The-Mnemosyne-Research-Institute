import json,sys
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline,CubicHermiteSpline,BPoly
from scipy.integrate import solve_ivp
from scipy.special import roots_legendre,spherical_jn,expit
from scipy.optimize import brentq
Z=np.array([[0.,1.],[-1.,0.]])
sx=np.array([[0.,1.],[1.,0.]])
Ar=1j*Z
q=1/(8*np.pi*.01*50.**2)
jet=np.load('jet_profiles.npz');rr=jet['radius']
Us=BPoly.from_derivatives(rr,np.stack([jet['U'],jet['Ur'],jet['Urr']],axis=1).tolist())
Ut=CubicHermiteSpline(rr,jet['Ut'],jet['Utr'])
L1=CubicHermiteSpline(rr,jet['Lt'],jet['Ltr'])
L2=CubicSpline(rr,jet['logLtt'])
def step(x):
    if np.ndim(x)==0 and (x<=0 or x>=1): return float(x>=1)
    z=np.clip(x,1e-8,1-1e-8)
    return expit(1/(1-z)-1/z)
def nodes(l,R,K):
    a=np.arange(max(.2,l),R*K+.24,.22); v=spherical_jn(l,a)
    r=[brentq(lambda x:spherical_jn(l,x),a[j],a[j+1],xtol=2e-12)/R
       for j in np.flatnonzero(v[1:]*v[:-1]<0)]
    return np.array([x for x in r if x<K])
def obs(G):
    DC=G[2:4,:2];EC=G[4:6,:2]
    return np.array([np.trace(EC).real,np.trace(Z@DC).real,
                     .5*np.trace(-1j*DC+Ar@EC).real])
