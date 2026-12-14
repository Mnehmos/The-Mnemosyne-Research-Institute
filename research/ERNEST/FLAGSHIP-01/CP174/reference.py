import numpy as np, json
from numpy.polynomial.legendre import leggauss
M=.75
x,w=leggauss(128)
def one(k):
 p=(x+1)*k/2
 dmu=4*np.pi/(2*np.pi)**3*w*k/2*p*p/(2*np.hypot(M,p))
 h=np.exp(1-1/(1-(p/k)**2))
 Z=dmu@(h*h)
 I=dmu@h/np.sqrt(Z);L=dmu@(h*np.hypot(M,p))/np.sqrt(Z)
 return dict(kappa=k,reference_integral=I,scalar_null_origin=2*L**2,scalar_null_rel_integral_sq=2*(L/I)**2)
if __name__== "__main__":
 r=[one(k) for k in [.01,.02,.06,.10]]
 assert abs(r[0]['scalar_null_rel_integral_sq']/(2*M*M)-1)<.0001
 json.dump(r,open('reference_result.json','w'),indent=2)
 print(r)
