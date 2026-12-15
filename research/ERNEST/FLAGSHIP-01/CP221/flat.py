"""Independent exactly soluble Bessel check of the regular/wall exponents."""
import json,numpy as np
from scipy.special import spherical_jn as j,spherical_yn as y
R=4.2;R1=1.23*R
E=np.array([.018,.0045,.001125,.00028125,.0000703125,.000017578125])
out=[]
for k in (1,2,4):
 x=R1*E
 reg=np.sqrt(2)*x*np.hypot(j(k-1,x),j(k,x))
 # Normalize the real coefficient vector to sqrt(2) incoming flux convention.
 A=-y(k-1,R*E);B=j(k-1,R*E)
 s=np.hypot(A,B);A/=s;B/=s
 assert np.max(abs(A*j(k-1,R*E)+B*y(k-1,R*E)))<1e-14
 wall=np.sqrt(2)*x*np.hypot(A*j(k-1,x)+B*y(k-1,x),A*j(k,x)+B*y(k,x))
 r=np.diff(np.log(reg))/np.diff(np.log(E));w=np.diff(np.log(wall))/np.diff(np.log(E))
 assert abs(r[-1]-k)<1e-6 and abs(w[-1]-(k-1))<1e-6
 out.append(dict(k=k,regular=r.tolist(),wall=w.tolist()))
print(json.dumps(out,indent=2))
