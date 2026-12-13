"""Exact vacuum PG ray control and continuum algebra cross-checks."""
import numpy as np,json
from scipy.integrate import solve_ivp
rng=np.random.default_rng(109122)
E,Rho,Pv, S, v=[],[],[],[],[]
rho=rng.uniform(.001,2.,5000);p=rng.uniform(0,1,5000)*rho; vel=rng.uniform(-.8,.8,5000)
r=rng.uniform(.05,2,5000);z=rng.uniform(.03,2,5000)
D=(rho+p)/(1-vel*vel)
E=D-p;P=D*vel*vel+p;S=D*vel
l=r*S/z; Kr=r*E/z-z/(2*r)
dtz=r*(E+P-(1+z*z)*S/z)
for pm in (-1,1):
    calc=-dtz-(pm-z)**2*l
    exact=-(rho+p)*r*(1-pm*vel)**2/(1-vel**2)
    np.testing.assert_allclose(calc,exact,atol=7e-14,rtol=1e-13)
np.testing.assert_allclose(P*Kr+2*p*z/r-l*S,r*rho*p/z+z/(2*r)*(4*p-P),atol=3e-13,rtol=5e-13)
np.testing.assert_allclose(S*Kr-E*l,-S*z/(2*r),atol=3e-13,rtol=5e-13)
M=.50; out=[]
for r0,s in ((2.1,1),(1.0,1),(.92,1),(1.24,-1)):
    y0=s-np.sqrt(2*M/r0)
    def rhs(t,Z):
        r=Z[0];v=np.sqrt(2*M/r)
        return [s-v,-v/(2*r)]
    a=solve_ivp(rhs,(0.,.38),[r0,0.],rtol=4e-13,atol=4e-15)
    R=a.y[0];Z=np.exp(a.y[1])*(s-np.sqrt(2*M/R))
    err=max(abs(Z-y0))
    assert err<1e-12
    out.append(dict(r0=r0,sign=s,r_end=R[-1],Y_start=y0,max_affine_closure=err))
print(json.dumps(out,indent=2))
