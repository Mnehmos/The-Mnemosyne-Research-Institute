"""Independent homogeneous contracting reference for PG/Jordan marginal rates."""
from sphere import EOS
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import numpy as np,json
b=-1/np.sqrt(3);eos=EOS('switch',.05);n0=eos.n(.018);gamma=.00018/n0**(4/3)
def state(y):
 n=np.exp(y[0]);p=y[1];u=y[2];F=np.exp(-2*b*p);A=F**-.5
 nj=F**1.5*n;e=eos.rho(nj); eq=eos.p(e);h=gamma*nj**(4/3)
 rho=(e+3*h)/F**2;pres=(eq+h)/F**2
 V=3/8*(1-1/F)**2;Vp=(3*b/2)*(1/F-1)/F
 H=-np.sqrt(2/3*(rho+u*u/2+V))
 return H,Vp,rho-3*pres,A
def ode(t,y):
 H,Vp,tr,A=state(y)
 return [-3*H,y[2],-3*H*y[2]-Vp-b*tr,A]
sol=solve_ivp(ode,(0,.65),[np.log(n0),0,0,0],method='DOP853',rtol=3e-14,atol=1e-16,dense_output=True)
print('Exact roots at the outermost observed cell, not global first trapped sphere:')
for N in (1024,2048):
 R=8-4/N
 e=brentq(lambda t:1+R*state(sol.sol(t))[0],0,.65)
 j=brentq(lambda t:1+R*(state(sol.sol(t))[0]+b*sol.sol(t)[2]),0,.65)
 print(N,R,e,j,sol.sol(e)[3],sol.sol(j)[3])
