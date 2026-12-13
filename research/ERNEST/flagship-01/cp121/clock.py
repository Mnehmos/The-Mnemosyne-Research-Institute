import json,math
import numpy as np
from scipy.integrate import quad,solve_ivp
from spectral import Bround

def dwell(d,delt):
    eta=(1-2*delt)/(1-delt)
    def f(z):
        t=np.log1p(-z*z)
        return 2*z/np.sqrt(np.expm1(-2*eta*t)) if z else math.sqrt(2/eta)
    return quad(f,0,np.sqrt(d),epsabs=1e-14,epsrel=1e-13)[0]
def ode(d,delta):
    eta=(1-2*delta)/(1-delta)
    def fun(t,x):
        a,w=x
        return (w,-eta*(1+w*w)/a)
    def stop(t,x):return x[0]-(1-d)
    stop.terminal=True
    q=solve_ivp(fun,(0,4.),[1.,0.],rtol=1e-12,atol=1e-13,events=stop,method='DOP853')
    return q.t_events[0][0]
if __name__=='__main__':
    a=[]
    for z in [0.,.01,.05,.09]:
        D=Bround*z
        for d in [.01,.1,.2,.5]:
            bound=dwell(d,D); direct=ode(d,D)
            assert abs(bound-direct)<1e-10
            if z==0:assert abs(bound-math.sqrt(2*d-d*d))<1e-14
            a.append(dict(zeta_terminal=z,dfraction=d,delta=D,eta=(1-2*D)/(1-D),
                          dwell_bound=bound,independent_ode=direct,simple_bound=math.sqrt(2*d*(1-D)/(1-2*D))))
    print(json.dumps(a,indent=2))
