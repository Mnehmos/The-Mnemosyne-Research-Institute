import json
import numpy as np
import sympy as sy
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
def band(N):
    u=np.arange(N+1.)+3
    E=2*u
    A=u*u*(u*u-1)**2*(u*u-4)/2880
    C=np.sqrt(2*A/E**3)
    return E,A,C

def simulation(N,tol,target=.5):
    E,A,C=band(N)
    G_over_a2=.01*target**2/(E[-1]-4.5)**2
    lam0=6*G_over_a2/np.pi
    R=3*np.pi/(4*G_over_a2)
    m=len(E)
    def local(y):
        x,v=y[:2]; ylag=y[2:2+m]; p=y[2+m:]
        lam=lam0/x**2
        e=np.sum((p*p+(E*ylag)**2)*.5)
        w=-np.sum(E**2*C*ylag)
        return x,v,ylag,p,lam,e,w
    def ode(t,y):
        x,v,lag,p,l,e,w=local(y)
        return np.r_[v,.5-x-l*w/(R*x),p+2*C*l*v/x,-E**2*lag]
    def stop(t,y): return y[0]-target
    stop.terminal,stop.direction=True,-1
    y0=np.r_[1.,0.,np.zeros(2*m)]
    sol=solve_ivp(ode,(0,2),y0,rtol=tol,atol=tol*1e-3,events=stop,dense_output=True,max_step=.04,method="DOP853")
    assert sol.success and len(sol.t_events[0])==1
    t=sol.t_events[0][0]; yy=sol.sol(np.linspace(0,t,801))
    dat=np.array([[x,v,l,e,w] for x,v,_,_,l,e,w in map(local,yy.T)])
    x,v,l,e,w=dat.T
    err=max(abs(v*v+x*x-x-e/R))
    assert err<max(8e-12,20*tol)
    assert max(v[1:])<0 and min(e)>=0
    return dict(N=N,max_individual_terminal_zeta=G_over_a2*(E[-1]-4.5)**2/target**2,
        time=float(t),advance_vs_dust=float(np.pi/2-t),constraint=float(err),end_e_over_R=float(e[-1]/R),
        end_2lambda_w_over_R=float(2*l[-1]*w[-1]/R),min_w=float(min(w)),max_e_over_R=float(max(e)/R))

results={}
for N in (0,2,5,11,23):
    results[N]=[simulation(N,tol) for tol in (2e-9,2e-11,2e-13)]
    assert abs(results[N][-1]['time']-results[N][-2]['time'])<1e-11
# Independent response from convolution at the unperturbed closed dust trajectory.
pd=[]
for t in (0.1,.5,1.,np.pi/2):
    vals=[]
    for E in (6,10,24,52):
        ldot=lambda t:2*np.tan(t/2)/np.cos(t/2)**4
        direct=quad(lambda s:ldot(s)*np.cos(E*(t-s)),0,t,epsabs=1e-12)[0]
        lddot=lambda t:(1+5*np.tan(t/2)**2)/np.cos(t/2)**4
        other=quad(lambda s:lddot(s)*np.sin(E*(t-s))/E,0,t,epsabs=1e-12)[0]
        assert abs(direct-other)<2e-12 and direct>=0
        vals.append(direct)
    pd.append([t,vals])
x=sy.symbols('x',positive=True)
P=sum(x**j for j in range(5))
assert sy.expand(sy.diff(x**5/P,x)*P**2).cancel().expand()==sum((5-j)*x**(j+4) for j in range(5))
raw={}
for eps in (1e-4,1e-6,1e-8,1e-10):
    rr=brentq(lambda x:x**5/sum(x**j for j in range(5))-eps,0,1)
    assert abs(rr-rr*rr+eps*(rr-rr**-4))<2e-10
    raw[eps]=[rr,rr/eps**.2]
print(json.dumps(dict(coupled=results,prescribed_dust_response=pd,unmatched_static_roots=raw),indent=2))
