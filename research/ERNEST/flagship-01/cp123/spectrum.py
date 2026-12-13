import json
import numpy as np
import sympy as sy
from scipy.special import jv, gamma, roots_chebyu, hyp2f1
from scipy.integrate import quad

def weights(N):
    n=np.arange(N+1.,dtype=float)
    u=n+3
    return 2*u,(u*u*(u*u-1)**2*(u*u-4))/2880

c=[]
for r in (.03,.2,.5,.8,.93):
    t,w=roots_chebyu(384)
    w0=2/np.pi*w@np.power(1-2*r*t+r*r,-6)
    hyp=hyp2f1(6,5,2,r*r)
    resid=abs(w0/hyp-1)
    assert resid<2e-9
    E,a=weights(280)
    assert abs((a@r**(E-6))/hyp-1)<2e-9
    c.append([r,w0,hyp,resid])

r=sy.symbols('r')
u=sy.symbols('u',integer=True,positive=True)
num=0
for m in range(45):
    p=lambda k: sy.binomial(k+5,5) if k>=0 else 0
    num=p(m)**2-p(m-1)*p(m+1)
    assert num==sy.prod((m+j) for j in (1,2,2,3,3,4,4,5))*sy.Rational(1,2880)

def FT(E,T,R=11):
    z=E*T
    return T*np.sqrt(np.pi)*gamma(R+1)*np.power(2/z,R+.5)*jv(R+.5,z)

def response(N,T):
    E,a=weights(N)
    f=FT(E,T)
    e=(E*a)@(f*f)
    t=np.linspace(T,T+np.pi,4097)
    w=np.zeros_like(t)
    for i in range(0,len(E),128):
        g=slice(i,i+128)
        w-=2*np.sin(np.outer(t,E[g]))@(a[g]*f[g])
    i=np.argmin(w)
    return dict(energy_per_delta_squared=e,credit_per_delta=-w[i],time=t[i])

for E in (6,18,70):
    for T in (.4,1.,2.):
        check=quad(lambda x:(1-x*x)**11*np.cos(x*E*T),0,1,epsabs=3e-13)[0]*2*T
        assert abs(check-FT(E,T))<2e-13

sc={}
for T in (.5,1.,2.,4.):
    q={}
    for N in (0,64,128,256,512):
        q[N]=response(N,T)
    for x in ('energy_per_delta_squared','credit_per_delta'):
        assert abs(q[512][x]-q[256][x])<1e-6*max(1.,abs(q[512][x]))
    sc[T]=q
stat={}
for N in (0,8,32,128,512,2048):
    E,a=weights(N)
    # Exact remainder beyond the j=4 term of the geometric expansion.
    om=2.
    stat[N]=dict(static=sum(a/E),sub5=sum(2*a*om**10/(E**9*(E*E-om*om))),
                 normalized_static=(sum(a/E)*46080/N**8 if N else None))
assert abs(stat[2048]['normalized_static']-1)<.02
assert abs(stat[2048]['sub5']-stat[512]['sub5'])<1e-6
print(json.dumps(dict(angular=c,static=stat,compact_pulse=sc),indent=2))
