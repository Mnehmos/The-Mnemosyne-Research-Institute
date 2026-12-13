import json,itertools,sympy as S
import numpy as np
from scipy.optimize import minimize
t,r,th,ph,kappa=S.symbols('t r theta phi kappa', real=True)
v=S.Function('v')(t,r)
coords=(t,r,th,ph)
g=S.Matrix([[-1+v*v,-v,0,0],[-v,1,0,0],[0,0,r*r,0],[0,0,0,r*r*S.sin(th)**2]])
inv=S.simplify(g.inv())
def sim(a):return S.simplify(S.trigsimp(a))
G={}
for a,b,c in itertools.product(range(4),repeat=3):
 G[a,b,c]=sim(sum(inv[a,i]*(S.diff(g[i,b],coords[c])+S.diff(g[i,c],coords[b])-S.diff(g[b,c],coords[i])) for i in range(4))/2)
Ric=S.Matrix(4,4,lambda i,j:sim(sum(S.diff(G[a,i,j],coords[a])-S.diff(G[a,i,a],coords[j])+sum(G[a,a,b]*G[b,i,j]-G[a,j,b]*G[b,i,a] for b in range(4)) for a in range(4))))
Ein=Ric-g*sim(S.trace(inv*Ric))/2
n=S.Matrix([1,v,0,0]);s=S.Matrix([0,1,0,0]);ell=n-s
rho=sim((n.T*Ein*n)[0]);j=-sim((n.T*Ein*s)[0]);p=sim((s.T*Ein*s)[0])
assert rho==v*(2*r*S.diff(v,r)+v)/r**2 and j==0
assert sim(p+rho+2*S.diff(v,t)/r)==0
assert sim((ell.T*Ein*ell)[0]+2*S.diff(v,t)/r)==0
xx=2*r/(1+r*r);vv=(1+kappa*t)*xx
rep={v:1,S.diff(v,r):0,S.diff(v,t):kappa,r:1}
assert sim(rho.subs(rep,simultaneous=True))==1
assert sim(p.subs(rep,simultaneous=True))==-1-2*kappa
for name,obj,limits in [('Frobenius',lambda v:(v[0]-v[3])**2+v[1]**2+2*v[2]**2, None),
                        ('max',lambda v:v[4],True)]:
 def f(x):return np.array([x[0]+x[2]-1, -x[0]-x[1]-2*x[2],x[3]])
 cons=[dict(type='eq',fun=lambda x:f(x)[0]),dict(type='ineq',fun=lambda x:f(x)[1:])]
 if limits: cons += [dict(type='ineq',fun=lambda x:np.r_[x[4]-abs(x[0]-x[3]),x[4]-abs(x[1]),x[4]-abs(x[2])])]
 y=minimize(obj,[1.4,-.7,-.4,1.4,.7],constraints=cons,method='SLSQP',options={'ftol':1e-12})
 assert y.success
 assert abs(y.fun-(2/3 if not limits else .5))<1e-9
print(json.dumps(dict(PG=[str(rho),str(j),str(p)],at_touch=['1','0','-1-2*kappa'],
 analytic={'floor_max_over_q':.5,'floor_F_over_q':np.sqrt(2/3)},
 samples=[dict(kappa=v, rho=1, j=0,p=-1-2*v, incoming=-2*v) for v in (.01,.05,.2,1.)]),indent=2))
