"""Independent symbolic covariance check and exact 1+1-dimensional control."""
import csv
from pathlib import Path
import numpy as np
import sympy as s

# Two scalars, derivative coordinates B00,B11,B01 on the symmetric space.
F=s.symbols('m0:3')
L=s.Matrix(3,3,lambda i,j:s.Symbol('h%d%d'%tuple(sorted((i,j)))))
b=s.symbols('b0:3')
lag=(s.Matrix(F).T*s.Matrix(b))[0]+(s.Matrix(b).T*L*s.Matrix(b))[0]/2
zero=dict(zip(b,[0]*3))
eta=s.diag(1,-1)
E=s.Matrix(2,2,s.symbols('e0:4'))
delta=s.Matrix(2,2,s.symbols('d0:4'))
p=s.Matrix(s.symbols('p0:2'))
q=s.Matrix(s.symbols('q0:2'))
t=s.symbols('t')
def co(B):
    return dict(zip(b,[B[0,0],B[1,1],B[0,1]]))
def T(q,background):
    D=background*q
    v=s.Matrix([D[0]**2,D[1]**2,D[0]*D[1]])
    return 2*(s.Matrix(F).T*v)[0]
def P(p,background):
    # p is a contravariant vector; principal covector is metric-dual.
    a=s.Matrix(s.symbols('a0:2'))
    ep=background+t*a*p.T*eta
    diff=ep*eta*ep.T-background*eta*background.T
    linear=diff.applyfunc(lambda z:s.diff(z,t).subs(t,0))
    quadratic=diff.applyfunc(lambda z:s.diff(z,t,2).subs(t,0))
    d1=s.Matrix([linear[0,0],linear[1,1],linear[0,1]])
    d2=s.Matrix([quadratic[0,0],quadratic[1,1],quadratic[0,1]])
    V=(s.Matrix(F).T*d2)[0]+(d1.T*L*d1)[0]
    return s.hessian(V,a)/2

def C(p,q,E):
    D=E*q
    return (D.T*P(p,E)*D)[0]
norm=lambda p:(p.T*eta*p)[0]
assert s.expand(C(p,q,E)-C(q,p,E)-norm(p)*T(q,E)+norm(q)*T(p,E))==0
time=s.Matrix([1,0]); space=s.Matrix([0,1]); nulls=[time+space,time-space]
K=P(time,E); G=-P(space,E)
assert s.expand((E[:,0].T*G*E[:,0]+E[:,1].T*K*E[:,1])[0]-sum(T(n,E) for n in nulls)/2)==0
for n in nulls:
    assert s.expand(( (E*n).T*G*(E*n)+E[:,1].T*P(n,E)*E[:,1] )[0]-T(n,E))==0
# Concrete F=1/2(b0+b1)−5b2/4 + b0²/8 +5(b0−b1)b2/8.
weights=dict(zip(F,[s.Rational(1,2),s.Rational(1,2),-s.Rational(5,4)]))
weights.update({L[i,j]:{(0,0):s.Rational(1,4),(0,2):s.Rational(5,8),(1,2):-s.Rational(5,8)}.get(tuple(sorted((i,j))),0) for i in range(3) for j in range(3)})
c=s.symbols('c')
E=s.eye(2)
X=P(s.Matrix([c,1]),E).subs(weights).applyfunc(s.factor)
# Independently use a perturbation gradient directly in the scalar action.
eta0,eta1=s.symbols('eta0 eta1')
aa=s.Matrix([eta0,eta1])
ep=E+t*aa*s.Matrix([[c,-1]])
direct=s.expand(lag.subs(co(ep*eta*ep.T-eta),simultaneous=True).subs(weights)).coeff(t,2)
assert (s.hessian(direct,(eta0,eta1))-X).applyfunc(s.simplify)==s.zeros(2)
k=P(time,E).subs(weights)
g=-P(space,E).subs(weights)
assert k==s.diag(2,1) and g==s.eye(2)
st=[T(n,E).subs(weights) for n in nulls]
assert st==[-s.Rational(1,2),s.Rational(9,2)]
roots=sorted(float(r) for r in s.solve(X.det(),c))
assert max(map(abs,roots))>1
with Path(__file__).with_name('cp023_results.csv').open('w',newline='') as fh:
    w=csv.writer(fh);w.writerow(['quantity','value'])
    w.writerows([('Tplus',st[0]),('Tminus',st[1]),('K',k),('G',g),('symbol',X),('characteristic_roots',roots)])
print('Exact swap, opposite-null average, individual-null, and action-Hessian checks passed.')
print('Control: T+',st[0],'T-',st[1],'K',k,'G',g,'P(c)',X,'roots',roots)
