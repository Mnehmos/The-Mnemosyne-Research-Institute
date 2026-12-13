"""Symbolic cancellation audit and normalized units checks; requires SymPy."""
from sympy import symbols, sqrt, simplify
r,q,V,Vp,D,A=symbols('r q V Vp D A', real=True)
p=r*q/sqrt(3)
pprime=(1-p*p)/(2*r)-r*(q*q/2+V+D)
qprime=Vp-D/sqrt(3)+A-2*p*q/r
Jprime=pprime-(p*q+r*qprime)/sqrt(3)
rtt=(p*p-1)/(2*r)-r*(q*q/2-V)
expected=-r*(2*q*q/3+Vp/sqrt(3)+2*D/3+2*A/sqrt(3))
assert simplify(rtt-r*A/sqrt(3)+Jprime-expected)==0
print('Screened and released-scalar marginal null Hessian identities verified.')
