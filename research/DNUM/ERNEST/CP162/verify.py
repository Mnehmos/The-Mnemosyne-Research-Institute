import sympy as s
from fractions import Fraction as Q
r=s.symbols('r',positive=True); K=s.symbols('k',real=True)
pi=s.sqrt(3*(1+K**2))
M=(1+K**2)*r**3/2
assert s.simplify(s.diff(M,r)-r*r*pi*pi/2)==0
assert s.simplify(1-2*M/r+r*r*K*K-(1-r*r))==0
h=s.symbols('h',positive=True); g=s.sqrt(1+h*h)-h
assert s.simplify(1/(1+g*g)-(1+h/s.sqrt(1+h*h))/2)==0
b=s.sqrt(3)/3
assert s.simplify(((1+h*h+h*s.sqrt(1+h*h))/2).subs(h,b))==1
# Independent rational margin on the initial global compactness:
# tan(.05)<.051, following from sin x <= x and cos x >= 1-x²/2.
x=Q(1,20);hb=Q(51,1000);R=Q(19,20)
assert x/(1-x*x/2)<hb
assert (1+hb*hb)*R*R<Q(91,100)
# Verify exact stiff-scalar Friedmann and field equations in conformal time.
eta,eta0=s.symbols('eta eta0',real=True)
a=s.sqrt(s.sin(2*eta)/s.sin(2*eta0))
dpsi=-s.sqrt(3)/s.sin(2*eta)
assert s.trigsimp((3*((s.diff(a,eta)/a)**2+1)-dpsi**2)*s.sin(2*eta)**2)==0
assert s.simplify(s.diff(a*a*dpsi,eta))==0
print('Constraint mass, positive-curvature threshold, compactness certificate, and stiff FLRW equations verified.')
