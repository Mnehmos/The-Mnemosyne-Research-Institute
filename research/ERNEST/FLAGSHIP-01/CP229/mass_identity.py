"""Independent symbolic sign/elapsed-time audit of the standard mass-law corollary."""
import sympy as s
R,m,p,U,M,t=s.symbols('R m p U M t', positive=True)
F=1-2*m/R
assert s.expand(s.diff(F,R)*U+s.diff(F,m)*(-4*s.pi*p*R**2*U)-2*U*(m/R**2+4*s.pi*p*R))==0
# On R=2M sin^2(t), t in (0,pi/2), substitute into the upper-bound integral.
rr=2*M*s.sin(t)**2
f=s.trigsimp((2*M/rr)-1)
assert s.simplify(f-s.cot(t)**2)==0
assert s.simplify(s.diff(rr,t)*s.tan(t)-4*M*s.sin(t)**2)==0
assert s.integrate(4*M*s.sin(t)**2,(t,0,s.pi/2))==s.pi*M
print('Mass-balance identity and pi*m_H proper-time comparison verified exactly.')
