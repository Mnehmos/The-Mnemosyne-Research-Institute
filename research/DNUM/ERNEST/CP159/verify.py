import sympy as s
x=s.symbols("x",real=True)
q=x**3*(10-15*x+6*x*x)
assert s.integrate(q,(x,0,1))==s.Rational(1,2)
assert s.integrate(q*q,(x,0,1))==s.Rational(181,462)
for a,v in [(0,0),(1,1)]:
 assert q.subs(x,a)==v and s.diff(q,x).subs(x,a)==0 and s.diff(q,x,2).subs(x,a)==0
a,c=s.symbols('a c',real=True)
X=s.symbols('X',real=True);p=-X+(X-s.Rational(1,2))**2
A=s.diff(p,X).subs(X,s.Rational(1,2)); K=(s.diff(p,X)+2*X*s.diff(p,X,2)).subs(X,s.Rational(1,2))
assert (A,K)==(-1,1)
r=s.Function('r')(x)
assert s.simplify(s.diff(s.diff(r,x)/r,x)+(s.diff(r,x)/r)**2-s.diff(r,x,2)/r)==0
# Check steepest reachable expansion profile under the negative-stress cap.
y=s.sqrt(c)*s.tanh(s.sqrt(c)*x+a)
assert s.simplify(s.diff(y,x)-c+y*y)==0
print('Endpoint interpolation, radius logarithmic identity, cap comparison solution and scalar principal counter-control verified.')
