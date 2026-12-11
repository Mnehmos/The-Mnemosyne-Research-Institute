"""Differentiate published Alexander–Biswas Eq. (III.32), with SymPy."""
import sympy as s
d,e,m,mu = s.symbols('d e m mu', positive=True)
l = s.log(d/e)
v = m*d**2/4-(d**4/16+mu**2*d**2/2+d**2*(d**2/4-mu**2)*l)/(2*s.pi**2)
gap_rhs=(d**2/2+(d**2-2*mu**2)*l)/s.pi**2
assert s.simplify(s.diff(v,d)-d*(m-gap_rhs)/2)==0
assert s.simplify(s.diff(v,d,2).subs(m,gap_rhs)-(mu**2-d**2*(1+l))/s.pi**2)==0
assert s.simplify(-s.diff(v,mu)-mu*d**2*(1-2*l)/(2*s.pi**2))==0
assert s.simplify(s.diff(v,mu,2)-d**2*(2*l-1)/(2*s.pi**2))==0
F=lambda L: s.Rational(1,2)+1/(4*L)-1/(8*L**2)
# F>0 for L>=1/2: multiplying by 8 L^2 gives positive shifted coefficients.
x=s.symbols('x')
assert all(v>0 for v in s.Poly(s.cancel((8*x**2*F(x)).subs(x,x+s.Rational(1,2))),x).all_coeffs())
print("Exact checks passed: gap equation, curvature, number, strong-branch slope.")
