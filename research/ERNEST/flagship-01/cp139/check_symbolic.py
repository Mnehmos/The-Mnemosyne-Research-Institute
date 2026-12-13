"""Independent analytic next-step flat FLRW absolute benchmark."""
import sympy as s
t=s.symbols('t')
H=s.Function('H')(t)
a=s.Rational(11,360)
rho=6*a*H**4/(16*s.pi**2)
p=-a*(6*H**4+8*H**2*s.diff(H,t))/(16*s.pi**2)
trace=-24*a*H**2*(s.diff(H,t)+H**2)/(16*s.pi**2)
assert s.simplify(-rho+3*p-trace)==0
assert s.simplify(s.diff(rho,t)+3*H*(rho+p))==0
print('The conformal benchmark satisfies both trace and conservation exactly.')
