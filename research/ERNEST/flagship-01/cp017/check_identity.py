"""Symbolic pressure split and homogeneous Ward checks. Requires SymPy."""
import sympy as S
p,M,x,y,z,E,v,H,g,j,Uj=S.symbols('p M x y z E v H g j Uj',real=True)
ed=p*x+M*z+E
ydot=2*(M*x-p*z)
expr=p*(x+p/E)-p*p/E**2*ed-p*M/(2*E**2)*ydot
assert S.rem(S.together(expr).as_numer_denom()[0],E*E-p*p-M*M,E)==0
# Single-mode derivative under redshift and change in source:
dx,dy,dz=-2*M*y,ydot,2*p*y
de=-H*p*x+p*dx+v*z+M*dz+(-H*p*p+M*v)/E
assert S.simplify(de-(v*(z+M/E)-H*p*(x+p/E)))==0
# Common-mode fermion force cancels with canonical scalar's energy exchange.
J,P,rho=S.symbols('J P rho')
scalar=v*(-3*H*v-Uj-g*g*J)/g**2+Uj*v/g**2
fermion=v*J-3*H*(rho+P)
assert S.expand(scalar+fermion+3*H*(v*v/g**2+rho+P))==0
print('Pressure decomposition and FRW Ward identity verified.')
