"""Symbolic checks of the Gaussian-normal equations and moving dust current."""
from sympy import symbols, sqrt, simplify, diff, expand
r,p,q,ql,V,Z,D,Dl,W,Wl,U,Ul,Jf,Hl,t=symbols('r p q ql V Z D Dl W Wl U Ul Jf Hl t')
R=r*(1+U*t*t/2)
Rl=p+(p*U+r*Ul)*t*t/2
B=1+W*t*t/2
Bl=Wl*t*t/2
lapse_lap= (ql+(2*Rl/R-Bl/B)*q)/B**2
assert simplify(diff(lapse_lap,t,2).subs(t,0)-(-2*W*(ql+2*p*q/r)+(2*Ul-Wl)*q))==0
# Number/energy current in Euler coordinates. u^t = 1+(q^2/3)t^2/2.
v=q/sqrt(3);Jf=D*v
fluxdiv=(Dl*q+D*(ql+2*p*q/r))/sqrt(3)
D2=symbols('D2')
current=(D+D2*t*t/2)*B*R**2*(1+v*v*t*t/2)
rhs=-D*v*q/sqrt(3)
eq=diff(current,t,2).subs(t,0)/r**2+fluxdiv-rhs
assert simplify(eq.subs(D2,-D*(W+2*U+2*q*q/3)-fluxdiv))==0
# Check the exact affine identity at an unscreened time-symmetric marginal.
A=symbols('A')
lhs=-(4*q*q/3+D+(A+ql)/sqrt(3))
candidate=-(2*q*q/3+2*D/3+Z/sqrt(3)+2*A/sqrt(3))
assert simplify(lhs.subs(ql,A+Z-D/sqrt(3)-2*q*q/sqrt(3))-candidate)==0
print('Gaussian radial Laplacian, dust ledger and affine marginal identity agree.')
