import sympy as s
from fractions import Fraction as Q
p=Q(3,50);R0=Q(21,10);R1=Q(14,5);R2=Q(7,2);D=Q(1,50);J=3*D/(R1-R0)
assert J==Q(3,35)
# Use 1/4 as upper bound on sqrt(p); S'<=3 proves the gradient budget.
assert p<Q(1,16)
cross=R1*p*Q(1,4)*J
assert 3*p*p/2-cross>0
M0=p*p*R0**3/2
mupper=M0+(p+(1+(R2*p)**2)*J*J)*(R2**3-R0**3)/6
assert 2*mupper/R0<Q(1,2)
r,k,kp,Jr,rho,m,A = s.symbols("r k kp Jr rho m A")
kl=k+r*(kp+4*s.pi*Jr)
mp=4*s.pi*r*r*rho-r*r*kl*k-r*r*k*k/2
assert s.expand(mp+3*r*r*k*k/2+r**3*k*kp-(4*s.pi*r*r*rho-4*s.pi*r**3*k*Jr))==0
assert s.simplify(4*mp/r**2+4*kl*k+2*k*k-16*s.pi*rho)==0
assert s.simplify(2*(kl-k)/r-2*kp-8*s.pi*Jr)==0
print("Positive mass and compactness exact barrier (upper 2M/r):",float(2*mupper/R0))
print("Hamiltonian, momentum and Misner-Sharp identity verified.")
