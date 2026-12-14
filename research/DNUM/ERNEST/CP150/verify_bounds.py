from fractions import Fraction as R
from math import sqrt
lo,hi=R(37,100),R(43,100)
Mmax,Rmax,mu_min=R(1001,1000),R(1,20),R(1,4)
q,h=R(4,5),R(1,10)
F=lambda r,m: 1-2*m/r+q*q/(r*r)
assert F(lo,Mmax)>(Rmax/mu_min)**2 and F(hi,R(1))<0
assert (Mmax*hi-q*q)/(hi**3)<-2
assert q*q/(2*hi**2)-3*h*h*hi*hi/2>0
assert -2*Rmax+2*R(3,1000)<0
r=.39
bo=(1-.5*.1**2*r**3-(.8**2+.25**2)/(2*r))/.25
f=float(F(R(39,100),R(1)))
w=.25*f/(bo+sqrt(bo*bo-f))
assert 0<w<float(Rmax)
print('Exact rational boundary signs plus numerical regular initial root; W0=',w)
