"""Exact outward enclosures for launch concentration in the CP256 real basis."""
from fractions import Fraction as F
from math import comb
from prior.exact import R,plus,times,atan,P

W=list(map(F,['.6','.8','1','1.5','2.3','3.5','5','8']))

def primitive(r,d,n):
    j=times(atan(r/d),R(1/d))
    for m in range(2,n+1):
        j=plus(R(r/(2*(m-1)*d*d*(r*r+d*d)**(m-1))),
               times(R(F(2*m-3,2*m-2)/(d*d)),j))
    return j

def massentry(r,a,b):
    # A=(x+a²), B=(x+b²), x=r²: rho(x)*x =
    # 24(a+b)x/(A²B²)+32x²(a-b)(b²-a²)/(A³B³).
    if a==b:
        j=plus(primitive(r,a,3),times(R(-a*a),primitive(r,a,4)))
        return times(R(96*a/r),j)
    delta=b*b-a*a
    # N(x)=24(a+b)xAB + 32(a-b)delta*x². At A=0,
    # shift x=-a²+v, AB=v(v+delta). Expand N(x)/B³ through v².
    result=(0,0)
    for d,e in [(a,b),(b,a)]:
        h=-d*d; z=e*e-d*d
        K=24*(d+e); L=32*(d-e)*z
        N=[L*h*h, K*h*z+2*L*h, K*(h+z)+L]
        for k in range(3):
            c=sum(N[k-j]*F((-1)**j*comb(j+2,2),1)/z**(3+j) for j in range(k+1))
            result=plus(result,times(R(c),primitive(r,d,3-k)))
    return times(R(2/r),result)

def mass_matrix(r,ds=W):
    return [[massentry(r,a,b) for b in ds] for a in ds]
