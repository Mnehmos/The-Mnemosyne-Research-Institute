from fractions import Fraction as F
from math import factorial
x=F(13,20)
# Sine upper/cosine lower via alternating Taylor; pi<22/7.
sin_hi=x-x**3/6+x**5/120
cos_lo=1-x*x/2+x**4/24-x**6/720
assert sin_hi/cos_lo<F(77,100)
m2=400*F(77,100)**4*F(22,7)/32
assert m2<16
lo,hi=F(162,100),F(170,100)
Wmax=(lo-1)*(2-lo)
Bmax=1/lo+(3-2*lo)/Wmax**2
assert Bmax<-F(370,100)
assert 1-F(4,10)/lo>F(86,100)**2
assert F(3,8)+2*F(86,100)*Bmax<-F(59,10)
assert -2*F(86,100)*Bmax>F(636,100)
assert -1+F(59,20)>0
print('Exact rational uniform sign and affine-gain certificate passed.')
