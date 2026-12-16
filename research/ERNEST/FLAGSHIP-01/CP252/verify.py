from fractions import Fraction as Q
from math import factorial
x=Q(13,20)
s=x-x**3/factorial(3)+x**5/factorial(5)
c=1-x*x/2+x**4/factorial(4)-x**6/factorial(6)
assert s<Q(606,1000) and s/c<Q(77,100)
# 14 terms of atanh(1/3), with geometric bound on omitted series.
log2_bound=2*sum(Q(1,3)**(2*k+1)/(2*k+1) for k in range(14))+2*Q(1,3)**29/(29*(1-Q(1,9)))
assert log2_bound<Q(694,1000)
assert 400*Q(77,100)**4*Q(22,7)/32<16
assert 1-Q(1,5)*Q(11,5)>Q(748,1000)**2
assert Q(77,100)/2/Q(748,1000)*log2_bound<Q(36,100)
q=Q(606,1000)**2+(1-Q(606,1000)**2)*Q(36,100)**2
assert q<Q(671,1000)**2
assert (1-Q(671,1000))/2>=Q(1645,10000)
print('Exact rational norm-floor certificate passed.')
