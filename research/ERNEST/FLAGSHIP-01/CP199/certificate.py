"""An exact sufficient log-bandwidth for a negative crossing prefix."""
from fractions import Fraction as F
from math import factorial
import json
D=9;pmax=F(22,7)
# e^(9/2)>64 using positive Taylor terms only.
elow=sum(F(9,2)**n/factorial(n) for n in range(9))
assert elow>64
integral=F(7,9)-F(73,36)/64
upper=F(1,2)-F(D)/(2*pmax**2)-2*integral/(pmax*D)
assert upper<F(-1,125)
print(json.dumps(dict(D=D,e_lower=str(elow),projected_integral_lower=str(integral),
   exact_upper_prefix_ratio=str(upper),decimal_upper=float(upper)),indent=2))
