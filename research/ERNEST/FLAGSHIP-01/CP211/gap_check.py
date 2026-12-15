"""Exact rational audit of a sufficient core gap for plain p, not of the corrected phase."""
from fractions import Fraction as F
import json
# Use a dimensionless E/kΩ normalization. e>=A2 > 4D and E_h/(kΩ)<=L.
# p^2>=e(2*top+e); (E_h-E_l)^2<=(e+D)^2.
D=F(3,2)
A=4*D
L=F(16)
# For top>=D, E_l>=top-D and e>=A,
# p^2-(e+D)^2 >= 2*top*e-2*e*D-D^2. With top>=4D this
# is >= (3/2-1/16)*top*e; use the simpler >=top*e.
# At w=max, p0^2=e*(2*top+e)<= (L+1)*top*e.
# Delta/p <= sqrt(1-1/(L+1)); since p>=p0, the same holds off max.
records=[]
for t in [F(6),F(8),F(17),F(125)]:
 for x in [A,F(12),min((L-1)*t,F(50)),(L-1)*t]:
  assert t>=4*D and x>=4*D
  p0=x*(2*t+x)
  upper=(x+D)**2/p0
  assert upper <= 1-1/(L+1)
  records.append(dict(top=str(t),e=str(x),squared_ratio_upper=str(upper)))
print(json.dumps(dict(records=records,uniform_ratio_squared=str(1-1/(L+1))),indent=2))
