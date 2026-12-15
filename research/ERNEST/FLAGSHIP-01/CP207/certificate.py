"""Exact M=1 barrier-curvature and rescaling coefficients."""
from fractions import Fraction as F
import json
r=F(3); f=1-2/r
v=r**(-2)-2*r**(-3); vr=-2*r**(-3)+6*r**(-4); vrr=6*r**(-4)-24*r**(-5)
assert v==F(1,27) and vr==0 and f*f*vrr==F(-2,729)
assert -F(1,2)*f*f*vrr*27==F(1,27)
# (ell^2 * coefficient of (x-x0)^2 times ell^2), with ell^2=27/k
assert F(27)**2/729==1
print(json.dumps(dict(F_peak=str(v),dF_dr=str(vr),d2F_dx2=str(f*f*vrr),unit_scaled_quadratic=True)))
