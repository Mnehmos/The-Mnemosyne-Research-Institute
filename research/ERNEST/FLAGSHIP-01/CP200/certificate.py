"""Exact rational sign certificate, conditional only on the analytic inequalities."""
from fractions import Fraction as Q
import json
pilo,pihi=Q(3),Q(22,7)
assert pihi*pihi<Q(10)
L=14
up=Q(1,2)-L/(2*Q(10))+1/(2*pilo)
assert up==-Q(1,30)
print(json.dumps(dict(log_band=L,pi_lower=str(pilo),pi_squared_upper="10",smoothed_carrier_strict_upper=str(up)),indent=2))
