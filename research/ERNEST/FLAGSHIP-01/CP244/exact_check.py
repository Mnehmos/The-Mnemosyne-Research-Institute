from fractions import Fraction as F
from pathlib import Path
import json
re,im=F(4,5),F(3,5)
n=(1+re*re+im*im)/2
J=re;Q=im
assert n==1 and J*J+Q*Q==n*n and Q<F(7,10)<n
# A scalar quantum probability derivation is not used to construct data.
# Check an independent two-node cost inequality on rational inputs:
h=[F(1,4),F(3,10)]; c=[F(1),F(2)]; H=[F(1,5),F(11,20)]
# At these two sample sites, a=Re(c*H) gives local frequencies .2 and .275, both below h.
w=F(3,5); nlist=[x*x for x in c]; m_weights=[F(4,5),F(15,4)]
lhs=sum(m*(w-r)**2 for m,r in zip(m_weights,h));rhs=sum((a-w*x)**2 for x,a in zip(c,H));assert lhs<rhs
# Independently compare the geometry-only variable-threshold local lower cost
# to the conservative max-threshold counterpart for this toy.
assert lhs>=sum(m*(w-max(h))**2 for m in m_weights)
Path('exact_control.json').write_text(json.dumps(dict(unit_number_current=str(n),radial_current=str(J),angular_bilinear=str(Q),scoped_fake_gate_required_Q=str(F(7,10)),toy_weighted_cost=str(lhs),toy_action_supply=str(rhs)),indent=2)+'\n')
