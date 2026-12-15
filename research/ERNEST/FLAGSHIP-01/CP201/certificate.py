"""Rational certificate for the analytic three-dimensional negative subspace."""
from fractions import Fraction as Q
import json
# CP199 remainder norm <= 1/2. Three lowest sign basis eigenvalues are
# -D/(2*pi^2), -D/(6*pi^2), -D/(10*pi^2); add diagonal 1/2 and remainder norm.
D=100
pi2hi=Q(22,7)**2
bound=1-Q(D,10)/pi2hi
assert bound==-Q(3,242)<0
# Translation log(2), test v=-b(x)+3 b(x-log(2)).
weights=[-1+Q(3,2),-1+Q(3,4)]
assert weights==[Q(1,2),-Q(1,4)]
print(json.dumps(dict(log_band=D,largest_fast_form_bound=str(bound),linear_constraints=2,
 negative_subspace_dimension=3,outgoing_multipliers=list(map(str,weights))),indent=2))
