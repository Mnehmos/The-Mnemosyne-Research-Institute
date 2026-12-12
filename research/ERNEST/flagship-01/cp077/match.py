"""Largest-radius matching dual; parameters from CP076 cross.json."""
import json
from pairing import caps
from relaxed_shell import frame,audit
R=2560.;zeta=.003;n=1772;nr=6;out=(2.,4.,8.,16.)
# Identical coefficients used in CP076 for ordinary exchange and Hartree.
y=[0.2638278487091313,0.,0.8188224628001374,0.3084498335058317,
   0.05120177543630677,0.21333975498003896]
mu=caps(.25,1,zeta)['mu_universal']
v=audit(frame(R,n,nr,out,mu,fixed_basis=True),zeta,fixed=y)
print(json.dumps(dict(prior_unpaired_cross_upper=2.4102548364882592,**v),indent=2))
