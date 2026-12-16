"""Rational counterexample to a local spectral-floor claim, NOT Einstein data."""
from fractions import Fraction as F
from pathlib import Path
import json, math
out=[]
for unit in ('2/5','41/100','414/1000','4142/10000','41421/100000'):
 t=F(unit)
 a=2*t/(1+t*t); b=(1-t*t)/(1+t*t)
 assert a*a+b*b==1 and 0<a<b
 # In the orthonormal basis psi=(a,b), v=(-b,a), let H=[[2,1],[1,4]].
 # Sylvester for H-I: first leading minor 1, determinant 2 > 0.
 H_minus_h_minors=[1,2]
 extra=(-b,a)
 Hpsi=(2*a+extra[0],2*b+extra[1])
 mu=a*Hpsi[0]+b*Hpsi[1]
 var=sum((u-mu*v)**2 for u,v in zip(Hpsi,(a,b)))
 loc=Hpsi[0]/a
 fraction=a*a; bound=var/(var+(mu-1)**2)
 assert mu==2 and var==1 and loc<1 and fraction<bound==F(1,2)
 out.append(dict(slope_parameter=unit,psi=[str(a),str(b)],global_mean=str(mu),global_variance=str(var),local_omega=str(loc),localized_fraction_exact=str(fraction),localized_fraction=float(fraction),bound=str(bound)))
Path('exact_control.json').write_text(json.dumps(dict(shifted_H_positive_minors=H_minus_h_minors,examples=out),indent=2)+'\n')
