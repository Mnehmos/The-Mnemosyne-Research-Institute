"""Geometric cell/gap stress inside (not only near the ends of) the forbidden interval."""
import json,numpy as np
from scipy.optimize import brentq
from scipy.special import lambertw
om=1/np.sqrt(27.);x0=3-2*np.log(2.)
def shape(x):
 a=lambertw(np.exp(x/2-1)).real
 return np.sqrt(a/(1+a))/(2*(1+a))
out=[]
for k in (128,512,4096,2**22,2**32):
 for rho in (.33*np.sqrt(k),np.sqrt(k)):
  E=k*om-rho;mu=(1+rho)**(1/3);ell=1/np.sqrt(k*mu)
  L,R=(brentq(lambda x:k*shape(x)-E,-35,x0),brentq(lambda x:k*shape(x)-E,x0,60))
  x=np.linspace(L,R,801);v=k*shape(x);q=np.maximum(0.,k*om-v);mu_cell=(1+q)**(1/3)
  Z=1+np.minimum(x-L,R-x)/ell
  mismatch=E-v
  slope_bound=np.max(abs(mismatch)/mu/Z); scale_bound=np.max(mu/mu_cell/np.sqrt(Z))
  min_gap=np.inf;min_center=np.inf;max_loss=0.;min_analytic_ratio=np.inf
  for J in (8.,32.,128.,1e8):
   dlt=J*mu_cell;Eh=v+dlt
   p=np.sqrt((Eh+v)*dlt);d=Eh-E
   g=(2*E*dlt-mismatch**2)/(p+abs(d))
   scale=k*dlt/p
   min_gap=min(min_gap,float(np.min(g/scale)))
   min_center=min(min_center,float((g/scale)[400]))
   lower=(2*E/k-rho*rho/(k*dlt))/(2+rho/np.sqrt(2*E*dlt))
   assert np.all(lower>0) and np.all(g/scale+1e-10>=lower)
   min_analytic_ratio=min(min_analytic_ratio,float(np.min(lower)))
   max_loss=max(max_loss,float(np.max((1+d/mu)/(Z*(1+dlt/mu)))))
  assert slope_bound<2 and scale_bound<3 and max_loss<3
  if k>=4096:assert min_gap>.10
  out.append(dict(k=k,rho=float(rho),samples=len(x),max_distance_in_halo_units=float(Z.max()),
         max_mismatch_scaled=float(slope_bound),max_local_scale_scaled=float(scale_bound),
         min_gap_scaled=min_gap,min_analytic_lower=min_analytic_ratio,min_midgap_scaled=min_center,max_energy_translation_loss=max_loss))
print(json.dumps(out,indent=2))
