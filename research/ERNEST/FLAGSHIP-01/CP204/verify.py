"""Sample non-asymptotic relative modulus/slope errors and exact stress matrices."""
import json
import numpy as np
from scipy.special import spherical_jn,spherical_yn
from verify203 import positive,run,r0,T
from parent202 import m

def main():
 rows=[];rmin=r0-T
 for k in (16,32,64,128,512,2048,8192):
  L=k*(k+1)
  for name,delta in (("fixed05",.05),("fixed15",.15),("fixed30",.30),("shrinking",k**(-.2)),("outside_proof",k**(-2/3))):
   s=delta+(1-delta)*np.r_[0.,np.geomspace(.00001,.95,34)]
   rho=1-s
   z=np.sqrt(L/rho)
   p=z/rmin
   w,d=positive(k,p,rmin)
   winf=1./np.sqrt(s); dinf=-rho/s**1.5
   exact=z*z*(spherical_jn(k,z)**2+spherical_yn(k,z)**2)
   err=max(abs(exact/w-1))
   dw=np.max((winf-w)*L*s**3/(rho*rho*winf))
   dd=np.max((d-dinf)*L*s**3.5/(rho*rho*winf))
   limit=rho/(np.sqrt(s)*(1+np.sqrt(s)))
   actual=1/w-1-d/(w*w)
   gap=np.sqrt(s)*p-m*m/(2*p)
   assert err<1e-9 and np.all(w<=winf*(1+1e-12))
   assert max(abs(actual/limit-1)*L*s**3)<30, (k,name,actual/limit)
   rows.append(dict(k=k,test=name,delta=delta,L_delta_cubed=L*delta**3,relative_modulus_error=float(err),
        scaled_w_budget=float(dw),scaled_D_budget=float(dd),
        slope_ratio_range=[float(min(actual/limit)),float(max(actual/limit))],
        gap_floor_min=float(min(gap))))
  # Independent finite-gate matrix check both rays; not continuum proof.
 rows2=[]
 for k in (16,32,64,128):
  for delta in (.05,.15,.3,k**(-.2)):
   A=np.sqrt(k*(k+1)/(1-delta))/(rmin*k)
   nt=220+int(.4*8*A*k)
   h=run(k,A,8,12,nt); f=run(k,A,8,20,2*nt)
   err=max(abs(x["floor"]-y["floor"]) for x,y in zip(h,f))
   assert err<2e-9 and all(row["gap"]>0 for row in f)
   rows2.append(dict(k=k,delta=delta,rows=f,floor_refinement=err))
 print(json.dumps(dict(symbol_trials=rows,finite_gate_trials=rows2),indent=2))
if __name__=='__main__': main()
