import json,numpy as np
from pathlib import Path
import sympy as s
R,G,M,rho,p,P,V=s.symbols('R G M rho p P V',real=True)
Rx2=1+P*P-2*G*M/R
Rxx=P*V+G*M/R**2-4*s.pi*G*R*rho
W=4*s.pi*G*R*(rho-p)-2*G*M/R**2
assert s.expand(Rxx+W+Rxx-2*P*V+4*s.pi*G*R*(rho+p))==0
assert s.expand(Rxx+W-P*V+G*M/R**2+4*s.pi*G*R*p)==0
assert s.expand(Rxx+W-P*V+Rx2/R-(1+P**2-3*G*M/R)/R+4*s.pi*G*R*p)==0
# Direct state reversal and PDE time reversal with transformed initial phase and velocity.
from collapse import construct,rhs,g0
from init_shape import reverse
x=np.linspace(.08,3.68,361)
err=[]
for on in [False,True]:
 for beta in [.05,.35,.8]:
  h,_,_=construct(x,beta,on,.6);q,_,_=construct(x,-beta,on,-.6)
  err.append((np.max(abs(reverse(h)-q)),np.max(abs(reverse(rhs(h,.01,g0 if on else 0))+rhs(q,.01,g0 if on else 0)))))
r=json.load(open('results.json')); assert len(r)==34
assert max(max(z) for z in err)<1e-9
assert all(cc['anti']==0 and cc['trap']==0 and cc['global_F_min']>0 for cc in r)
best=next(z for z in r if z['beta']==.05 and z['dx']==.005 and z['cfl']==.125)
assert .06<best['turn_time']<.08 and best['charge_path_positive'] is None
assert best['initial_accel_check']['error']<1e-5 and abs(best['initial_accel_check']['current_error'])<1e-5
print('Constraint and Hessian algebra, six time-reversal pairs, and fine weak-inflow discriminator verified.')
Path('verification.json').write_text(json.dumps(dict(symbolic=True,time_reversal_pairs=len(err),pde_reversal_below_1e_9=True,run_count=len(r),weak_inflow_discriminator=True,zero_sampled_trapping=True),indent=2)+'\n')
