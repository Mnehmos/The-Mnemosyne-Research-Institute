import json,numpy as np
from pathlib import Path
from evolve261 import *
out=[]
for h in (.00625,.003125,.0015625):
 q,trace=calc(.1,.025,'unprojected',h)
 out.append(q)
 np.savetxt(f'unprojected_{len(out)}.csv',trace,fmt='%.14e',delimiter=',',header='t,I_in_per_alpha2,dU_in,ledger_in,U_in,U_out,dU_out,dU_equalR_in,U_equalR_in,min_rho,Fmin')
 print(q['h'],q['incoming_delta_09'][1],q['incoming_delta_final'][1],q['max_ledger'],q['launch']['local_DEC_min'],q['min_rho_late'],q['post_gain_zero'],flush=True)
 Path('unprojected.json').write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')
summary=[]
for mode,L,dx in [('unprojected',32,.0125),('spectral',32,.0125),('spectral',48,.02),('spectral_project',32,.0125)]:
 ra,f,diag=prep(.1,.025,mode,L=L,dx=dx)
 x=np.linspace(.055,7.7,7646); r=ra(x)
 if f is None:
  u=.1*m.exact(x,0).real; a=u[:,:2];b=u[:,2:]
 else:a,b=f(x),f(x,1)
 rr,pr,pt,fl,*_=d.stress(d.c_real(a),d.c_real(b),r,np.zeros_like(r))
 D=rr-np.maximum(abs(pr),abs(pt));j=np.argmin(D)
 summary.append(dict(mode=mode,L=L,dx=dx,r=float(r[j]),x=float(x[j]),rho=float(rr[j]),pr=float(pr[j]),p_t=float(pt[j]),DEC=float(D[j]),nneg=int(sum(D<0)),
   xnegative=[float(min(x[D<0])),float(max(x[D<0]))]if np.any(D<0)else None))
 print(summary[-1],flush=True)
Path('init_audit.json').write_text(json.dumps(summary,sort_keys=True,indent=2)+'\n')
