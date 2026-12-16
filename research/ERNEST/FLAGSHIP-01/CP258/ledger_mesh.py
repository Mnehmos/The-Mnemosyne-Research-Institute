"""Separate sampling of the mass diagnostics from refinement of the solution."""
from diamond import *
a=.026;b=.025
cfg=cp_state(a,b,'spectral')
out=[]
for h,dx in [(.003125,.075),(.003125,.0375),(.003125,.01875),(.003125,.009375),
             (.00625,.01875),(.0015625,.01875)]:
 r,t=calc(h,a,b,cfg,audit_dx=dx)
 out.append(dict(h=h,diagnostic_dx=dx,mass_space=r['mass_space_residual_max'],mass_time=r['mass_time_residual_max'],
                 ray=r['incoming_du19'][2],constraint=r['max_both_closure']))
 print(json.dumps(out,indent=2),file=open('ledger_mesh.json','w'))
