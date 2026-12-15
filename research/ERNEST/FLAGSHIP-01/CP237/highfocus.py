"""Repeat high-band trials on conservative .36 causal time with independent grids."""
from pathlib import Path
import json,numpy as np
from envelope import upper
from optimize import positive_fixed
from evolve import follow
from coupled import energy_audit
from compact_test import compact
def main():
 rows,v,rt=upper(36,36,[14,18],.004)
 U,V,E,g,k,aux,s0=rt
 result=[]
 for cap,(T,q) in v.items():
  n=len(q);c=np.r_[U[:,:n],V[:,:n]]@q/np.sqrt(2)
  for e in [12.,16.,19.5]:
   z,geo,inf=positive_fixed(c*np.sqrt(e),g,k,36,aux,e)
   out=dict(cap=cap,initial_E=e,window=float(T),constraint=inf)
   if z is not None:
    out['check']=energy_audit(z,geo,k,36)
    out['extrema']=compact(z,geo,k,36)
    cases=[(s0,.02,.36,1.6),(s0,.01,.36,1.6),(s0,.005,.36,1.6),(s0,.005,.36,1.7)]
    if out['extrema']:
     center=out['extrema'][0]['s']; w=min(1.75,center-.27)
     end=min(.38,(w-.44)/2.76)
     if end>.10:
      cases.extend([(center,.02,end,w),(center,.01,end,w),(center,.005,end,w)])
    out['evolution']=[]
    for s,dx,t,w in cases:
     a=follow(z,geo,k,36,s,dx,end=t,width=w)
     p=a['inward']['rays']
     print('HIGHFOCUS',cap,e,s,dx,t,w,max(r['peak'][2] for r in p),
        max(r['max_signed_dose']/(-r['init'][2]) for r in p),a['max_constraint'],a['inward']['slope_error'],flush=True)
     out['evolution'].append(a)
   result.append(out)
   Path('high_focus.json').write_text(json.dumps(result,indent=1)+'\n')
if __name__=='__main__':main()
