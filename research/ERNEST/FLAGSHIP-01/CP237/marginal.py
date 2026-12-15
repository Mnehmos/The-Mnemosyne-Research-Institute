"""Near-marginal initially untrapped mixture with analytic local focusing check."""
from pathlib import Path
import json,numpy as np
from optimize import base_env,positive_fixed
from compact_test import compact
from evolve import follow
from coupled import mode
def main():
 L=36; p,g,k,aux,ref,s0=base_env(L,36); z=np.load('witnesses.npz')['0.6_10_0.1']
 p=p/np.sqrt(ref['total_energy'])
 out=[]
 for phase in [np.pi,np.pi/2,-np.pi/2]:
  c,h,info=positive_fixed(mode(p,z,.25,phase)*np.sqrt(19.5),g,k,L,aux,19.5)
  row=dict(phase=phase,info=info)
  if c is not None:
   C=compact(c,h,k,L); s=C[0]['s']
   row.update(extrema=C,follow=[follow(c,h,k,L,s,d,end=.36,width=w) for d,w in [(.02,1.6),(.01,1.6),(.005,1.6),(.005,1.75)]])
   q=row['follow'][-1]
   print(phase,C[0],q['max_constraint'],[(x['offset'],x['roots'][0][:4] if x['roots'] else None) for x in q['outward']['rays']],flush=True)
  out.append(row)
  Path('marginal.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':main()
