"""Frozen-energy-and-density support relaxation as cutoff is increased."""
import json,numpy as np
from pathlib import Path
from scipy.linalg import svd
from cp236 import G,basis,block,setup
from optimize import base_env
from design import anchor
from sweep import extremizer
from dual import endpoint
def main():
 L=36.; c,g,k,aux,ref,s0=base_env(L,36);loc=anchor(c,g,k,L)['s'];E=ref['total_energy']
 # A larger basis reuses exactly the original reconstructed metric; no self-consistency claim.
 s,w,kh,A,B,_=setup(L,68.)
 U,e,V0=svd(block(s,w,kh,A,B,g.sol(s)[0]),full_matrices=False,check_finite=False)
 U,e,V=U[:,::-1],e[::-1],V0.T[:,::-1]
 import dual
 def basis_reuse(_,geo,k,L,aux,cut):
  from optimize import M
  ok=(e>=.34)&(e<=cut)
  return np.r_[U[:,ok],V[:,ok]]/np.sqrt(2*M*e[ok]),None,e[ok]
 dual.eig=basis_reuse
 radii=[loc-.40,loc-.20,loc,loc+.20,loc+.40]
 out=[]
 for ss in radii:
  for f in [3,6,12,18,24,30,36,48,64]:
   j=endpoint(None,g,kh,L,(s,w,A,B),ss,f,E)
   # rho target at rows away from the actual minimum is hypothetical on this geometry.
   j['is_actual_stationary']=bool(ss==loc)
   out.append(j)
   print(ss,f,j.get('Lambda_upper_at_E'),j.get('numerical_gap'),flush=True)
 Path('spectrum.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':main()
