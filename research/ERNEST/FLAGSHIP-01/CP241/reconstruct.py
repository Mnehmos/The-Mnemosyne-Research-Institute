import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent/'original237'))
import numpy as np
from scipy.linalg import svd,eigh
from optimize import base_env,positive_fixed,matrices,mat_int,H,M
from cp236 import block,G
from compact_test import compact
from coupled import mode,energy_audit
def make():
 L=36
 p,geo,k,aux,ref,center=base_env(L,36)
 s,w,A,B=aux
 U,E,Vh=svd(block(s,w,k,A,B,geo.sol(s)[0]),full_matrices=False,check_finite=False)
 U,E,V=U[:,::-1],E[::-1],Vh.T[:,::-1]
 keep=(E>=.6)&(E<=10)
 u,e,v=U[:,keep],E[keep],V[:,keep]
 t=np.linspace(0,.52,521)[:101]
 mat,R=matrices(center-t,k,L,geo,u,v,e,t,-1)
 W=np.sqrt(M*e)
 N=H(mat_int(t,-4*np.pi*G*R[:,None,None]*mat,np.ones(len(t)))/W[:,None]/W)
 val,vec=eigh(N,subset_by_index=[len(e)-2,len(e)-1])
 z=np.r_[u,v]@(vec[:,-1]/W)/np.sqrt(2)
 out=[]
 for phase in [np.pi,np.pi/2,-np.pi/2]:
  c,h,m=positive_fixed(mode(p/np.sqrt(ref['total_energy']),z,.25,phase)*np.sqrt(19.5),geo,k,L,aux,19.5)
  extrema=compact(c,h,k,L) if c is not None else []
  out.append((phase,c,h,extrema,m))
 return out,k,L,aux,dict(eigs=val.tolist(),witness_modes=len(e),parent_energy=ref['total_energy'])
if __name__=='__main__':
 x,k,L,aux,info=make()
 print(info,flush=True)
 for phase,c,h,ex,m in x:print(phase,repr(ex[:1]),m,flush=True)
