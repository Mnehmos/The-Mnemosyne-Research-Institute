"""Decompose lost apparent reversal into changed launch slack versus frozen stress."""
from pathlib import Path
import json,numpy as np
from scipy.integrate import cumulative_simpson
from scipy.linalg import svd
from cp236 import block,G
from envelope import upper
from optimize import exact_src,positive_fixed
from compact_test import compact

def diag(c,geo,k,L,aux,launch):
 s,w,A,B=aux
 U,E,V0=svd(block(s,w,k,A,B,geo.sol(s)[0]),full_matrices=False,check_finite=False)
 a,b=np.split(c,2); V=V0.T
 q=(U.T@a+V.T@b)/np.sqrt(2)
 residual=float(np.linalg.norm(U.T@a-V.T@b)**2/(2*np.linalg.norm(c)**2))
 assert residual<1e-12
 rows=[]
 for s0 in launch:
  t=np.linspace(0,.36,361);x=s0-t;R,v=geo.sol(x)
  tau=exact_src(t,x,k,L,geo,U,V,E,q,-1)
  j=cumulative_simpson(-4*np.pi*G*R*tau,x=t,initial=0)
  rows.append(dict(launch=float(s0),R=float(R[0]),initial_V=float(v[0]),max_dose=float(j.max()),t_max=float(t[np.argmax(j)]),
   best_linearized_slope=float(j.max()-v[0]),ratio=float(j.max()/v[0]),neg_frac=residual))
 return rows
def main():
 L=36;rows,ws,r=upper(L,36,[18],.004)
 U,V,E,g,k,aux,s0=r;T,q=ws[18];n=len(q)
 c=np.r_[U[:,:n],V[:,:n]]@q/np.sqrt(2)
 old=diag(c*np.sqrt(19.5),g,k,L,aux,[s0])
 z,h,f=positive_fixed(c*np.sqrt(19.5),g,k,L,aux,19.5)
 assert z is not None
 q=compact(z,h,k,L)[0]
 new=diag(z,h,k,L,aux,[s0,q['s']])
 result=dict(window=float(T),old=old,new=new,at_new_compact=q,projection=f)
 print(result,flush=True)
 Path('transfer.json').write_text(json.dumps(result,indent=1)+'\n')
if __name__=='__main__':main()
