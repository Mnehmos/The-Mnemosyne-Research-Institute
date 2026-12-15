"""Reconstruct high-band frozen equality witnesses before any dynamical claim."""
import json,numpy as np
from pathlib import Path
from scipy.linalg import svd
from scipy.optimize import minimize_scalar
from cp236 import G,basis,block,bq,derv,turning_for,quadrature,spec
from optimize import M,base_env
from design import anchor
from dual import sym
def project(g,s,w,k,A,B,c):
 return spec(block(s,w,k,A,B,g.sol(s)[0]),c)
def main():
 L=36.; z,g,k0,aux,ref,s0=base_env(L,36);s0=anchor(z,g,k0,L)['s'];E=ref['total_energy']
 k=np.arange(1,int(np.floor(168*L/np.pi))+1)*np.pi/L
 s,w=quadrature(L,.046)
 A,B=basis(s,k,L)
 U,e,VT=svd(block(s,w,k,A,B,g.sol(s)[0]),full_matrices=False,check_finite=False)
 U,e,V=U[:,::-1],e[::-1],VT.T[:,::-1]
 R,v=g.sol(s0);F=v*v;target=(1-F)/(8*np.pi*G*R*R*E)
 a,b,ap,bp=[z[0] for z in basis([s0],k,L,True)]
 results=[]
 for cap in [112,124,160]:
  active=(e>=.34)&(e<=cap)
  q0=np.sqrt(2*M*e[active])
  u,v=U[:,active]/q0,V[:,active]/q0
  d=np.stack((a@u,b@v,ap@u,bp@v))
  J,H=np.linalg.qr(d.T,mode='reduced'); U0,V0,U1,V1=H.T
  Q=4*sym(U0,V0); D=-4*(sym(V0,U1)-sym(U0,V1))/R**2+2*Q/R**3
  def fn(m):
   e,v=np.linalg.eigh(Q-m*D)
   return e[-1]+m*target,v[:,-1]
  sol=minimize_scalar(lambda m:fn(m)[0],bracket=(-1.,1.),options={'xtol':2e-12})
  u0,qsmall=fn(sol.x)
  c=np.r_[u,v]@(J@qsmall)*np.sqrt(E)
  dens=float(E*(qsmall@D@qsmall))
  y=dict(cap=cap,positive_E=float(E),rho_target=float(E*target),rho_frozen=dens,
    rounded_lambda=float(u0*E*8*np.pi*G/(R*(1-F))),s0=float(s0),mode_n=int(active.sum()))
  y['attempts']=[]
  for sc in [1.,.9,.75]:
   for h in [.006,.003]:
    ell=np.linspace(1e-4,4.8,int(np.ceil(4.8/h))+1)
    # If the full slice is not solved this alone cannot certify a globally regular data set.
    B0,Q0=bq(*derv(k,L,c,ell))
    geo,inf=turning_for(float(ell[-1]),ell,B0,Q0,sc,max_step=h*1.7)
    diagnose={}
    if not inf['turn']:
     q=anchor(sc*c,geo,k,float(ell[-1]))
     diagnose.update(q)
    y['attempts'].append(dict(scale=sc,stress_spacing=h,geometry=inf,compact=diagnose))
    print('UV',cap,y['rounded_lambda'],sc,h,inf['turn'],inf['s_end'],inf['min_F'],diagnose.get('s'),diagnose.get('Lambda'),flush=True)
  results.append(y)
  Path('uv_candidate.json').write_text(json.dumps(results,indent=1)+'\n')
if __name__=='__main__':main()
