"""Exact eigen-optimum for every sampled frozen signed prefix; box and bandwidth controls."""
import numpy as np,json
from pathlib import Path
from scipy.linalg import eigh,svd
from scipy.integrate import simpson
from cp236 import block,G
from optimize import base_env, matrices, exact_src, M,H,positive_fixed
from evolve import follow
def upper(L,kmax,caps,dt=.004):
 c,geo,k,aux,ref,s0=base_env(L,kmax)
 s,w,A,B=aux
 C=block(s,w,k,A,B,geo.sol(s)[0])
 U,e,Vh=svd(C,full_matrices=False,check_finite=False)
 u,e,v=U[:,::-1],e[::-1],Vh.T[:,::-1]
 active=(e>=.6)&(e<=max(caps))
 u,e,v=u[:,active],e[active],v[:,active]
 t=np.arange(round(.52/dt)+1)*dt
 r0,z0=geo.sol(s0);acc=np.zeros((len(e),len(e)),complex)
 hist={cap:[] for cap in caps}; vv={}
 W=np.sqrt(M*e);WW=W[:,None]*W
 total_t=0.
 def integr(T):
  Q,R=matrices(s0-T,k,L,geo,u,v,e,T,-1)
  return -4*np.pi*G*R[:,None,None]*Q/WW
 top={cap:-np.inf for cap in caps}
 first=integr(t[:1])[0]
 for j in range(1,len(t),12):
  ts=t[j:j+12]; mid=(np.r_[t[j-1],ts[:-1]]+ts)/2
  step=integr(ts); center=integr(mid)
  for j2,x in enumerate(ts):
   new=step[j2];acc+=dt*(first+4*center[j2]+new)/6;first=new
   for cap in caps:
    count=int(sum(e<=cap))
    Hs=H(acc[:count,:count])
    val,vec=eigh(Hs,subset_by_index=[count-1,count-1],check_finite=False)
    hist[cap].append([float(x),float(val[0])])
    if val[0]>top[cap]:
     top[cap]=float(val[0]); vv[cap]=(x,vec[:,0]/W[:count])
 rows=[]
 for cap,(T,q) in vv.items():
  n=len(q);z=np.r_[u[:,:n],v[:,:n]]@q/np.sqrt(2)
  t0=np.linspace(0,T,1001)
  R=geo.sol(s0-t0)[0]
  stress=exact_src(t0,s0-t0,k,L,geo,u[:,:n],v[:,:n],e[:n],q,-1)
  score=simpson(-4*np.pi*G*R*stress,x=t0)
  diff=abs(score-top[cap]); assert diff<2e-8
  rows.append(dict(cap=cap,mode_count=n,upper_per_E=top[cap],time=float(T),actual_independent_test=float(score),
   frozen_E_needed=float(z0/top[cap]),launch_F=float(z0*z0),launch_s=s0,parent_E=ref['total_energy'],curve=hist[cap]))
 print('BOX',L,kmax,dt,[(r['cap'],r['upper_per_E'],r['time'],r['frozen_E_needed']) for r in rows],flush=True)
 return rows,vv,(u,v,e,geo,k,aux,s0)
def main():
 cases={}
 for l,h,caps,d in [(36,36,[6,10,14,18],.004),(36,36,[10,18],.002),(24,36,[10,18],.004),(36,48,[10,18],.004),(48,36,[10,18],.004)]:
  rows,vv,rt=upper(l,h,caps,d)
  key=f'{l}-{h}-{d}';cases[key]=rows
  if l==36 and h==36 and d==.004:
   U,V,E,geo,k,aux,s=rt
   probes=[]
   for f in [14,18]:
    t,q=vv[f];n=len(q);c=np.r_[U[:,:n],V[:,:n]]@q/np.sqrt(2)
    for ee in [19.5,16.,12.]:
     z,g,inf=positive_fixed(c*np.sqrt(ee),geo,k,36,aux,ee)
     row=dict(band=f,E=ee,window=float(t),projection=inf)
     if z is not None:
      try:
       row['coarse']=follow(z,g,k,36,s,.02)
       past=row['coarse']['inward']['rays']
       print('HIGH_RAY',f,ee,min(r['init'][2] for r in past),max(r['peak'][2] for r in past),max(r['max_signed_dose']/(-r['init'][2]) for r in past),flush=True)
       if any(r['max_signed_dose']/(-r['init'][2])>.15 for r in past):
        row['fine']=[follow(z,g,k,36,s,h,width=w) for h,w in [(.01,1.6),(.005,1.7)]]
      except (AssertionError,ValueError,FloatingPointError) as err:
       row['failed']=repr(err)
     print('HIGH',f,ee,inf['turn'],inf['info']['min_F'],flush=True)
     probes.append(row)
     Path('high_coupled.json').write_text(json.dumps(probes,indent=1)+'\n')
  Path('envelope.json').write_text(json.dumps(cases,indent=1)+'\n')
if __name__=='__main__':main()
