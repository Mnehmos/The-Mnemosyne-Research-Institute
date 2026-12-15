"""Resolve competing UV minima and audit 36-length one-pass negative-spectrum contamination."""
from pathlib import Path
import json,numpy as np
from scipy.optimize import brentq
from cp236 import bq,derv,turning_for,comp,G
from optimize import base_env
from design import anchor
from uv_fixed import env,uvseed,proj

def stress(c,k,L,s,chunk=320):
 return np.concatenate([bq(*derv(k,L,c,s[i:i+chunk])) for i in range(0,len(s),chunk)],axis=1)
def resolve(c,g,k,L,sEnd):
 s=np.linspace(1e-4,sEnd,int(np.ceil(sEnd/.0012))+1)
 R,V=g.sol(s);B,Q=stress(c,k,L,s)
 dv=(1-V*V)/(2*R)+8*np.pi*G*(B-Q/R)/R
 def Vp(s):
  r,v=g.sol(s);b,q=bq(*derv(k,L,c,[s]))[:,0]
  return (1-v*v)/(2*r)+8*np.pi*G*(b-q/r)/r
 x=[]
 for i in np.where((dv[:-1]<0)&(dv[1:]>0))[0]:
  ss=brentq(Vp,s[i],s[i+1]);r,v=g.sol(ss)
  b,q=bq(*derv(k,L,c,[ss]))[:,0]
  rho,pr,tau,_=comp(r,b,q)
  f=v*v; Lm=8*np.pi*G*q/(r*(1-f))
  if f<.3:x.append(dict(s=float(ss),R=float(r),F=float(f),Lambda=float(Lm),rho=float(rho),tau=float(tau)))
 return sorted(x,key=lambda z:z['F'])
def main():
 L=36.;cap=124.;E=17.951881809856708
 c,g,k,aux,ref,s0=base_env(L,36); s0=anchor(c,g,k,L)['s']
 thing=env(L,136.,.044); k,s,w,A,B=thing
 seed,old=uvseed(g,s0,*thing,cap,E)
 out=[]
 for h in [.004,.002,.001]:
  ss=np.linspace(1e-4,L,int(np.ceil(L/h))+1)
  B0,Q0=stress(seed,k,L,ss)
  u,info=turning_for(L,ss,B0,Q0,1.,max_step=h*1.5)
  out.append(dict(dx=h,geometry=info,extrema=resolve(seed,u,k,L,info['s_end'])))
  if not info['turn'] and h in [.004,.002]:
   _,spec=proj(u,*thing,seed);out[-1]['frequency_residual']=spec
  print(out[-1],flush=True)
 Path('uv_block.json').write_text(json.dumps(dict(old=old,points=out),indent=1)+'\n')
if __name__=='__main__':main()
