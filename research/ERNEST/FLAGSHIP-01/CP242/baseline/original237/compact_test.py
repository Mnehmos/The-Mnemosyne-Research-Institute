"""Cross-geometry launch and exact local minimum-compactness diagnostic."""
import json,numpy as np
from pathlib import Path
from scipy.optimize import brentq
from cp236 import bq,derv,comp,G
from optimize import base_env,positive_fixed
from evolve import follow
from coupled import mode,energy_audit

def compact(c,geo,k,L):
 x=np.linspace(.4,4.7,1601); R,V=geo.sol(x)
 roots=[]
 def val(s):
  r,v=geo.sol(s)
  b,q=bq(*derv(k,L,c,np.atleast_1d(s)))
  return (1-v*v)/(2*r)+8*np.pi*G*(b-q/r)/r
 vs=val(x)
 for i in np.where((vs[:-1]<0)&(vs[1:]>0))[0]:
  s=brentq(lambda ss:float(val(ss)[0]),x[i],x[i+1])
  r,v=geo.sol(s); b,q=bq(*derv(k,L,c,[s]));b=float(b[0]);q=float(q[0])
  rho,pr,tau,pt=comp(r,b,q)
  frac=8*np.pi*G*q/(r*(1-v*v))
  scale=(1-v*v)/(4*np.pi*G*r*r)
  assert abs(tau-scale*(1-frac))<1e-9
  roots.append(dict(s=float(s),r=float(r),F=float(v*v),ordinary_rho=float(rho),tau=float(tau),angular_fraction=float(frac),
                    direct_initial_dD=float(-4*np.pi*G*r*tau),geometry_dD=float(-(1-v*v)*(1-frac)/r)))
 return sorted(roots,key=lambda x:x['F'])

def main():
 L=36; c,geo,k,aux,ref,s0=base_env(L,36)
 p=np.load('witnesses.npz')
 z=p['0.6_10_0.1']; y=p['0.6_10_0.35']; w=p['0.6_6_0.2']
 cases=[('parent',None,ref['total_energy']),('short-19.5',z,19.5),('short-19.9',z,19.9),('short-20.1',z,20.1),('short-20.2',z,20.2),
  ('long-12',y,12.),('long-15',y,15.),('medium-19.5',w,19.5),('mixed-plus',mode(c/np.sqrt(ref['total_energy']),z,.25),19.5)]
 out=[]
 for name,seed,e in cases:
  if seed is None:a,g,info=c,geo,dict(turn=False,parent=True)
  else:a,g,info=positive_fixed(seed*np.sqrt(e),geo,k,L,aux,e)
  d=dict(name=name,E=e,projection=info)
  if a is not None:
   d['extrema']=compact(a,g,k,L)
   if not d['extrema']:raise RuntimeError('no local min '+name)
   q=d['extrema'][0];s=q['s'];print(name,'extrema',q,flush=True)
   # Keep entire chart strictly beyond the coordinate-regular center and limit causal tube.
   width=min(1.75,s-.27)
   end=min(.38,(width-.44)/2.75)
   if end>=.1:
    d['dx_runs']=[follow(a,g,k,L,s,.02,end=end,width=width),follow(a,g,k,L,s,.01,end=end,width=width),follow(a,g,k,L,s,.005,end=end,width=width)]
    dd=d['dx_runs'][-1]
    if any(r['span_both_positive']>0 or r['max_signed_dose']/(-r['init'][2])>.55 for r in dd['inward']['rays']):
     d['dx_runs'].append(follow(a,g,k,L,s,.005,end=end,width=min(width+.10,s-.26)))
    for sub in d['dx_runs']:
     q=sub['inward']['rays']
     print('CENTER',name,sub['dx'],end,max(r['peak'][2] for r in q),max(r['max_signed_dose']/(-r['init'][2]) for r in q),
                        max(r['span_both_positive'] for r in q),sub['max_constraint'],sub['inward']['slope_error'],flush=True)
  else:print(name,'projection failed',info['turn'],info['info']['min_F'],flush=True)
  out.append(d)
  Path('compact_short.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':main()
