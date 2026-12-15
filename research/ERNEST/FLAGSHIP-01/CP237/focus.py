"""Positive-reference projection + Hamiltonian constraint, then actual evolution."""
import numpy as np,json
from pathlib import Path
from scipy.integrate import simpson
from cp236 import block,spec,bq,derv,comp,setup,basis
from optimize import base_env,positive_fixed,M
from evolve import follow

def mode(c,z,p,q=0):
 return (np.sqrt(1-p)*c+np.sqrt(p)*np.exp(1j*q)*z)
def energy_audit(c,geo,k,L):
 x=np.linspace(1e-4,L,12001)
 R=geo.sol(x)[0]
 rho=comp(R,*bq(*derv(k,L,c,x)))[:,0]
 s,w,k1,A,B,_=setup(L,44.);a,b=np.split(c,2);A0,B0=basis(s,k,L)
 cp=np.r_[A.T@(w*(A0@a)),B.T@(w*(B0@b))]
 _,g=spec(block(s,w,k1,A,B,geo.sol(s)[0]),cp)
 res=dict(implied_total_energy=float(4*np.pi*simpson(R*R*rho,x=x)),enriched_neg_fraction=g['negative_fraction'],ADM_mass=geo.sol(L)[0]*(1-geo.sol(L)[1]**2)/.2,
          min_initial_density=float(rho.min()),max_initial_density=float(rho.max()))
 return res
def nearcenter(geo):
 z=np.linspace(.6,5,8801)
 return float(z[np.argmin(geo.sol(z)[1]**2)])
def compact(geo,s):
 return float(geo.sol(s)[1])
def main():
 L=36.;kb=36.;parent,geo,k,aux,base,s0=base_env(L,kb)
 p=np.load('witnesses.npz')
 c=parent/np.sqrt(base['total_energy'])
 z=p['0.6_10_0.1']; y=p['0.6_10_0.35']; w=p['0.6_6_0.2']; q=p['0.6_3_0.35']
 setups=[
 ('opt10short-E19.5',z,19.5),('opt10short-E16',z,16.),('opt10short-E12',z,12.),('opt10short-E8',z,8.),
 ('opt10long-E19.5',y,19.5),('opt10long-E12',y,12.),('opt6-E19.5',w,19.5),('opt3-E19.5',q,19.5),
 ('parent75-plus',mode(c,z,.25),19.5),('parent75-minus',mode(c,z,.25,np.pi),19.5),
 ('parent75-phase-I',mode(c,z,.25,np.pi/2),19.5),('parent75-phase-minus-I',mode(c,z,.25,-np.pi/2),19.5)]
 result=[]; saved={}
 for name,seed,e in setups:
  cand,g,inf=positive_fixed(seed*np.sqrt(e),geo,k,L,aux,e)
  row=dict(name=name,requested_energy=e,projection=inf)
  print(name,'turn' if inf['turn'] else 'ok',inf['info']['min_F'],'iterations',len(inf['audits']),flush=True)
  if cand is not None:
   s=nearcenter(g); check=energy_audit(cand,g,k,L)
   assert abs(check['implied_total_energy']-inf['energy'])<.005,check
   row.update(check,most_compact_s=s,initial_R_at_selected_ray=float(g.sol(s0)[0]),initial_V_at_selected_ray=compact(g,s0))
   try:
    row['coarse']=follow(cand,g,k,L,s0,.02,end=.36)
    ra=row['coarse']['inward']['rays']
    row['best_margin']=max(r['peak'][2] for r in ra)
    row['best_signed_dose']=max(r['max_signed_dose'] for r in ra)
    row['best_fractional_recovery']=max(r['max_signed_dose']/(-r['init'][2]) for r in ra)
    row['has_two_way']=any(r['span_both_positive']>0 for r in ra)
    print('RAY',name,s,row['best_margin'],row['best_signed_dose'],row['best_fractional_recovery'],row['has_two_way'],flush=True)
   except (AssertionError,ValueError,FloatingPointError) as error:
    row['coarse_failure']=repr(error)
   saved[name]=(cand,g,k,L)
  result.append(row)
  Path('coupled_short_partial.json').write_text(json.dumps(result,indent=1)+'\n')
 good=[r for r in result if 'best_fractional_recovery' in r]
 keys=set(r['name'] for r in sorted(good,key=lambda r:r['best_fractional_recovery'],reverse=True)[:2])
 if 'opt10short-E19.5' in saved:keys.add('opt10short-E19.5')
 if 'opt10short-E16' in saved:keys.add('opt10short-E16')
 for row in good:
  name=row['name']
  if name not in keys: continue
  cand,g,k,L=saved[name]
  rows=[]
  for dx,w in [(.01,1.60),(.005,1.60),(.005,1.70)]:
   rows.append(follow(cand,g,k,L,s0,dx,end=.36,width=w))
   a=rows[-1]; print('REFINE',name,dx,w,max(r['peak'][2] for r in a['inward']['rays']),
       max(r['max_signed_dose']/(-r['init'][2]) for r in a['inward']['rays']),a['max_constraint'],flush=True)
  row['refined']=rows
 Path('coupled_short.json').write_text(json.dumps(result,indent=1)+'\n')
if __name__=='__main__':main()
