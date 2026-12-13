"""Independent record checks and summary generation. Run after all four batches."""
import csv,json,itertools
from math import isfinite
import numpy as np
from infall_initial import solve
from evolve import fields,rt,der
rows={k:json.load(open('results_'+k+'.json')) for k in ('main','compare','infall','deep','massive')}
assert [len(rows[k]) for k in rows]==[9,2,3,2,2]
allr=list(itertools.chain.from_iterable(rows.values()))
for x in allr:
    assert x['max_anti']<0 and x['initial_min_G']>0
    assert x['max_outer_speed']*x['end']<x['Lout']-2.75-.08
    if x['kind'] in ('screen','infall'):
        assert x['max_core_rate']<0
        assert x['initial_min_Yout']>0
        rr=[o for o in x['records'] if 'ray_optical' in o]
        assert rr and np.max(rr[-1]['ray_optical'])<0
assert all(x['trapped'] is not None for x in rows['deep']+rows['infall']+rows['massive'])
t=lambda x:x['trapped']
assert abs(t(rows['deep'][0])-t(rows['deep'][1]))<4e-5
assert abs(t(rows['infall'][1])-t(rows['infall'][2]))<1e-5
cmp=lambda i:np.array(rows['compare'][i]['records'][-1]['y_at_edge'])
assert max(abs(cmp(0)-cmp(1)))<.00025
ref=next(x for x in rows['main'] if x['kind']=='screen' and x['P']==.78 and x['m']==2 and x['N']==2400)
edge_ref=lambda x: np.array(x['records'][-1]['y_at_edge'])
assert abs(rows['compare'][0]['end']-ref['end'])<1e-9
assert max(abs(cmp(0)-edge_ref(ref)))<2e-10
out=[]
for x in allr:
    a=x['records'][-1];r=[z for z in x['records'] if 'ray_err' in z]
    q=dict(kind=x['kind'],m=x['m'],P=x['P'],N=x['N'],hubble=x['hubble'],floor=x['floor'],end=x['end'],
      trapped=x['trapped'],EF=x['trapped_EF'],core_rate=x['max_core_rate'],initial_min_G=x['initial_min_G'],
      initial_min_Yout=x['initial_min_Yout'],safe_null_max=x['max_anti'],min_B_J=x['minimum_BJ'],
      center_scale=a['center_scale'],center_regularity=a['origin_closure'],
      H_max=a['constraint'][0],M_max=a['constraint'][1],raise_mass_error=a['constraint'][4],
      affine_error=max(z['ray_err'] for z in r) if r else None,
      late_opt_max=float(np.max(r[-1]['ray_optical'])) if r else None,
      GR_error=a.get('gr_exact_error'))
    out.append(q)
# Independent check of the infalling initialization's momentum constraint and tracking relation.
init_audit=[]
for x in rows['infall'][1:]:
 N=x['N'];h=x['Lout']/N;l=(np.arange(N)+.5)*h
 y,D,L=solve(l,x['m'],x['w'],x['P'],x['hubble'])
 r,U,G,B,S,f,p,q,A=y;W=S+p/rt
 dj=D*np.exp(4*f/rt)
 K=rt/2*(2*dj/(3*x['m']**2))/(1+2*dj/(3*x['m']**2))
 tracking=p+K*(W+2*U/r-rt*p)
 c=fields(y,y,D,x['m'],h,'infall',True)[0]
 sl=(l>.02)&(l<2.75)
 assert max(abs(tracking))<1e-12 and max(abs(c[1][sl]))<4e-4
 init_audit.append(dict(res=N,tracking_error=max(abs(tracking)),momentum_error=max(abs(c[1][sl]))))
with open('audit.json','w') as f:json.dump(dict(rows=out,tracking=init_audit),f,indent=2)
with open('summary.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
for x in out: print(x)
print('Tracking',init_audit)
