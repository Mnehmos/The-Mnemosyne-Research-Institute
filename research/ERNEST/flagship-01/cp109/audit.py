"""CP109 cross-run checks and summaries; include optional curved past outputs."""
import glob,json,csv,numpy as np
R={k:json.load(open('results_flux_'+k+'.json')) for k in ('compact18','compact30','sensitivity','GR')}
assert [len(R[k]) for k in R]==[3,3,3,2]
prep=json.load(open('prep-audit.json'))
for C,cases in prep.items():
 assert max(x['mass_err'] for x in cases)<1e-11
 assert cases[1]['relative_to_T48']<.001
 assert cases[4]['relative_to_T48']>.025
for k in ('compact18','compact30'):
 a,b,c=R[k]
 assert all(x['trapped'] is not None and x['max_anti']<-.9 for x in (a,b,c))
 assert abs(a['trapped']-b['trapped'])<2e-5
 assert b['records'][-1]['constraint'][0]<.01
 assert abs(c['trapped']-b['trapped'])<.001
for x in R['sensitivity']:
 assert abs(x['trapped']-R['compact30'][1]['trapped'])<1e-4
a=json.load(open('results_compact30.json'))
assert len(a)==3
assert max(abs(x['trapped']-y['trapped']) for x,y in zip(a,R['compact30']))<2e-6
for k in ('curved','frame','frame_flat'):
 if glob.glob('results_'+k+'.json'):
  R[k]=json.load(open('results_'+k+'.json'))
  if k=='frame_flat':
   for row in R[k]:row['initial_info']['variant']='flat trace with algebraic Jordan-to-Einstein match'
  assert all(x['trapped'] is not None and x['max_anti']<0 for x in R[k])
  if len(R[k])==2:assert abs(R[k][0]['trapped']-R[k][1]['trapped'])<4e-5
data=[]
for tag,rs in R.items():
 for x in rs:
  r=x['records'][-1]; l=[y for y in x['records'] if 'ray_err' in y]; z=x['initial_info']
  s=dict(set=tag,C=x['P'],variant=z.get('variant',z.get('prehistory')),N=x['N'],T=z.get('T'),h=z.get('dx'),
    seed_phi=z.get('origin_phi'),seed_pi=z.get('origin_Pi'),M0=z.get('ADM_proxy'),
    first_trap_J=x['trapped'],first_trap_E=x['trapped_EF'],t_end=x['end'],maximum_two_way=x['max_anti'],
    initial_H=x['records'][0]['constraint'][0],final_H=r['constraint'][0],
    final_center_closure=r['origin_closure'],B_min=x['minimum_BJ'],
    affine_error=max([k['ray_err'] for k in l],default=None),
    maximum_final_ray_budget=max(max(x) for x in l[-1]['ray_optical']) if l else None,
    ray_end=x['ray_end'],relative_curved_to_flat=z.get('rel_to_flat'),GR_exact=r.get('gr_exact_error'))
  data.append(s)
with open('summary.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
json.dump(data,open('audit.json','w'),indent=2)
for x in data:print(x)
