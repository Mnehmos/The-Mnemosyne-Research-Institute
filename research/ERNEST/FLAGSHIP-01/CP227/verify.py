import numpy as np,json
from evolve import run,cases
for n in (80,160,320,640):
 z=json.load(open(f'grid{n}.json'))['cases']
 for c,p in zip(cases,z):
  r=run(c,n)
  assert p['event']==r['event']
  for k in ('event_time','initial_F','total_mass','charge'):
   assert np.isclose(p[k],r[k],rtol=1e-8,atol=1e-11)
  for a,b in zip(p['history'],r['history']):
   assert all(np.isclose(a[k],b[k],rtol=1e-8,atol=1e-10) for k in a)
  assert r['integral_error']<1e-11
  if c!='overcharged_control':
   assert r['largest_z_seen']<0 and r['min_mass_minus_abs_Q']>-1e-11
   assert r['end']['max_z']<0
  else:
   assert r['event']=='time_end_after_turnaround' and r['end']['min_z']>0
   assert min(x['min_F'] for x in r['history'])>.60
   assert min(x['min_density'] for x in r['history'])>0
for a in json.load(open('stress.json')):
 r=run(a['profile'],a['n'],a['step'],a['guard'])
 assert r['event']==a['result']['event'] and np.isclose(r['event_time'],a['result']['event_time'],rtol=1e-8)
q=1.22
assert .035**2/(2*(q*(q-1)*(1-(q+1)*q/4.8)/25))<.2
print('Charged-dust mass/velocity constraints, event histories, time steps and guard refinements reproduced.')
