import json, numpy as np
from bench import run
for n in (32,48,72):
 ref=json.load(open(f'order{n}.json'))['series']
 for k,a in zip((1,2,4),ref):
  b=run(k,n)
  for f in ('beta0','exact_dyson_error_bound_coefficient','chosen_amplitude','nonperturbative_beta_lower_bound','slope_squared'):
   assert np.isclose(a[f],b[f],rtol=1e-9,atol=1e-22),(k,n,f)
  assert b['nonperturbative_beta_lower_bound']>0
  assert np.isclose(b['beta0']**2,b['slope_squared'],rtol=2e-8,atol=0)
  for x,y in zip(a['rows'],b['rows']):
   assert np.allclose(x['norm_squared'],y['norm_squared'],rtol=1e-9,atol=1e-22)
   assert np.isclose(x['scaled_kernel'],y['scaled_kernel'],rtol=1e-9,atol=1e-22)
  for j,op in [(0,lambda z:z<1.02),(2,lambda z:z>3.9)]:
   seq=[z['norm_squared'][j] for z in b['rows']]
   assert op(seq[-1]/seq[-2])
print('CP224: all numerical records, logarithmic slope and bracketing threshold controls verified.')
