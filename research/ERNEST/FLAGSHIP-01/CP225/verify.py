import json,numpy as np
from bench import run,solution,born
for lev,(n,N) in enumerate([(24,66),(36,94),(52,144)]):
 full=json.load(open(f'level{lev}.json'))
 assert full['level']==lev
 for key,z in full['series'].items():
  actual=[]
  for row in z['rows']:
   a,b=[row[f] for f in ('G','B')]
   ans=run(row['L'],row['k'],row['epsilon'],n,N,64.,row['control'])
   assert np.allclose([a,b],[ans['G'],ans['B']],rtol=2e-9,atol=1e-11)
   if ans['closed_k1_diag_relative_error'] is not None:
    assert ans['closed_k1_diag_relative_error']<2e-12
   # Independent right zero-frequency integral on the plateau.
   L,m,k=row['L'],row['m'],row['k'];x=3.5
   exact=-np.expm1(-2*m*(L-x))/(2*m)+np.exp(-2*m*(L-x))*L/(2*k-1)
   g=solution(k,L,m,1e-8/L,x,x)[0]
   assert abs(g/exact-1)<2e-7,(k,L,m,g,exact)
   actual.append(a)
  if key.endswith('False'):
   assert abs(z['slope']-2/np.pi)<.002
  else:
   assert abs(z['slope'])<1e-5
  assert max(a['B'] for a in z['rows'])<1.1
 b=born(N)['linear_signed_coefficient']
 assert b>0 and np.isclose(b,full['born']['linear_signed_coefficient'],atol=1e-11,rtol=1e-8)
print('CP225 resolved: replay of all numeric rows, zero-resolvent identity, and free first-order coefficient passed.')
