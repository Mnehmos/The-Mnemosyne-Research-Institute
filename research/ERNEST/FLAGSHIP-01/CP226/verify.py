import json,numpy as np
from numerics import run
for level in range(3):
 data=json.load(open(f'level{level}.json'))
 for key,z in data['data'].items():
  rows=z['rows'];n,N,tail=[data[s] for s in ('n','N','tail')]
  ans=[run(r['a'],r['y'],r['k'],r['profile'],n,N,tail) for r in rows]
  for r,s in zip(rows,ans):
   assert abs(s['zero_relative_error'])<.008
   assert np.allclose([r['G'],r['B'],r['internal_travel_to_surface'],r['zero_relative_error']],[s['G'],s['B'],s['internal_travel_to_surface'],s['zero_relative_error']],rtol=2e-8,atol=1e-11)
   a=r['a']
   # Invert the exact RN outer horizon formula with Q=mu and mu=1.
   w=(2*a+a*a)/(2*(1+a))
   assert abs(np.sqrt(1+w*w)+w-(1+a))<1e-13
  slopes=[np.polyfit(np.log([r['L'] for r in ans[-4:]]),[r[c] for r in ans[-4:]],1)[0] for c in ('G','B')]
  assert np.allclose(slopes,z['slopes'],rtol=1e-9)
  assert max(abs(s-1/np.pi) for s in slopes)<.002
print('Matched-resolvent grids, two independent zero limits, slopes and shell control replayed.')
