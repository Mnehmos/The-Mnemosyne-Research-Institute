import json,sys,math
from pathlib import Path
from decimal import Decimal
w=json.load(open('weak.json'));c=json.load(open('compact.json'));g=json.load(open('gaussian.json'))
assert len(w)==6 and len(c)==5 and len(g['cases'])==6
p=Path('cp267/parent')
old=json.load(open(p/'compact.json'))
for a,b in zip(c,old):
 assert abs(a['center_first_loss']['t']-b['center_t_first_outgoing_loss'])<2e-12
 assert a['n_labels']==193 and b['N_rays']==193
 assert a['n_outgoing_losses']==b['n_losses'] and a['sampled_two_way']==0 and a['max_gain_frac_before_loss']==0
 assert a['phase_v_tensor_max']<8e-9
 assert a['max_CS_frac_before_loss']>1
assert max(a['max_CS_frac_before_loss'] for a in w)<.0082
assert c[2]['phase_v_tensor_max']<3e-11
assert abs(w[2]['center_t09']['actual_gain']-.00014547653283081274)<1e-13
assert all(Decimal(x['normalized_discrete_current'])<0 and not x['bad_pair'] for x in g['cases'])
print('11 sourced phase/geometry fits, six Gaussian witnesses, and parent deadline checks passed.')
if len(sys.argv)>1:
 p=Path(sys.argv[1])
 def eq(a,b):
  if isinstance(a,dict):assert a.keys()==b.keys();[eq(a[k],b[k])for k in a]
  elif isinstance(a,list):assert len(a)==len(b);[eq(x,y)for x,y in zip(a,b)]
  elif isinstance(a,float):assert math.isclose(a,b,rel_tol=1e-8,abs_tol=2e-9)
  else:assert a==b
 for n,a in [('weak',w),('compact',c),('gaussian',g)]:eq(a,json.load(open(p/(n+'.json'))))
