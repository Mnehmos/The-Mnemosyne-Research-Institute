"""Independent receipt checks including bright-line numerical and source limits."""
import json,sys,math
from pathlib import Path
w=json.load(open('weak.json'));c=json.load(open('compact.json'))
assert len(w)==6 and len(c)==5
assert len({(x['mode'],x['h']) for x in w})==6
assert len({(x['phase'],x['dx']) for x in c})==5
for x in w:
 assert x['n_losses']==0 and x['max_two_way']==0
 assert x['error_max']['mu']<9e-8 and x['min_sampled_ordinary_rho']>0
 assert x['max_conditional_gate']<.002
 if x['upstream_gain_match'] is not None:assert x['upstream_gain_match']<7e-10
for x in c:
 assert x['max_two_way']==0 and x['angular_trace_closure']<1e-8 and x['N_rays']==193 and x['min_sampled_ordinary_rho']>0
 assert x['central_first_outgoing_loss']['D']>0
 assert max(x['error_max'].values())<4.1e-8
 assert x['norm_cap_gate_max']<.157 and x['angular_bound_max']<.458
 assert abs(x['central_first_outgoing_loss']['mu']-x['central_first_outgoing_loss']['R']/2)<1e-9
 m=x['central_first_outgoing_loss'];s=x['label_central_start']
 assert m['mu']<s['mu'] and m['mu']-s['mu']>(m['R']-s['R'])/2
assert [x['max_dose_fraction'] for x in c[:4]]==[0.]*4
assert .0188<c[-1]['max_dose_fraction']<.019
z=c[2]['central_first_outgoing_loss'];i=c[2]['label_central_start']
assert z['D']>2*i['D'] and z['D_prime']>0
assert abs(c[0]['center_t_first_outgoing_loss']-c[2]['center_t_first_outgoing_loss'])<1e-10
if len(sys.argv)>1:
 p=Path(sys.argv[1])
 def eq(a,b):
  if isinstance(a,dict):assert a.keys()==b.keys();[eq(a[k],b[k]) for k in a]
  elif isinstance(a,list):assert len(a)==len(b);[eq(x,y) for x,y in zip(a,b)]
  elif isinstance(a,float):assert math.isclose(a,b,rel_tol=2e-8,abs_tol=2e-10),(a,b)
  else:assert a==b,(a,b)
 eq(w,json.load(open(p/'weak.json')));eq(c,json.load(open(p/'compact.json')))
print('11 receipts pass normalization, consistency, convergence and falsifier checks.')
