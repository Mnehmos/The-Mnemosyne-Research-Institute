"""One common soft/hard phase and scale for both observed rays."""
import json,numpy as np
J=json.load(open('endpoint_results.json'));out=[]
for z in J:
 a=z['refined']; vals=[]
 for n in range(4):
  rows=[r['log_trials'][n] for r in a['rays']];L=rows[0]['L']
  C=np.array([complex(*r['hard_cross'])*complex(q['relative_cross_real'],q['relative_cross_imag'])*np.sqrt(L) for r,q in zip(a['rays'],rows)])
  S=np.array([q['soft_self'] for q in rows]);F=np.array([q['hard_self'] for q in rows])
  # Rephase the same hard wave by -i, and attenuate it equally on both rays.
  assert np.all(C.imag<0) and np.all(F>0)
  b=min((-C.imag)/F)
  W=S+2*b*C.imag+b*b*F
  assert max(W)<0
  vals.append(dict(L=L,common_b=float(b),mixed_imag=C.imag.tolist(),soft=S.tolist(),hard=F.tolist(),stress=W.tolist()))
 out.append(dict(k=a['k'],trials=vals))
print(json.dumps(out,indent=2))
