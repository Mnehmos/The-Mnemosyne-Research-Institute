import json
from collections import Counter
r=json.load(open('audit.json'))
out={}
for k in ('core','unbounded_homogeneous_only','refined'):
 a=r[k]; f=[x for x in a if x['fold_t'] is not None]
 out[k]=dict(runs=len(a),stops=Counter(x['term'] for x in a),
 fold_count=len(f),fold_below_density_barrier=sum(x['fold_M']<3 for x in f),
 max_J=max(x['max_J'] for x in a),max_J_post_fold=max(x['max_J_post'] for x in f),
 min_Pi_post_fold=min(x['min_P_post'] for x in f),
 max_causal_inward_slope=max(x['causal_inward_max'] for x in a),
 max_relative_constraint=max(x['constraint'] for x in a),
 rebounds=[x for x in a if x['term']=='EF_bounce'])
out.update(displaced_control=r['displaced_control'],post_bounce=r['post_bounce'])
print(json.dumps(out,indent=2))
