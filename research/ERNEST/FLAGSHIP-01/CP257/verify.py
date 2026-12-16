"""Fresh replay of exact enclosure and two physically discriminating numerical controls."""
import json,subprocess,sys
import numpy as np
from multi import build,evolution
calc=json.loads(subprocess.check_output([sys.executable,'analytic.py']))
ref=json.load(open('analytic.json'))
for a,b in zip(calc,ref):
 assert a['enclosure']==b['enclosure'] and abs(a['numerical']-b['numerical'])<1e-12
x=json.load(open('full.json'))
q=build(.026,.025,30,46,.02,'weights')
results=[]
for i,sc,dx in [(1,'knock',.0125),(6,'project_center',.00625)]:
 r,a=evolution(.026,.025,dx,sc,q);v=x[i]
 j=np.argmin(abs(a[:,0]-2.1))
 assert np.max(abs(np.array(r['metric_gain_t19'])-v['metric_gain_t19']))<1e-8
 assert min(r['metric_gain_t19'])>8e-6 and a[j,11]<-6e-5
 assert r['min_density_t19']>0 and r['weakest_inward_slope']<-.95
 assert r['abs_affine_error_t19']<1e-8
 assert np.max(r['early_charge_error'])<1e-8
 results.append(dict(i=i,d=float(r['metric_gain_t19'][3]),d21=float(a[j,11]),positive_density=r['min_density_t19'],late_error=r['max_affine_incoming_error_final']))
print(json.dumps(results,indent=2))
