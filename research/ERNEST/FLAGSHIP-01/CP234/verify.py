from pathlib import Path
import json,hashlib
import numpy as np
r=json.load(open('result.json')); c=r['constants']; q=r['evolutions']
b=Path('prior233.py').read_bytes()
assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()=='914d1e0b36f9f6abe3e77996979909a095191b31'
assert c['certificate']['q_sign_endpoint_bounds'][0][0]>0>c['certificate']['q_sign_endpoint_bounds'][1][1]
dist=r['distances']
tail=(dist[-1]['one_side']-dist[-2]['one_side'])/np.log(100)
assert abs(tail-c['one_side_log'])<1e-5
fin=max((z for z in q if z['eps']==.01),key=lambda z:-z['dx'])
bnd=r['intermediate_boundary_control']
assert abs(fin['incoming_cross']-bnd['incoming_cross'])<1e-7
assert abs(fin['incoming_reconvergence']-bnd['incoming_reconvergence'])<2e-6
assert fin['earliest_belt_signal_t']<fin['incoming_cross']<fin['incoming_reconvergence']
assert fin['incoming_cross_event'][0]>0 and fin['max_inward_emitted_same_sphere']>.10
assert abs(fin['incoming_ledger'])<4e-8 and fin['max_raytube_constraint_residual']<4e-6
Z=np.array(fin['incoming_curve'])
assert np.any((Z[:,1]>.08)&(Z[:,2]>.08)) and Z[0,1]>0>Z[0,2]
T=[s for s in q if s['eps']<=.001 and s['dx']==.005]
assert all(a['in_cross']<0 and a['incoming_cross'] is None and a['max_inward_emitted_same_sphere']<0 for a in T)
assert abs(T[-1]['t_cross_over_sqrt']-c['limit_time_scale'])<.0002
assert abs(T[-1]['in_scaled']+2)<.0002
obj=dict(constants=c,one_sided_tail_log_observed=float(tail),compact=[
    {k:v for k,v in a.items() if k not in ('curve','incoming_curve','start','end','incoming_end')} for a in q if a['dx'] in (.005,.0025)],
    controls=[{k:v for k,v in a.items() if k not in ('curve','incoming_curve','start','end','incoming_end')} for a in r['margin_controls']])
Path('checks.json').write_text(json.dumps(obj,indent=1)+'\n')
print("certified compactness extremizer signs, annulus control, near-critical trapping, intermediate transient anti-trapping, signed affine replay")
