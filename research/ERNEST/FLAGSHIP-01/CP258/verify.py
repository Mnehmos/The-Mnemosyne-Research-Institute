"""Falsifiable cross-checks: exact root, two independent diamond settings, original R/K result."""
import json,sys,subprocess
import numpy as np
from diamond import cp_state,calc
val=json.loads(subprocess.check_output([sys.executable,'root_certificate.py']))
assert val==json.load(open('root.json'))
full=json.load(open('full.json'));old=json.load(open('cp257/full.json'))
for i in [2,5]:
 original=full[i];h=original['h'];alpha=original['amp'];beta=original['beta'];typ=original['mode']
 r,z=calc(h,alpha,beta,cp_state(alpha,beta,typ),typ)
 for k in ['incoming_du19','incoming_du21','max_both_closure','I19','I21','rel_charge']:
  assert np.max(abs(np.array(r[k])-np.array(original[k])))<1e-9,(i,k)
 assert r['max_incoming']<-.99 and r['min_outgoing']>.99 and r['region_min_rho_early']>0
 if typ=='spectral':
  assert min(r['incoming_du19'])>8e-6 and max(r['incoming_du21'])<-1e-5
  assert max(r['max_both_closure'])<2e-8
  assert abs(r['incoming_du19'][2]-old[6]['metric_gain_t19'][3])<1e-8
  assert max(r['rel_charge'])<2e-7
 print('Verified',typ,'h',h,'I(1.9)',r['I19'][2],'dU19',r['incoming_du19'][2],'dU21',r['incoming_du21'][2])
