"""Isolate three controls from original replay; other runs available Via README."""
import json,numpy as np
from evolve261 import calc
for f,k,al,bt,h in [('controls','flat',.1,0.,.003125),('mesh','spectral',.1,.025,.0015625),('unprojected','unprojected',.1,.025,.0015625)]:
 A=json.load(open(f+'.json'));w=next(i for i,q in enumerate(A)if q['h']==h and q['alpha']==al and q['profile']==k)if f!='unprojected'else next(i for i,q in enumerate(A)if q['h']==h)
 B=A[w]
 R,a=calc(al,bt,k,h)
 p=np.loadtxt(f'{f}_{w+1}.csv',delimiter=',')
 assert a.shape==p.shape
 assert np.allclose(a,p,rtol=2e-6,atol=4e-9), (f,float(np.max(abs(a-p))))
 for label in ('least_inward','smallest_outgoing','min_F','incoming_delta_09','incoming_delta_final','max_ledger','charges_srelative'):
    assert np.allclose(R[label],B[label],rtol=2e-6,atol=4e-9),(label,R[label],B[label])
 if k=='flat':assert abs(R['incoming_I_09'][1]+.011611874048232914)<2e-7
 else:
    assert R['incoming_delta_09'][1]>0 and R['incoming_delta_final'][1]<0
    assert R['least_inward']<0 and R['smallest_outgoing']>0 and R['min_rho_late']>0
    assert max(R['max_ledger'])<1e-7 and max(R['charges_srelative'])<1e-6
 print(f,'replay matched',float(np.max(abs(a-p))),flush=True)
