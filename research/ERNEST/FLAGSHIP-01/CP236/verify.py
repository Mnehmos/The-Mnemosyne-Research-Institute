from pathlib import Path
import hashlib,json
import numpy as np
hashes={'prior235.py':'5f9fdb5739780d40f51ff246e46fda07c0a88b9c','prior234.py':'aef12e6f9b5954708d8a6e04a70ff91269c04719','prior233.py':'914d1e0b36f9f6abe3e77996979909a095191b31'}
for n,h in hashes.items():
 b=Path(n).read_bytes()
 assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==h
r=json.load(open('result.json'));rows=r['rows']; z=rows[-1]
assert .3172<z['negative_fraction']<.3175 and z['projection_basis_norm_error']<5e-8
assert max(q['negative_fraction'] for q in rows if q['k_max']>20)-min(q['negative_fraction'] for q in rows if q['k_max']>20)<1e-5
assert r['setup']['max_abs_vs_CP235']<2e-8
assert max(r['flat']['proj_plus'],r['flat']['proj_minus'],r['flat']['eig'],*r['flat']['gram'])<1e-11
assert all(x['second_order']['turn'] and x['second_order']['R_end']<1.53 and x['second_order']['curvature_at_end']<-.3 and not x['completed'] for x in z['backreaction'].values())
assert z['pos_diag']['min_null']<0 and z['pos_diag']['neg_weight']<.25*z['seed_diag']['neg_weight']
q=json.load(open('selfsolve.json'))
O={}
for k in (.45,.475):
 s=next(x for x in q if x['scale']==k and 'evolution' in x)
 assert s['converged'] and s['progress'][-1][0]<1e-7
 assert s['enriched_negative_fraction']<2e-9
 C=s['evolution'][-1];M=s['evolution'][-2]
 assert C['dx']==M['dx']==.005 and C['extent']>M['extent']
 assert abs(C['end_in_ray'][2]-M['end_in_ray'][2])<2e-5
 assert C['tube_constraints']<1.5e-4 and max(abs(v) for v in C['radial_affine_errors'])<3e-7
 assert all(x['inward_light_max']<-.06 and x['simultaneous_expansion_count_on_inward']==0 for x in s['evolution'])
 if k==.475:
  assert s['info']['min_F']<.01 and C['inward_at_outgoing_zero']<-.20 and C['simultaneous_trapping_count_on_outward']>0
 else:assert C['first_outgoing_zero'] is None and C['outward_light_min']>.08
 O[str(k)]={'fixed_point':{a:b for a,b in s.items() if a!='evolution'},'ray':{a:b for a,b in C.items() if a!='curve'}}
out=dict(setup=r['setup'],flat=r['flat'],spectral={a:b for a,b in z.items() if a not in ('curve','amplitude_scan')}, 
 box_sweep=[[a['L'],a['k_max'],a['negative_fraction']] for a in rows],
 initial_proper_energy=float(z['signed_energy']*16*np.pi),proper_energy_factor=z['positive_energy']/z['signed_energy'],
 fixed=O)
Path('checks.json').write_text(json.dumps(out,indent=1)+'\n')
print("Verified regular flat boxes, original data, spectral-box controls, independent turning-radius constraint and same-ray evolution.")
