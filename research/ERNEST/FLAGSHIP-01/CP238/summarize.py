import json,numpy as np
from pathlib import Path
def read(f):return json.loads(Path(f).read_text())
def make():
 controls={}
 names=['a-parent-14.0-0.01','a-mixpi-18.0-0.01','b-mixplus-18.0-0.004','b-mixI-18.0-0.01','hi-mixplus-30.0-0.008','hi-short-30.0-0.02']
 for n in names:
  f=Path(n+'.json')
  if not f.exists() and n.startswith('b-'):f=Path(n[2:]+'.json')
  a=read(f);d=a.get('derivative')
  hist=a.get('history') or []
  if not hist:controls[n]=dict(accepted=False,fail=a);continue
  assert d is not None
  error=max(abs(x) for x in d['checks'][-1]['err'])
  assert error<.003,(n,error)
  rays=[]
  for b in a['evolution']:
   q=b['inward'];p=b['outward']
   rays.append(dict(dx=b['dx'],end=b['end'],C=b['max_constraint'],ledger=max(q['slope_error'],p['slope_error']),
        best=max(r['peak'][2] for r in q['rays']),
        flip=any(r['span_both_positive']>0 for r in q['rays']),
        trap=any(r['span_both_negative']>0 for r in p['rays'])))
  controls[n]=dict(accepted=True,first=hist[0],last=hist[-1],steps=len(hist)-1,derivative_error=error,
                  audit=a['audit'],rays=rays)
 uvs=[]
 for f in sorted(Path('.').glob('uv-*.json')):
  q=read(f);v=q['projection']
  row=dict(path=f.name,old=q['old'],energy=q['input_energy'],L=q['L'],cap=q['cap'],
     spacing=q['spacing'],accept=v['accept'],anchor=v.get('anchor'),
     enriched_negative=v.get('enriched_negative'))
  row['evolution']=[dict(dx=b['dx'],width=b['halfwidth'],time=b['end'],C=b['max_constraint'],
     ledger=max(b['inward']['slope_error'],b['outward']['slope_error']),
     incoming_max=max(r['peak'][2] for r in b['inward']['rays']),
     flip=any(r['span_both_positive']>0 for r in b['inward']['rays']),
     trap=any(r['span_both_negative']>0 for r in b['outward']['rays'])) for b in q.get('evolution',[])]
  uvs.append(row)
 U=read('flat_uv.json')
 t=[x for x in U if x['s']==2. and x['target']==.22]
 ratio=(t[-1]['Q_over_E']-t[-2]['Q_over_E'])/np.log(t[-1]['N']/t[-2]['N'])
 arr=read('rankfour.json'); rr=[x for x in arr if x['actual_min']]
 assert abs(ratio-1/(16*np.pi**2))<.00006
 assert all(abs(x['rho']-x['rho_source'])<1e-7 for x in U)
 assert max(a['last']['Lambda'] for a in controls.values() if a['accepted'])<1
 assert max(x['dense_support_difference'] or 0 for x in arr)<1e-10
 assert len(read('sweep.json'))==30
 data=dict(design=controls,unknown_dirichlet_uv=uvs,frozen_bound=rr,
   support_checks=dict(dense_max=max(x['dense_support_difference'] or 0 for x in arr),density_err=max(abs(x['density_error']) for x in arr)),
   flat=dict(coef=float(1/(16*np.pi**2)),measured=float(ratio),check=t,maximum_density_error=max(abs(x['rho']-x['target']) for x in U)),
   relaxed=read('dual.json'),uv_one_pass=read('uv_block.json'),
   flat_ray=read('flat_ray_0.12.json'))
 Path('checks.json').write_text(json.dumps(data,indent=1)+'\n')
 print('CP238 summary pass',len(controls),len(uvs),ratio)
if __name__=='__main__':make()
