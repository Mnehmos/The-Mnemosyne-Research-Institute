"""Compare common physical surface events rather than absolute start clocks."""
import json,glob,csv,numpy as np
def row(path):
  z=json.load(open(path)); a=z['args']; r=z['records']; ev=z['trap_geom']; y=z['edge_one']; trap=z['trapped']
  def at(t,key):
    if t is None:return None
    return float(np.interp(t,[s['t'] for s in r],[s[key] for s in r]))
  return dict(tag=a['tag'],T=a['start'],kind=a['kind'],seed=a['seed'],h=z['Lout']/z['N'],initR=z['initial_info']['start_Rb'],
    M0=z['initial_info']['M0'],baryon=z['initial_info']['Mb_integral'],center_seed=z['initial_info']['origin_phi'],
    ADM_drift=max(abs(s['ADM_proxy']-r[0]['ADM_proxy']) for s in r),
    crossing_phi=at(y,'origin_phi'),cross=y,delta=None if y is None or trap is None else trap-y,
    stop_delta=None if y is None else z['end']-y,
    EF_delta=None if y is None or z['trapped_EF'] is None else z['trapped_EF']-y,
    R=None if ev is None else ev['R'],edge=None if ev is None else ev['edge_R'],
    Mb=None if ev is None else ev['Mb'],incoming=None if ev is None else ev['incoming'],
    max_anti=z['max_anti'],max_center=z['max_core_rate'],
    H_trap=None if ev is None else ev['constraints'][0],
    H_stop=r[-1]['constraint'][0],M_constraint_stop=r[-1]['constraint'][-1],
    optical_error=max([s['ray_err'] for s in r if 'ray_err' in s],default=None),
    last_optical=[np.min(next((s['ray_optical'][i] for s in r[::-1] if 'ray_optical' in s),[0])).item() for i in (0,1)],
    max_last_optical=[np.max(next((s['ray_optical'][i] for s in r[::-1] if 'ray_optical' in s),[0])).item() for i in (0,1)],
    GR_max_exact=max([max(s['gr_exact_error']) for s in r if 'gr_exact_error'in s],default=None),
    near_stop=z.get('near_stop'), stop_max_D=r[-1]['max_D'], stop_center_rate=r[-1]['center_rate'],
    causal_margin=z['Lout']-max(2.75,z['Lb']+.40)-z['max_outer_speed']*z['end'],reason=z['exit'])
if __name__=='__main__':
  ls=[row(p) for p in sorted(glob.glob('result_b*.json')+glob.glob('result_q*.json'))]
  for v in ls:
    assert v['max_anti']<0 and v['causal_margin']>.08 and abs(v['baryon']-.15)<2e-6
  with open('summary.csv','w') as f:
    cols=list(ls[0]);w=csv.DictWriter(f,cols);w.writeheader();w.writerows(ls)
  with open('audit.json','w') as f:json.dump(ls,f,indent=2)
  for z in ls:
    print(z['tag'],z['delta'],z['EF_delta'],z['stop_delta'],z['R'],z['H_trap'],z['H_stop'],
      z['optical_error'],z['max_last_optical'],z['crossing_phi'],z['reason'])
