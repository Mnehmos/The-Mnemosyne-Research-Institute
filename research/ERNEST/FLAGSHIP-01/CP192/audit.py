from pathlib import Path
from itertools import product
from fractions import Fraction as F
import json
a=json.load(open('witnesses.json')); assert len(a['base'])==48
# Check the high-energy implications used after swapping the feature variable.
for r,k,e,x in product(map(F,[4,12]),map(F,[1,4,16,64]),map(F,[0,1,4,5,8,16,24]),map(F,[-1,0,1,2,4,8,24])):
 K=k/r
 # c_actual <= (1+K)/2. Check consequences with a larger, rational c.
 c=(1+K)/2
 if e>=3*K/4 and x>=e-c:
  assert x>=-F(1,2) and K<=4*(x+F(1,2)) and e<=3*x+F(3,2)
rows=[]
for p,r,i in product([.14,.32],[4.,12.],range(3)):
 u=max([b for b in a['base'] if (b['pc'],b['r'])==(p,r)],key=lambda z:z['stress'][i]['deficit_per_energy'])
 v=next(t for t in a['refined'] if all(t[x]==u[x] for x in ('pc','r','k','sign')))
 g,z=u['stress'][i],v['stress'][i]
 delta=abs(z['coarse_packet_replay_ratio']/g['deficit_per_energy']-1) if g['deficit_per_energy']>0 else None
 if delta is not None: assert delta<.016
 assert z['opposite']>0 and z['T00']>0 and z['even_stress']>0
 rows.append(dict(pc=p,r=r,sigma=z['sigma'],k=u['k'],mass_sign=u['sign'],
  witnessed_negative_pct=z['same_state_deficit_pct'],opp_positive_multiplier=z['opposite']/z['deficit'] if z['deficit'] else None,
  own_positive_energy_multiplier=z['T00']/z['deficit'] if z['deficit'] else None,replay_rel=delta,
  budget_fraction_realized=z['mix_probability']*2*u['k']*z['energy']/z['adm_units']))
assert 2.23<max(r['witnessed_negative_pct'] for r in rows)<2.24
assert sum(r['replay_rel'] is not None for r in rows)==11
Path('summary.json').write_text(json.dumps(rows,indent=2)+'\n')
print('12 selected cases; 11 negative witnesses; all 12 have positive even stress and T00')
