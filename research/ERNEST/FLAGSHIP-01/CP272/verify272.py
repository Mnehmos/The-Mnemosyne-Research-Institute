import json,numpy as np
a=json.load(open('result272.json'));f=json.load(open('flat272.json'))
assert len(a['runs'])==3 and f['float_response_at_zero']<-.5038
assert abs(f['norm_change_integrated'])<1e-15 and f['energy_density_first_variation_max']<1e-14
assert np.allclose(np.array(f['energy_density_second_order_max'][:-1])/f['energy_density_second_order_max'][1:],4.)
for o in a['runs']:
 assert [a['nmode'] for a in o['bands']]==[68,114,206,320]
 for b in o['bands']:
  for x in b['strong_ridge']:
   assert len(x['pareto'])==6
   for q in x['pareto']:
    assert abs(q['held_density']-q['density_training'])<2e-8
d=[o['bands'][-1]['strong_ridge'][0]['pareto'][-1] for o in a['runs']]
assert np.ptp([r['proxy'] for r in d])<5.8e-7
assert all(3.9e-6<r['held_density']<4.1e-6 and .00308<r['proxy']<.00309 for r in d)
assert all(r['density_residual_at_0p1']>2200*.1*r['held_density'] for r in d)
assert abs(d[-1]['held_norm_first'])<2e-11
assert a['runs'][-1]['bands'][-1]['strong_ridge'][1]['pareto'][-1]['proxy']<.00029
s=json.load(open('sidebands272.json'))
assert s['pair1_defect']<0<s['pair2_defect'] and .4759<s['second_pair_scale']<.476
assert s['density_order2_max']<1.4e-15 and abs(s['number_order2'])<1e-15
assert np.allclose(np.array(s['density_disturbance'][:-1])/s['density_disturbance'][1:],8,rtol=.03)
print('Verified exact sideband identities, second-order repair, and 144 held-out compact tradeoffs.')
