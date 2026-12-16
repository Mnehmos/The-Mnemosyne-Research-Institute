from pathlib import Path
import json,math
from exact270 import check
check()
x=json.load(open('result270.json'));a=x['rows']
assert len(a)==13 and x['support']==[-.158,.158]
assert all(r['two_way']==0 and r['maximum_pre_loss_gain_fraction']<=1e-14 and r['losses']==193 for r in a)
assert all(r['analytical']['energy']<2e-15 and r['analytical']['flux']==0 and r['analytical']['charge']<1e-15 for r in a)
f=[r for r in a if r['dx']==.00125]
assert len(f)==2 and {r['eta'] for r in f}=={0.,-math.pi}
fine=next(r for r in f if r['eta']!=0)
assert fine['affine_balance_error']<2.2e-7
assert fine['analytical']['negative_fraction']>.005
assert all(r['analytical']['min_rho'] < -0.00064 for r in a)
z=json.load(open('launch270.json'))
assert .03698<z['launch']['grid_minimum_lower']<.03701 and .32419<z['launch']['center_lower']<.32421
assert 1.9e-6<z['equal_time']['0.00125'][1]['delta_at_cut']<2.1e-6
print('13 evolved states, exact launch identities, comparison cut, and sampled launch envelope verified.')
