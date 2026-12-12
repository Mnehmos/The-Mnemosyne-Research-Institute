"""Scalar-amplitude inequalities; no optimizer needed."""
import json
for d in [*json.load(open('results.json')),json.load(open('refine.json'))]:
    a=d['raw']; D=a['R_K_free']-a['R_K']
    lo=a['R_K_free']/D; hi=1+2*a['R_d']/D
    C,B,A=d['qR_scalar_linear_quartic']
    q=lambda x:C+B*x-A*x*x
    assert 0<lo<hi and A>0 and min(q(lo),q(hi))>20
    assert d['qR_root_comparators'][0]['min_q']<0 and d['qR_root_comparators'][0]['R_d']<0
    assert d['qR_root_comparators'][1]['R_K']>0 and d['qR_root_comparators'][1]['max_q']>1
    print(f"{d['cap']:3d} {lo:13.8f} {hi:13.8f} {q(lo):13.8f} {q(hi):13.8f}")
