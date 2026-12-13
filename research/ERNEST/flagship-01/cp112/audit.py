"""Audit crossing timing, center geometric balance, constraints and affine rays."""
import json,glob,math,csv
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
def zero(x,y):
    for i in range(1,len(x)):
        if y[i]>0 and y[i-1]<=0:
            return float(brentq(CubicSpline(x,y),x[i-1],x[i],xtol=1e-13))
    return None
def collect(f):
    d=json.load(open(f))
    r=d['records'];e=r[-1];t=np.array([q['t'] for q in r]);h=np.array([q['Hc'] for q in r]);a=np.array([q['centerTrace'] for q in r])
    # Snapshot timestamps can include extra inspections around ray stops. De-duplicate any same-time entry.
    _,j=np.unique(t,return_index=True);t,h,a=t[j],h[j],a[j];r=[r[k] for k in j]
    assert min(q['margin'] for q in r)>.13
    k=zero(t,h); x=CubicSpline(t,h)
    geo=None
    if 'geometry_center' in r[0]:
        def it(k,key):return float(CubicSpline(t,[q['geometry_center'][key] for q in r])(k))
        ix=.25 if k is None else k
        if ix<t[-1]:
             geo=dict(eval_t=ix,Hdot=float(x(ix,1)),geom_pred=it(ix,'Hdot_pred'),pressure=it(ix,'pressure_part'),
               curvature=it(ix,'curvature_part'),D=float(CubicSpline(t,[q['centerD'] for q in r])(ix)),
               trace=float(CubicSpline(t,a)(ix)),F=float(CubicSpline(t,[q['centerF'] for q in r])(ix)))
             for key in ['Hdot_rhs','pressure_from_b']:
                 if key in r[0]['geometry_center']:geo[key]=it(ix,key)
    init=d['initial']; rf=d['ray_final']
    if k is not None: assert min(h)<0<max(h)
    return dict(run=f.removeprefix('result_').removesuffix('.json'),eos=d['case'][0],profile=d['case'][5],
       atmosphere=d['case'][6],seed=d['case'][7],code=d.get('gr',False) and 'GR' or 'R2',
       N=d['N'],t_end=d['end'],reason=d['why'],failure=d.get('failure'),
       t_turn=k,t_center_negative_trace=0. if a[0]<0 else zero(t,-a),near_turn=geo,first_trap=d['first_trapped'],first_anti=d['first_anti'],
       min_outgoing=min(q['min_Yout'] for q in r),max_ingoing=max(q['max_Yin'] for q in r),
       max_anti=d['max_anti'],terminal_Hc=e['Hc'],max_Hc=float(max(h)),peak_D=float(max(q['centerD'] for q in r)),
       max_f_minus_1=max(abs(q['centerF']-1) for q in r),
       H_cons=max(q['Cmax'][0] for q in r),p_cons=max(q['Cmax'][1] for q in r),
       enthalpy_cons=max(q['Cmax'][5] for q in r),baryon=max(q['baryon'] for q in r),
       ray_error=d['affine_closure'],ray_t0=None if rf is None else d['ray_start']['t'],
       ray_t1=None if rf is None else rf['t'],
       affine_range=None if rf is None else [[min(u),max(u)] for u in rf['ledger']],
       fd0=d['central_fd'],initial_analytic=None if init is None else init['dHc'],
       exact_error=None if 'exact_error' not in e else float(max(max(q['exact_error']) for q in r)))
if __name__=='__main__':
 rows=[collect(f) for f in sorted(glob.glob('result_*.json'))]
 a={r['run']:r for r in rows}
 for k in ['g_as','g_gr','g_cn','g_fl','ss_bg_f','ss_bg_gr','ms_f','ms_w','ms_l','ss_f','ss_d']:assert k in a
 for r in rows:
    assert r['first_anti'] is None and r['first_trap'] is None
    assert r['max_ingoing']<0<r['min_outgoing']
    assert max(v[1] for v in r['affine_range'])<0
 for k in ('f0','f1','g_fl'):assert a[k]['exact_error']<5e-10
 for k in ('g_as','g_gr','g_cn'):
    g=a[k]['near_turn'];assert abs(g['pressure']+g['curvature']-g['Hdot'])<6e-3 and g['pressure']>0>g['curvature']
 for k in ('g_as_f','g_gr_f','g_cn_f'):
    g=a[k]['near_turn'];assert abs(g['geom_pred']-g['Hdot_rhs'])<6e-6
    assert abs(g['Hdot']-g['Hdot_rhs'])<2e-6
 assert a['g_as']['t_turn'] and a['g_gr']['t_turn'] and a['g_cn']['t_turn']
 assert abs(a['ms_w']['t_turn']-a['ms_f']['t_turn'])<1e-9
 with open('audit.json','w') as f:json.dump(rows,f,indent=2)
 keys="run eos code profile atmosphere seed N t_end reason t_turn t_center_negative_trace min_outgoing max_ingoing max_anti H_cons enthalpy_cons baryon ray_error".split()
 with open('summary.csv','w',newline='') as f:
    w=csv.DictWriter(f,keys,lineterminator='\n');w.writeheader();w.writerows({k:r[k] for k in keys} for r in rows)
 for k in ("g_as","g_gr","g_cn","as_late","as_gr_f","ac_gr","ms","ms_f","ms_w","ms_a","ms_l","ss","ss_f","ss_d","ss_bg_f","ss_bg_gr","g_fl"):
    r=a[k];print(k,r['t_turn'],r['t_center_negative_trace'],r['t_end'],r['min_outgoing'],r['max_ingoing'],r['ray_error'],r['near_turn'])
