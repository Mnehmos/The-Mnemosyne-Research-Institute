from pathlib import Path
import json
import numpy as np
R=lambda n:json.loads(Path(n+'.json').read_text())
def z(v):return np.array([v[0]+v[2],v[1]+v[2]])
def agg(v,key):return 2*np.sum([r[key] for r in v],axis=0)
data=[]
for name in ['weighted','batch']:
 for d in R(name):
    rows=d['rows'];assert len(rows)==96
    src=agg(rows,'source');loss=agg(rows,'dropped')
    a=[]
    for j in range(2):
        rr=[r['sets'][j] for r in rows if r['sets']]
        v=agg(rr,'empty_delta')
        s=agg(rr,'source_after_projection')
        ex=agg(rr,'continuum_source_retained') if name=='weighted' else src-loss
        a.append(dict(chi=[rr[0]['lo'],rr[0]['hi']],rank=sum(r['rank'] for r in rr),
                      empty_rho_pr_j=v.tolist(),empty_XZ=z(v).tolist(),
                      original_reference_ceiling_XZ=(np.array([1-z(s)[0],-z(s)[1]-1])-z(v)).tolist(),
                      source_XY=(z(s)*np.array([1,-1.])).tolist(),
                      projection_error_XZ=z(s-ex).tolist(),continuum_source_error_XZ=z(ex-src).tolist(),
                      max_trace_projection_lost=float(max(r['projection_missed_fraction'] for r in rr)),
                      max_abs_empty_channel_over_q=float(max(abs(z(np.array(r['empty_delta']))).max() for r in rr))))
    data.append(dict(case=name,box=d['box'],cutoff=d['cutoff'],exact_source_XY=(z(src)*np.array([1,-1])).tolist(),sets=a,
                     gram=max(r.get('transport_gram',0.) for r in rows)))
sp=R('wsparse');a={r['k']:r for r in sp[0]['rows']};b={r['k']:r for r in sp[1]['rows']}; assert len(a)==len(b)==12
vals=[abs(z(np.array(x['empty_delta']))-z(np.array(y['empty_delta']))).max()
      for k,u in a.items() for x,y in zip(u['sets'],b[k]['sets'])]
par=[abs(z(np.array(x['empty_delta']))-z(np.array(y['empty_delta']))).max()
     for k in [1,16,40] for x,y in zip(a[k]['sets'],a[-k]['sets'])]
fl=[abs(z(np.array(x['flat_empty_delta']))).max() for u in a.values() for x in u['sets'] if x['flat_empty_delta'] is not None]
ff=R('flatfull')[0]['rows']
assert len(ff)==96
expflat=[]
for j in range(2):
    rr=[x['sets'][j] for x in ff if x['sets']]
    expflat.append(z(agg(rr,'empty_delta')).tolist())
for k in [1,16,40]:
    w=next(x for x in ff if x['k']==k)
    cc=a[k]
    assert max(abs(z(np.array(x['empty_delta']))-z(np.array(y['flat_empty_delta']))).max()
               for x,y in zip(w['sets'],cc['sets']))<1e-9
ng=R('negative')[0]['rows'];assert len(ng)==96
diff=[]
exact=[]
for j in range(2):
    a0=data[1]['sets'][j]['empty_XZ']
    n0=z(agg([r['sets'][j] for r in ng if r['sets']],'empty_delta'))
    diff.append(float(max(abs(a0-n0))/2))
    exact.append(((a0+n0)/2).tolist())
s=dict(data=data,max_full_signed_difference=float(max(diff)),exact_signed_XZ=exact,flatfull_XZ=expflat,sparse_max_radial_change_per_signed_channel_q=float(max(vals)),
       sparse_max_parity_difference_q=float(max(par)),sparse_flat_compact_emptying_max_q=float(max(fl)))
Path('summary.json').write_text(json.dumps(s,indent=2)+'\n')
print(s)
