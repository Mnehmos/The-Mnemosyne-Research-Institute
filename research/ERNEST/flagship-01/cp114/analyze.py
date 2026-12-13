import json,glob,numpy as np,csv
from pathlib import Path
from sphere import EOS,state
from shock import jump
p=Path(__file__).parent
rows=[]; fronts=[]
for f in sorted(p.glob('result_*.json')):
 j=json.loads(f.read_text());e=j['end'];g=j['hist'][0]
 if 'entropy_change_net' not in j: continue
 F=j['light_focus'];L=j['light_closure'];mc=max(h['compact'] for h in j['hist'])
 errH=max(abs(v['H']-v['H_FLRW']) for v in j['hist']) if e['H_FLRW'] is not None else None
 errD=max(abs(v['d_center']-v['D_FLRW']) for v in j['hist']) if e['D_FLRW'] is not None else None
 row=dict(id=f.stem[7:],N=j['N'],order=j['order'],case=j['case'],eos=j['tag'],t_end=j['t'],
          H_end=e['H'],turn=(j['turn_times'] or [None])[0],heatpeak=max(v['heatmax'] for v in j['hist']),
          min_heat=j['min_heat'],shockgrad_at_end=e['shockgrad'],compact_peak=mc,numerical_min_null=np.sqrt(1-mc),
          grav_at_turn=(j['turn_tests'] or [{}])[0].get('grav'),
          pressure_at_turn=(j['turn_tests'] or [{}])[0].get('pressure'),
          Hdot_turn_fd=(j['turn_tests'] or [{}])[0].get('Hdot_fd'),
          B_res=j['ledger'][0],S_res=j['ledger'][1],E_res=j['ledger'][2],S_initial=j['entropy_initial'],
          S_excess=j['entropy_change_net'],TOV_max_v=j['tov_drift'],FLRW_max_H=errH,FLRW_max_D=errD,
          Xdot_Linf=max(x[1] for x in j['metric_time_samples']),rays_at=j['ray_at'],
          affine_out=F[0],affine_in=F[1],affine_err=max(abs(x) for x in L))
 rows.append(row)
 fn=p/('profile_'+row['id']+'.npz')
 if not fn.exists():continue
 D=np.load(fn); rs=e['front']; x=D['r']; dr=j['dx']
 ps=np.array([rs-h['front'] for h in j['hist']])
 # Local front tracking: ensure same selected steepening maximum on nearby slices.
 ts=np.array([h['t'] for h in j['hist']])
 aF=np.interp(rs,x,D['a']);XF=np.interp(rs,x,D['X'])
 loc=(ts>=j['t']-.10)&(abs(ps)<.15)
 vt=np.polyfit(ts[loc],rs-ps[loc],1)[0]*XF/aF if sum(loc)>3 else None
 eos=EOS(j['tag'],.05)
 for w0,w1 in ((2.5,5.5),(3.5,7.5),(4.5,8.5),(5.5,11.5)):
    W=[]
    for s in (-1,1):
        dx=s*(x-rs)/dr
        m=(dx>=w0)&(dx<=w1)
        h=(x[m]-rs)/dr
        W.append([np.exp(np.polyfit(h,np.log(D[k][m]),1)[1]) for k in ('n','y')]+[np.tanh(np.polyfit(h,np.arctanh(D['v'][m]),1)[1])])
    W=np.asarray(W)
    n,y,v=W.T
    d=eos.rho(n)+3*y; _,_,_,P,c=state(eos,n,y,v)
    wg=1/np.sqrt(1-v*v)
    q=np.array([n*wg,(d+P)*wg*wg*v,(d+P)*wg*wg-P]).T
    f=np.array([q[:,0]*v,q[:,1]*v+P,q[:,1]]).T
    dv=(f[1]-f[0])/(q[1]-q[0])
    sgn=.5*(dv[0]+dv[2])
    w=(v-sgn)/(1-v*sgn); ss=np.sqrt(np.maximum(y/n**(4/3),0))
    ups, downs = (1,0) if w.mean()<0 else (0,1)
    fS=ss*n*w/np.sqrt(1-w*w) if np.max(abs(w))<1 else None
    pred=jump(eos.e,n[ups]/eos.ds,n[downs]/n[ups],y[ups]/eos.ds) if n[downs]>n[ups] else None
    fronts.append(dict(id=row['id'],N=j['N'],t=j['t'],r=rs,w=[w0,w1],local_v_track=float(vt) if vt is not None else None,
       RH_speeds=dv.tolist(),n_upstream=n[ups],compress=n[downs]/n[ups],trace_upstream=(d-3*P)[ups],
       trace_downstream=(d-3*P)[downs],taub_y_relerr=(y[downs]-eos.ds*pred['y2'])/(eos.ds*pred['y2']) if pred else None,Lax_in=abs(w[ups])-c[ups],Lax_out=c[downs]-abs(w[downs]),
       upstream_s=ss[ups],downstream_s=ss[downs],entropy_flux_jump=(fS[1]-fS[0]) if fS is not None else None))
with open(p/'sphere.csv','w') as f:
 wr=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');wr.writeheader();wr.writerows(rows)
(p/'fronts.json').write_text(json.dumps(fronts,indent=2)+'\n')
for row in rows:
 print(row['id'],*(row[k] for k in ('turn','compact_peak','heatpeak','S_excess','FLRW_max_H','FLRW_max_D','TOV_max_v','Xdot_Linf','affine_err')))
for r in fronts:
 if r['w']==[3.5,7.5]:print(r)
