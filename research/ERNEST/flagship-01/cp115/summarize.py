import glob,json,sys,numpy as np,csv
from sphere import EOS,state
from shock import jump

def frontfit(q,stem):
 d=np.load('profile_'+stem+'.npz')
 x=d['r']; dx=x[1]-x[0];i=np.argmax(abs(np.diff(np.log(d['d']))));r=d['rf'][i+1]
 gr=abs(np.diff(np.log(d['d']))); a,b,c=gr[i-1:i+2]
 if a-2*b+c<0:r+=.5*(a-c)/(a-2*b+c)*dx
 E=EOS(q['tag'],.05);bb=-1/np.sqrt(3) if q['gravity']=='r2' else 0.
 out=[]
 for x0,x1 in ((2.5,5.5),(3.5,7.5),(4.5,8.5),(5.5,11.5)):
  w=[]
  for s in (-1,1):
    mask=((x-r)*s/dx>=x0)&((x-r)*s/dx<=x1);z=(x[mask]-r)/dx
    pt=lambda a:np.polyfit(z,a[mask],1)[-1]
    w.append((np.exp(pt(np.log(d['n']))),np.exp(pt(np.log(d['y']))),
       np.tanh(pt(np.arctanh(d['v']))),pt(d['f']),pt(d['P']),pt(d['g'])))
  n,y,v,ph,Pi,Phi=np.array(w).T
  D,S,T,p,C=state(E,n,y,v);L=np.stack((D,S,T)); F=np.stack((D*v,S*v+p,S)); rh=np.diff(F,axis=1)[:,0]/np.diff(L,axis=1)[:,0]
  vs=(rh[0]+rh[2])/2
  trace=(E.rho(n)-3*E.p(E.rho(n)))*np.exp(4*bb*ph)
  Ta=jump(E.e,n[1]/E.ds,n[0]/n[1],y[1]/E.ds) if n[0]>n[1] else None
  nv=(Phi+vs*Pi)/np.sqrt(1-vs**2) if abs(vs)<1 else None
  tv=(Pi+vs*Phi)/np.sqrt(1-vs**2) if abs(vs)<1 else None
  out.append(dict(id=stem,fit=[x0,x1],r=float(r),RH=rh.tolist(),compression=float(n[0]/n[1]),
                  EF_tau=trace.tolist(),phi=ph.tolist(),normal=nv.tolist() if nv is not None else None,
                  tangent=tv.tolist() if tv is not None else None,
                  taub_heat_relerr=float(y[0]/(Ta['y2']*E.ds)-1) if Ta else None))
 return out

rows=[];ff=[]
for f in sorted(glob.glob('result_*.json')):
 j=json.load(open(f));e=j['end'];q=j['hist'];nm=f[7:-5]
 err=np.max(abs(np.array(j['ray_error']))) if j['ray_error'] is not None else None
 t=next(iter(j['turn_times']),[None,None])
 def fl(k,k2):
    return max(abs(z[k]-z[k2]) for z in q) if j['case']=='flrw' else None
 crossings=[]
 for a,b in zip(q[:-1],q[1:]):
    if 'ray' not in a or 'ray' not in b or min(a['steep'],b['steep'])<.15:continue
    for k in range(2):
      if (a['ray'][k]-a['front'])*(b['ray'][k]-b['front'])<0:
        crossings.append((k,b['t'],b['front']))
 bphi=-1/np.sqrt(3) if j['gravity']=='r2' else 0.
 HE=[np.exp(bphi*h['phi0'])*h['H']-bphi*h['Pi0'] for h in q]
 tf=None;P_at_J=None;HE_at_J=None
 for h1,h2,F1,F2 in zip(q[:-1],q[1:],HE[:-1],HE[1:]):
    if F1<0<F2 and tf is None:tf=h1['t']+(h2['t']-h1['t'])*(-F1)/(F2-F1)
    if h1['H']<0<h2['H'] and P_at_J is None:
        ra=-h1['H']/(h2['H']-h1['H'])
        P_at_J=(1-ra)*h1['Pi0']+ra*h2['Pi0']
        HE_at_J=(1-ra)*F1+ra*F2
 row=dict(id=nm,N=j['N'],R=j['R'],case=j['case'],mode=j['gravity'],tag=j['tag'],energy=j['energy'],t_end=e['t'],
   tJ_end=e['tJ'],H_end=e['H'],turnE=t[0],turnJ=t[1],
   EF_fluid_turn=tf,Pi_at_J=P_at_J,HE_at_J=HE_at_J,
   Xi_in_max=max((x['Xi_in'] for x in q if 'Xi_in' in x),default=None),
   Xi_out_max=max((x['Xi_out'] for x in q if 'Xi_out' in x),default=None),phi0=e['phi0'],Fmin=min(d['F_min'] for d in q),Fmax=max(d['F_max'] for d in q),
   max_compact=max(d['maxcompact'] for d in q),min_out=min(d['min_out'] for d in q),max_in=max(d['max_in'] for d in q),
   min_thermal_ratio=j['qmin'][0],min_matter_ratio=j['qmin'][1],thermal_peak=j['peakheat'],B_err=j['ledger'][0],E_err=j['ledger'][1],
   entropy_gain=j['entropy_gain'],X_metric_err=j['metric_xt'],FLRW_H=fl('H','H_exact'),FLRW_rho=fl('dc','dc_exact'),
   FLRW_phi=fl('phi0','phi_exact'),FLRW_tJ=fl('tJ','tJ_exact'),
   ray_E_out=j['ray_int'][0][0],ray_E_in=j['ray_int'][0][1],ray_J_out=j['ray_int'][1][0],ray_J_in=j['ray_int'][1][1],ray_err=err,
   thermfront_crossings=str(crossings))
 rows.append(row)
 if glob.glob('profile_'+nm+'.npz'): ff+=frontfit(j,nm)
with open('summary.csv','w') as f:
 c=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');c.writeheader();c.writerows(rows)
with open('fronts.json','w') as k:json.dump(ff,k,indent=2)
for s in rows:
 print(s['id'],s['turnJ'],s['Fmin'],s['Fmax'],s['max_compact'],s['max_in'],s['ray_J_out'],s['ray_J_in'],s['ray_err'],s['thermfront_crossings'],s['FLRW_H'],s['FLRW_phi'],s['E_err'])
for f in ff:
 if f['fit']==[3.5,7.5]:print(f)
