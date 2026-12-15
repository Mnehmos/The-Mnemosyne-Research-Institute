from pathlib import Path
import json,numpy as np
from pulse import limit, e012, c, G
from scipy.optimize import brentq
def discrete(run):
 n=run['n']; x=np.arange(-round(run['box']*n),round(run['box']*n)+1)/n; N=len(x)
 omega=2*np.pi*np.fft.fftfreq(N)
 if run['order']==4:kh=n*(8*np.sin(omega)-np.sin(2*omega))/6
 else:kh=n*np.sin(omega)
 g=np.fft.fft(e012(x)[1]);k=1j*kh*g/N*np.exp(1j*omega*(N//2))
 w=c*np.abs(kh)
 t=np.array([z['s'] for z in run['history']])
 # Solve exact-in-time discrete u=Y_s for the periodic interior stencil.
 zz=np.sin(w[None,:]*t[:,None])/np.where(w==0.,1.,w)[None,:]
 return -run['kick']-G*t+run['lam']*G*np.real(zz@k)
def compact(r):
 q={k:v for k,v in r.items() if k!='history'}
 H=r['history']
 if 'pressure_ratio_center' not in H[0]:
  u=np.array([z['u'] for z in H]);t=np.array([z['s'] for z in H])
  d=discrete(r);l=limit(t,0,r['lam'],r['kick'])
  q.update({'finite_gap_vs_matched_max':float(np.max(abs(u-d))),
  'discrete_vs_continuum_max':float(np.max(abs(d-l))),'late_Y':H[-1]['Y'],'late_J':H[-1]['J']})
 else:
  q.update({'last':H[-1],'last_bracket':[H[-2]['s'],H[-1]['s']],
  'pressure_ratio_max':max(x['pressure_ratio_max'] for x in H),
  'rho_gradient_proper_max':max(x['rho_gradient_proper_max'] for x in H)})
 q.update({'theta_out_min':min(x['theta_out_min'] for x in H),'theta_in_max':max(x['theta_in_max'] for x in H),
           'max_sound_chi':max(x['max_sound_chi'] for x in H),'max_null_chi':max(x['max_null_chi'] for x in H)})
 return q
if __name__=='__main__':
 a=json.loads(Path('results.json').read_text())
 b=json.loads(Path('follow.json').read_text())
 d=json.loads(Path('broad.json').read_text())
 summ=dict(limits=a['limits'],runs=list(map(compact,a['runs']+b)),broad=list(map(compact,d)))
 Path('summary.json').write_text(json.dumps(summ,sort_keys=True,indent=2)+'\n')
 for r in summ['runs']:
  if (r['lam'],r['kick']) in [(2.,.1),(0.,.1)]:
   print(*(r[k] for k in ['delta','lam','kick','n','box','order']),*(format(r[k],'.6g') for k in ['u_max','u_final','late_Y','max_constr','finite_gap_vs_matched_max','discrete_vs_continuum_max']),r['crossings'])
 print('max null scaling',max(z['max_null_chi'] for z in summ['runs']))
 for r in summ['broad']:
  print('broad',r['delta'],r['n'],r['last_bracket'],r['last']['minF_ratio'],r['pressure_ratio_max'],r['max_constr'],r['theta_in_max'])
