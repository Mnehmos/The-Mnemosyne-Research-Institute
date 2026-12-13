import csv,glob,json,numpy as np
from pathlib import Path
R=[];ray=[]
for f in sorted(glob.glob('result_*.json')):
    j=json.load(open(f)); z=j['end']; h=j['hist']; label=f[7:-5]
    flat=j['case']=='flrw';tE=j['firstE'];tJ=j['firstJ']
    errs=[abs(x) for q in j['ray_err'] for x in q if x is not None]
    def interp(key,t):
        return float(np.interp(t,[r['t'] for r in h],[r[key] for r in h]))
    def fld(k,e):
        return max(abs(a[k]-a[e]) for a in h) if flat else None
    delta=[[],[]]
    increments=np.zeros((2,4))
    for a,b in zip(h[:-1],h[1:]):
        if 'ray_int' in a and 'ray_int' in b:
            inc=np.array(b['ray_int'])-np.array(a['ray_int'])
            increments+=np.maximum(inc,0)
    r=dict(id=label,N=j['N'],R=j['R'],gravity=j['gravity'],timeE=z['t'],timeJ=z['tJ'],EOS=j['tag'],
      nsteps=j['nstep'],form=j['energy'],cfl=j['cfl_peak'],stop=j['stop'],firstEE=tE[0] if tE else None,
      firstEJ=tE[1] if tE else None,firstJE=tJ[0] if tJ else None,firstJJ=tJ[1] if tJ else None,
      third_tag=j['case'],JOut_at_firstE=interp('outJ_min',tE[0]) if tE else None,
      EOut_at_firstJ=interp('outE_min',tJ[0]) if tJ else None,
      rEF_at_E=interp('r_minE',tE[0]) if tE else None,rJ_at_J=interp('rJ_at_minJ',tJ[0]) if tJ else None,
      Cmax=max(v['Cmax'] for v in h),anti_max=max(v['anti_score'] for v in h),H_J_end=z['H_J'],rho_J_end=z['rhoJ'],
      Xi_in=max(v['Xi_in'] for v in h),minF=min(v['Fmin'] for v in h),maxF=max(v['Fmax'] for v in h),
      m_err=j['mass_error'],B_err=j['B_error'],local_mass_err=j['mass_local'],ray_closure=max(errs,default=None),
      late_Jplus_zeros=j['ray_zeros'][1][2][0] if j['ray_zeros'][1][2] else None,
      late_Eplus_zeros=j['ray_zeros'][0][2][0] if j['ray_zeros'][0][2] else None,
      late_Jout=j['ray_int'][1][2],late_Jin=j['ray_int'][1][3],late_Joutpos= increments[1,2],late_Jinpos=increments[1,3],
      max_flrw_rho=fld('rhoJ','rhoJ_ex'),max_flrw_phi=fld('phi0','phi_ex'),max_flrw_H=fld('H_J','H_J_ex'),
      max_flrw_outerphi=max(a['phi_spatial_error'] for a in h) if flat else None,
      max_flrw_allrho=max(a['rho_spatial_error'] for a in h) if flat else None)
    R.append(r)
    for n in range(4):
      item=dict(id=label,i=n,launch=j['launch'][n],t_stop=j['ray_time'][n],
                 Ei=j['ray_Yi'][0][n],Ef=j['ray_Yf'][0][n],Ji=j['ray_Yi'][1][n],Jf=j['ray_Yf'][1][n],
                 A_E=j['ray_int'][0][n],A_J=j['ray_int'][1][n],
                 tzero_E=j['ray_zeros'][0][n],tzero_J=j['ray_zeros'][1][n],closure_E=j['ray_err'][0][n],
                 closure_J=j['ray_err'][1][n],J_positive_increments=increments[1,n])
      ray.append(item)
with open('summary.csv','w') as f:
    w=csv.DictWriter(f,R[0].keys(),lineterminator='\n');w.writeheader();w.writerows(R)
Path('rays.json').write_text(json.dumps(ray,indent=1)+'\n')
for x in R:
 print(x['id'],*[x[k] for k in ('firstEE','firstEJ','firstJE','firstJJ','JOut_at_firstE','EOut_at_firstJ','Xi_in','late_Jout','late_Jin','late_Joutpos','ray_closure','stop')])
