import csv,glob,json
from math import sqrt
rows=[]; rr=[]
for f in sorted(glob.glob('result_*.json')):
 if 'pilot' in f:continue
 j=json.load(open(f));e=j['end'];q=j['hist'];an=j['exact_AH']
 err=[abs(v) for v in j['ray_closure'] if v is not None]
 kind=j['kind'];cmpR=[];cmpE=[]
 for k,z in enumerate(j['ray_endr']):
    ref=j['ray_exact'][k] if kind=='dust' else None
    if ref:cmpR.append(abs(z-ref[0]));cmpE.append(abs(j['ray_loge'][k]-ref[1]))
    rr.append(dict(id=f[7:-5],ray=k,launch=j['ray_launch'][k],dt=j['ray_endt'][k],
        r_end=z,Y_start=j['ray_initialY'][k],Y_end=j['ray_finalY'][k],focus=j['ray_focus'][k],
        affine_closure=j['ray_closure'][k],cross=j.get("ray_cross",[None]*4)[k],ref=ref))
 rows.append(dict(id=f[7:-5],kind=kind,EOS=j['tag'],N=j['N'],R=j['R'],end_t=e['t'],stop=j['stop'],
   comp_initial=q[0]['peakC'],comp_end=e['peakC'],H_end=e['H'],turn=j['turn'],tAH=j['first_trapped'],tAH_exact=an[0] if an else None,
   tAH_err=j['first_trapped']-an[0] if j['first_trapped'] is not None and an else None,
   max_mass_err=e.get('max_mass_err'),dust_l1=e.get('weighted_l1'),C_error=e.get('max_C_error'),
   max_Rray_err=max(cmpR,default=None),max_loge_err=max(cmpE,default=None),ray_closure=max(err,default=None),
   Mflux_consistency=j.get('numerical_mass_consistency'),Mphys_flux_consistency=j['outer_mass_error'],
   mass_local_err=j['local_ms_error'],Berr=j['baryon_error'],cfl=j['cflmax'],tov_velocity=e.get('rest_velocity_err'),
   max_flrw_E_err=e.get('max_hom_error'),last_trap_inner=e.get('inner'),last_trap_outer=e.get('outer')))
with open('summary.csv','w') as f:
 w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
with open('rays.json','w') as f:json.dump(rr,f,indent=1)
for x in rows:
 print(x['id'],x['tAH'],x['tAH_err'],x['comp_end'],x['dust_l1'],x['max_Rray_err'],x['ray_closure'],x['Mflux_consistency'],x['tov_velocity'],x['max_flrw_E_err'],x['stop'])
