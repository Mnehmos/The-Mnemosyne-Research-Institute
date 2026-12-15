from pathlib import Path
import json,numpy as np
get=lambda f:json.loads(Path(f+'.json').read_text())
e=get('envelope'); t=get('transfer')
groups={'fitted':get('coupled_short'),'high':get('high_focus'),'compact':get('compact_short'),'mixed':get('marginal')}
lim=.0002
rows=[]
for g,S in groups.items():
 for n,z in enumerate(S):
  name=z.get('name',str(z.get('cap',z.get('phase','')))+'/'+str(z.get('initial_E','')))
  if g=='fitted':
   selected=z.get('refined',[]) or ([z['coarse']] if 'coarse'in z else [])
  elif g=='high':selected=z.get('evolution',[])
  elif g=='compact':selected=z.get('dx_runs',[])
  else:selected=z.get('follow',[])
  for k,a in enumerate(selected):
   good=a['max_constraint']<lim
   r=a['inward']['rays']; o=a['outward']['rays']
   state=dict(group=g,name=name,model=n,dx=a['dx'],end=a['end'],width=a['halfwidth'],ctr=a['ctr'],passed_tube=good,
       C=a['max_constraint'],M=a['max_mass_gradient_residual'],ledger=max(a['inward']['slope_error'],a['outward']['slope_error']),
       max_in=max(x['peak'][2] for x in r),peak_fraction=max(x['max_signed_dose']/(-x['init'][2]) for x in r),
       simultaneous_expansion=any(x['span_both_positive']>0 for x in r),
       local_trapping=any(x['span_both_negative']>0 for x in o))
   rows.append(state)
good=[r for r in rows if r['passed_tube'] and r['dx']<=.0050001]
marg=groups['mixed'][0]
fin=marg['follow'][-1]
marginal=[dict(dx=a['dx'],width=a['halfwidth'],t_cross=a['outward']['rays'][3]['roots'][0][0],
    D_in_at_cross=a['outward']['rays'][3]['roots'][0][3],maxC=a['max_constraint'],mass_r=a['max_mass_gradient_residual'],
    affine=max(a['outward']['slope_error'],a['inward']['slope_error'])) for a in marg['follow']]
caps={k:[{v:w for v,w in r.items() if v!='curve'} for r in a] for k,a in e.items()}
extrema=[a for g in [groups['compact'],groups['mixed'],groups['high']] for z in g for a in z.get('extrema',[])]
nn=max(good,key=lambda r:r['peak_fraction'])
high18=[r for r in good if r['group']=='high' and r['name']=='18/19.5' and abs(r['ctr']-t['old'][0]['launch'])<.001][-1]
summary=dict(frozen=caps,fit_accepted=len([z for z in groups['fitted'] if 'coarse'in z]),
 groups={key:len(value) for key,value in groups.items()},fine_accepted=len(good),full_rows=rows,
 no_anti_trap=not any(r['simultaneous_expansion'] for r in good),
 maximum_angular_fraction=max(z['angular_fraction'] for z in extrema),extrema_count=len(extrema),
 most_marginal=marg['extrema'][0],marginal_convergence=marginal,
 max_recovery_fine=nn,high18_e19_5=high18,
 prior_tau_identity_err=get('frozen')['identity_error'],
 max_fine_ledger=max(r['ledger'] for r in good),
 frozen_transfer={k:t[k] for k in ('old','new','at_new_compact')},
 upper_cutoff_density=groups['high'][-1]['check']['min_initial_density'])
assert summary['no_anti_trap'] and max(z['angular_fraction'] for z in extrema)<1
assert summary['maximum_angular_fraction']>0 and summary['prior_tau_identity_err']<1e-12
assert caps['36-36-0.004'][-1]['upper_per_E']>.005
assert t['old'][0]['ratio']>1 and t['new'][0]['ratio']<.25
assert abs(marginal[-1]['t_cross']-marginal[-2]['t_cross'])<1e-9
Path('checks.json').write_text(json.dumps(summary,indent=1)+'\n')
print('CP237 checks PASS',len(good),summary['max_fine_ledger'],nn)
