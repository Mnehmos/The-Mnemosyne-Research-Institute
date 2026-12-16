"""Build compact results and one diagnostic figure from the CP247 replay."""
import csv, json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
r=json.load(open('runs.json')); p=json.load(open('pairs.json')); i=json.load(open('initial.json'))
fine=[x for x in r if x['dx']==.005 and x['cfl']==.25]
fine_p=[x for x in p if x['dx']==.005 and x['cfl']==.25]
fig,ax=plt.subplots(1,2,figsize=(7.9,2.6),layout='constrained')
with open('rays.csv') as f:
    rows=[z for z in csv.DictReader(f) if z['x0']=='1.8' and z['inward']=='True' and z['dx']=='0.005' and z['cfl']=='0.25']
for name,co in [('const','#1c5d99'),('odd','#a54e00'),('rise','#4b7741'),('fall','#7b57a4')]:
  for k,on in enumerate(['True','False']):
    a,b=[[z for z in rows if z['shape']==name and z['on']==on and float(z['alpha'])==sign] for sign in [.6,-.6]]
    assert len(a)==len(b)>0
    D=abs(float(a[0]['slope']))
    ax[k].plot([float(x['t']) for x in a],[(float(x['slope'])-float(y['slope']))/D*(100 if k==0 else 1e6) for x,y in zip(a,b)],color=co,label=name)
for j,t in enumerate(['Contact on','Contact off']):
    ax[j].set(title=t,xlabel='Model time',ylabel=('Relative slope split (%)' if j==0 else 'Relative slope split (ppm)'))
    ax[j].axhline(0,color='gray',lw=.6)
    ax[j].grid(alpha=.2)
ax[0].legend(ncols=2,fontsize=7,loc='best')
fig.savefig('phase.png',dpi=160,metadata={"Software":"CP247"})
fail=sum(a['anti_nodes'] for a in r)
joint=sum(a['joint_derivative_nodes'] for a in r)
err=max(a['ray_checks'][0] for a in fine)
free=max((a for a in fine_p if not a['on']),key=lambda x:abs(x['in']['relative_delta']))
inside=max((a for a in fine if a['shape']!='const' and a['on']),key=lambda x:x['best_pre_density_gate']['fraction'])
changes=[]
for z in fine:
 y=next(w for w in r if all(w[k]==z[k] for k in ['dx','shape','on','alpha']) and w['cfl']==.125)
 changes.append(abs(y['max_inward']['relative']-z['max_inward']['relative']))
summary=dict(runs=len(r),pairs=len(p),anti_nodes=fail,joint_deriv_nodes=joint, max_initial_stress_error=max(x['pair_err'] for x in i), max_direct_tensor_error=max(x['direct_err'] for x in i), max_witness_formula_error=max(x['witness_err'] for x in i),max_affine_error=err,max_mass_error=max(x['null_mass_check'][2] for x in fine),max_charge_error=max(max(x['charge_check']) for x in fine), max_CFL_recovery_difference=max(changes),free_max_in=free['in'],free_max_in_shape=free['shape'],best_gated_shaped=inside, fine_rays=fine_p)
Path('summary.json').write_text(json.dumps(summary,indent=2)+'\n')
assert fail==0 and max(changes)<1.e-8
print({k:v for k,v in summary.items() if k not in ['fine_rays','best_gated_shaped']})
print('best gated shaped',inside['shape'],inside['alpha'],inside['best_pre_density_gate'])
for z in fine:
 if z['on']:print('on',z['shape'],z['alpha'],z['max_inward'],z['first_inset_density_below'])
