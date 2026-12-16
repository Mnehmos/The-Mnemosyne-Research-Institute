import json,csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
B=json.loads(Path('bands.json').read_text())['rows']
G=json.loads(Path('feasible.json').read_text())
D=json.loads(Path('dynamic.json').read_text())[-1]
fig,ax=plt.subplots(1,2,figsize=(9.1,3.45),layout='constrained')
x=np.array(D['trajectory'])
ax[0].plot(x[:,0],x[:,1],label='Outgoing expansion variable',lw=1.5,color='#21688F')
ax[0].plot(x[:,0],x[:,2],label='Ingoing, same events',lw=1.5,color='#AB5133')
ax[0].axhline(0,color='0.3',ls=':',lw=.8)
ax[0].axvline(D['outward_Bplus_zero'],color='0.4',ls='--',lw=.8,label='Outgoing turns negative')
ax[0].legend(frameon=False,fontsize=7);ax[0].set(xlabel='Conformal time',ylabel='Affine null-slope variable',title='Same-ray trapping check')
x=[r for r in D['ranges'] if r['w']==.12]
for key,name,co in [('charge_ratio','Norm only','#21688F'),('current_ratio','Current-limited angular support','#3A7E53'),('variable_ratio','Local action, geometric threshold','#7046A0'),('polarized_flux_action_ratio','Local action with current + stress flux','#AB5133')]:
 ax[1].plot([z['time'] for z in x],[z[key] for z in x],label=name,lw=1.4,color=co)
ax[1].axhline(1,color='0.3',ls=':',lw=.8)
ax[1].set(xlabel='Conformal time',ylabel='Required / available at tested snapshot',title='Width 0.12: greater than 1 fails',ylim=(0,17))
ax[1].legend(frameon=False,fontsize=7,loc='upper left')
for a in ax:a.spines[['top','right']].set_visible(False);a.grid(alpha=.22)
fig.savefig('cp244.png',dpi=205)
with open('summary.csv','w',newline='') as f:
 w=csv.writer(f);w.writerow(['family','width','offset','moments_only','density_5pct','density_exact','dephased_exact','zero_objective_5pct','zero_objective_exact'])
 for b in B:
  v=[z for z in G if z['family']==b['family'] and z['width']==b['width']] if b['offset']==0 else []
  w.writerow([b[k] for k in ['family','width','offset','uniform_moments_only','uniform_matched_5pct','uniform_exact_match','uniform_moment_matched_dephased']]+[next((z['zero_objective_upper'] for z in v if z['relative_density_tolerance']==g),None) for g in [.05,0.]])
