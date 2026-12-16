import json,csv
from pathlib import Path
import numpy as np
from matplotlib import pyplot as plt
R=json.load(open('runs.json'));D=json.load(open('pairs.json'))
keys=['0.005_0.65_1_+0.60_0.250','0.005_0.65_1_-0.60_0.250','0.005_0.65_1_+0.00_0.250']
coll={}
for A in csv.DictReader(open('rays.csv')):
    k=A['case']
    if k not in keys[:2] or not (A['inward']=='True' and abs(float(A['x0'])-1.82)<1e-10):continue
    coll.setdefault(k,[]).append(A)
fig,axs=plt.subplots(1,2,figsize=(8.14,3.),layout='constrained')
for j,k in enumerate(keys[:2]):
    a=coll[k];t=np.array([float(v['t']) for v in a]); y=np.array([float(v['focal_ledger'])/abs(float(a[0]['slope']))*100 for v in a]);rho=np.array([float(v['min_rho_inset']) for v in a])
    c=['#285889','#aa482f'][j];axs[0].plot(t,y,color=c,lw=1.8,label=['+0.60 rad','−0.60 rad'][j]);axs[1].plot(t,rho,color=c,lw=1.8)
    pk=np.argmax(y);axs[0].scatter(t[pk],y[pk],color=c,s=24,zorder=3)
    start=np.where(rho<-1e-5)[0][0];axs[1].scatter(t[start],rho[start],color=c,s=22,zorder=3)
axs[0].set(xlabel='Coordinate time',ylabel='Recovered inward slope (%)',title='Same initial ray, opposite phases',xlim=(0,.8))
axs[1].set(xlabel='Coordinate time',ylabel='Minimum sampled ordinary density',title='Negative density starts before peak benefit',xlim=(0,.8))
for ax in axs:ax.axhline(0,color='gray',lw=.8,ls='--');ax.grid(alpha=.2)
axs[0].legend(fontsize=8)
fig.savefig('phase_pair.png',dpi=220,metadata={'Software':'CP246'})
fields=['case','theta','alpha','contact','dx','cfl','initial_mass','inward_recovery','best_pre_density_fraction','after_full_pulse','first_inset_negative_density','anti_nodes','joint_derivative_nodes','Fmin','inset_rho_min','x0_best','t_best']
with open('summary.csv','w') as out:
    w=csv.DictWriter(out,fieldnames=fields);w.writeheader()
    for k,v in R.items():
        d=v['max_inward']
        w.writerow(dict(case=k,theta=v['theta'],alpha=v['alpha'],contact=v['on'],dx=v['dx'],cfl=v['cfl'],
            initial_mass=v['mADM'],inward_recovery=d['relative'],best_pre_density_fraction=v['best_pre_density_gate']['fraction'],after_full_pulse=d['at_end'],
            first_inset_negative_density=v['first_inset_density_below'],anti_nodes=v['anti_nodes'],joint_derivative_nodes=v['joint_derivative_nodes'],
            Fmin=v['margins'][1],inset_rho_min=v['margins'][2],x0_best=d['x0'],t_best=d['t']))
