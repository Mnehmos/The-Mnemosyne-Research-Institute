import numpy as np,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=json.load(open('results.json'));i=next(i for i,q in enumerate(R) if q['beta']==.025 and q['dx']==.0025 and q['cfl']==.125)
s=np.genfromtxt('strips.csv',delimiter=',',names=True);s=s[s['case']==i]
v=R[i]['all_events_and_paths_with_positive_ray_tube']
fig,(a,b)=plt.subplots(1,2,figsize=(8.8,2.75),layout='constrained')
for ax in (a,b):
 ax.axvspan(v[0],v[1],color='#c5dbe5',alpha=.45,label='Coincident flow/optical window')
 ax.axhline(0,c='.45',lw=.6);ax.grid(alpha=.18);ax.set_xlabel('Coordinate time (model units)')
a.plot(s['t'],s['min_path_vE'],color='#286e9e',label='Energy frame, min over paths')
a.plot(s['t'],s['min_path_vN'],color='#ad5f39',label='Charge frame, min over paths')
a.set(ylim=(-.04,.79),ylabel='Minimum outward areal velocity')
a.legend(loc='upper left',fontsize=7,frameon=True)
b.plot(s['t'],s['max_ledger_plus'],label='Outgoing, largest slope change',color='#147972')
b.plot(s['t'],s['max_ledger_minus'],label='Incoming, largest slope change',color='#6f559d')
b.set_ylabel('Integrated change in affine slope')
b.legend(loc='lower left',fontsize=7,frameon=True)
fig.savefig('band.png',dpi=170,metadata={'Software':'CP250'})
