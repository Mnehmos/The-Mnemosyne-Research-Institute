import csv,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
r=json.load(open('results.json'))
i=next(i for i,z in enumerate(r) if z['beta']==.05 and z['dx']==.005 and z['cfl']==.125)
def get(f):
 return np.array([[float(q[k]) for k in q] for q in csv.DictReader(open(f)) if int(q['case'])==i])
e=get('tracks.csv');c=get('charge_tracks.csv')
fig,(a,b)=plt.subplots(1,2,figsize=(8.2,2.7),layout='constrained')
sel=e[:,1]<=.18; q=c[:,1]<=.18
a.plot(e[sel,1],e[sel,4],label='Energy-frame flow',color='#1a6597')
a.plot(c[q,1],c[q,4],label='Conserved charge',color='#b75b25')
a.axhline(0,c='0.35',lw=.65);a.legend(loc='lower left',fontsize=8,frameon=False)
a.set(xlabel='Coordinate time (model units)',ylabel='Invariant areal velocity')
b.plot(e[:,1],e[:,-2],label='Outgoing',color='#238366')
b.plot(e[:,1],e[:,-1],label='Ingoing',color='#775190')
b.axhline(0,c='0.35',lw=.65); b.legend(loc='center right',fontsize=8,frameon=False)
b.set(xlabel='Coordinate time (model units)',ylabel='Affine radial slopes')
for ax in [a,b]:
 ax.axvline(r[i]['turn_time'],lw=.7,c='.55',ls=':')
 ax.grid(alpha=.2)
fig.savefig('flows.png',dpi=160,metadata={'Software':'CP249'})
