import json,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as p
r=json.load(open('result.json'));F=json.load(open('selfsolve.json'));c=np.array(r['rows'][-1]['curve'])
fig,ax=p.subplots(1,2,figsize=(8.25,2.65),layout='constrained')
ax[0].plot(c[:,1],c[:,4],color='#7A462C',label='Original phase-prepared shell',lw=1.6)
ax[0].plot(c[:,1],c[:,8],color='#176E6B',label='Positive projection, same metric',lw=1.6)
ax[0].set_xlabel('Areal radius on reference slice');ax[0].set_ylabel('Initial radial null stress')
s=next(x for x in F if x['scale']==.475 and 'evolution' in x);q=np.array(s['evolution'][-1]['curve'])
ax[1].plot(q[:,0],q[:,8],color='#176E6B',label='Outward slope',lw=1.6)
ax[1].plot(q[:,0],q[:,9],color='#B54D29',label='Inward slope at same events',lw=1.6)
ax[1].set_xlabel('Time on initially outward ray');ax[1].set_ylabel('Affine radius slope')
for a in ax:a.axhline(0,ls='--',lw=.7,color='#888');a.legend(loc='best',fontsize=7,frameon=False);a.grid(alpha=.16)
fig.savefig('spectral_rays.png',dpi=180)
