import json, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as p
r=json.load(open('result.json'));fig,ax=p.subplots(1,2,figsize=(8.1,2.65),layout='constrained')
colors={'baseline':'#087276','phase':'#AF562A','amplitude':'#555C8A'}; labels={'baseline':'Original contact on','phase':'Contact off; radial stress matched','amplitude':'Contact off; initial density matched'}
for k,l in labels.items():
 z=next(v for v in r if v['kind']==k and v['lam']==(1 if k=='baseline' else 0) and v['dx']==.0025)
 D=np.array(z['curve']);c=colors[k]
 ax[0].plot(D[:,0],D[:,2],color=c,lw=1.6,label=l)
 ax[1].plot(D[:,0],D[:,1],color=c,lw=1.6)
 if z['entry']:
  ax[0].axvspan(z['entry'][0],z['exit'][0],color=c,alpha=.075)
  ax[1].scatter(z['entry'],z['outgoing_at_inward_entry'],color=c,s=17,zorder=5)
for a in ax:a.set_xlabel('Coordinate time on the same inward ray');a.axhline(0,color='#999',ls='--',lw=.7);a.grid(alpha=.15)
ax[0].set_ylabel('Incoming affine radius slope');ax[1].set_ylabel('Outgoing affine radius slope')
ax[0].legend(loc='lower left',frameon=False,fontsize=7)
fig.savefig('control_rays.png',dpi=185)
