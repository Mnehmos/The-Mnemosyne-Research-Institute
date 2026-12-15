import json, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
q=json.load(open('result.json')); fig,axs=plt.subplots(1,2,figsize=(8,2.45),layout='constrained')
for on,color in [(True,'#0B6A68'),(False,'#9C4C24')]:
 r=next(z for z in q if z['theta']==.65 and z['on']==on and z['dx']==.005)
 a=np.array(r['series'][0]); name='Axial contact on' if on else 'Contact off'
 axs[0].plot(a[:,0],a[:,3],color=color,lw=1.7,label=name)
 axs[1].plot(a[:,0],a[:,2],color=color,lw=1.7,label=name)
for ax in axs:ax.axhline(0,color='#969696',ls='--',lw=.8);ax.set_xlabel('Conformal coordinate time');ax.grid(alpha=.16)
axs[0].set_ylabel('Local inward null stress')
axs[0].legend(loc='best',fontsize=8,frameon=False)
axs[1].set_ylabel('Affine areal-radius slope')
axs[1].set_ylim(-1.095,.06)
fig.savefig('cp233_rays.png',dpi=190)
