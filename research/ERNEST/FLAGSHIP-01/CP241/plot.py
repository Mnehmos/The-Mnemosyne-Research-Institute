import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
j=json.load(open('result.json'));r=min(j['runs'],key=lambda z:z['dx']);z=np.array(r['center_series'])
fig,ax=plt.subplots(1,2,figsize=(9.2,2.6))
ax[0].plot(z[:,0],z[:,1],label='outgoing slope')
ax[0].plot(z[:,0],z[:,2],label='inward slope')
ax[0].axhline(0,color='k',lw=.6)
ax[0].axvline(r['t_cross'],color='gray',ls='--',lw=1)
ax[0].set(xlabel='coordinate time',ylabel='rescaled null slope')
ax[0].legend(loc='lower left',fontsize=8)
ax[1].plot(z[:,0],z[:,3]/z[:,5],label='actual angular term / curvature')
ax[1].plot(z[:,0],z[:,4]/z[:,5],label='best possible term at fixed norm')
ax[1].axhline(1,color='k',ls='--',lw=.8,label='threshold')
ax[1].set(xlabel='coordinate time',ylabel='ratio in mixed equation',ylim=(-.1,1.15))
ax[1].legend(loc='center right',fontsize=7)
fig.tight_layout()
fig.savefig('cp241.png',dpi=180)
