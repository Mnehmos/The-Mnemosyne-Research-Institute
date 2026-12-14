from pathlib import Path
import json, numpy as np, matplotlib.pyplot as plt
r=json.loads(Path('result.json').read_text());d=np.asarray(r['d'])
fig,ax=plt.subplots(1,2,figsize=(8.2,3.45),layout='constrained')
for k,c in [('2','#1b7290'),('3','#a4412d'),('10','#57438a')]:
    t=r['modes'][k]
    ax[0].semilogx(d,t['regular']['p_hprime'],'--',c=c,lw=1.1)
    ax[0].semilogx(d,t['generic']['p_hprime'],'-',c=c,lw=1.5,label='n='+k)
    ax[1].loglog(d,abs(np.asarray(t['regular']['electric_Weyl'])),'--',c=c,lw=1.1)
    ax[1].loglog(d,abs(np.asarray(t['generic']['electric_Weyl'])),'-',c=c,lw=1.5,label='n='+k)
ax[0].axhline(.25,c='0.4',lw=1,ls=':');ax[0].legend(fontsize=9)
ax[1].loglog(d,.03125/d**2,':',c='black',label=r'$1/(32\delta^2)$');ax[1].legend(fontsize=9)
ax[0].set(ylabel=r'Reduced tensor momentum $p h^\prime$',title='Nonzero momentum survives')
ax[1].set(ylabel=r'Electric Weyl magnitude $|{\cal E}|$ ($a_*=1$)',title='Tidal curvature grows')
for a in ax:a.set(xlabel=r'Remaining conformal time $\delta$');a.invert_xaxis();a.grid(alpha=.18)
fig.savefig('tensors.png',dpi=180)
