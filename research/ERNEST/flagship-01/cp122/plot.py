import json,numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
j=json.load(open('dynamics.full.json'))
fig,a=plt.subplots(1,2,figsize=(7.15,2.85))
for r,c in zip(j["ramp"],["#325c88","#759db6","#459079","#a4644c","#888888"]):
 q=np.asarray(r["history"]);t=q[:,0]-r['duration']
 a[0].plot(t,q[:,2]*1e6,color=c,lw=1.45,label=f"Ramp {r['duration']:g}")
a[0].axvline(0,color=".45",ls=":",lw=.9)
a[0].axhline(0,color=".42",lw=.55)
a[0].set(xlabel="Conformal time from ramp end",ylabel=r"Block null stress × $a^4 V_c 10^6$",xlim=(-.12,1.06))
a[0].legend(frameon=False,fontsize=6.7,ncol=2,loc='upper left')
r=j['dust'][-1];d=np.asarray(r['history'])
a[1].plot(d[:,0],d[:,1],color='#b15846',lw=1.7,label="Radius")
a[1].set(xlabel="Proper time / initial radius",ylabel="Radius / initial radius")
ax=a[1].twinx()
ax.plot(d[:,0],d[:,4]*1e6,color='#248271',lw=1.5,ls='--',label="Block null stress")
ax.set_ylabel(r"Block null stress × $a^4 V_c 10^6$")
ax.legend(frameon=False,fontsize=7,loc='lower left')
a[1].legend(frameon=False,fontsize=7,loc='upper right')
for ax in a:ax.grid(alpha=.25)
fig.tight_layout(pad=.55)
fig.savefig('quartet-pressure.png',dpi=185)
