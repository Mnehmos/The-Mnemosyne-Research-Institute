import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from spectral import Bround,Bflat,exact_round
from clock import dwell
fig,ax=plt.subplots(1,2,figsize=(7.15,2.55))
n=np.arange(1,32)
n=np.r_[n,np.geomspace(32,1200,150).astype(int)]
x=np.unique(n)+.5
y=np.array([exact_round(v)[0] for v in x])
ax[0].semilogx(x,y,color="#2b637e",lw=2,label="Round sphere, exact counts")
ax[0].axhline(Bround,color="#a44d47",ls="--",label="All-radius sphere ceiling")
ax[0].axhline(Bflat,color=".38",ls=":",label="Flat continuum ceiling")
ax[0].set(xlabel=r"Sphere radius × cutoff, $R\Lambda$",ylabel=r"Ceiling coefficient $B$")
ax[0].legend(frameon=False,fontsize=7)
d=np.linspace(.001,.5,180)
for z,c,nm in [(0.,"#555555","Radiation control"),(.01,"#286c80",r"Bound at $\zeta_f=.01$"),(.05,"#a65645",r"Bound at $\zeta_f=.05$")]:
 ax[1].plot(d,[dwell(v,Bround*z) for v in d],lw=1.7,c=c,label=nm)
ax[1].set(xlabel="Fractional radius contraction",ylabel="Time / initial radius")
ax[1].legend(frameon=False,fontsize=7,loc="lower right")
for a in ax:a.grid(alpha=.25)
fig.tight_layout(pad=.6)
fig.savefig('all-state-bound.png',dpi=190)
