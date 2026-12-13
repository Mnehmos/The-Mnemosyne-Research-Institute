import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from math import e
from scipy.optimize import brentq
import json
def G(y):return .5*np.log1p(y*y)-1+y*np.arctan(1/y)
R=np.linspace(.025,e-.0001,380)
ys=[brentq(lambda y:G(y)+np.log(r),1e-12,10/r) for r in R]
fig,ax=plt.subplots(figsize=(6.7,2.47))
ax.plot(R,R*np.array(ys),lw=2,c="#285d7a",label="Weak-coupling curve")
ax.plot([e,4.],[0,0],c="#285d7a",lw=2)
ax.axvline(e,c="#b0503d",ls="--",lw=1.1,label=r"Stability edge at $e$")
d=json.load(open("frozen.json"))["weak_roots"]
for L, c in [(2.,'#3b876c'),(4.,'#a45a3b')]:
 a=[x for x in d if x["L"]==L and x["k"]==.075]
 ax.plot([x["R"] for x in a],[x.get("im_over_2q",0)*x["R"] for x in a],"o",mfc="none",c=c,
         label=f"Frozen calculation, λ={L:g}")
ax.set(xlabel=r"Total pair momentum in zero-momentum growth units, $2q/\gamma_0$",
       ylabel=r"Growth rate / $\gamma_0$",xlim=(0,4.02),ylim=(-.04,1.075))
ax.grid(color=".88")
ax.legend(loc="upper right",frameon=False,fontsize=7.7)
fig.tight_layout(pad=.42)
fig.savefig("moving-pair-edge.png",dpi=185)
