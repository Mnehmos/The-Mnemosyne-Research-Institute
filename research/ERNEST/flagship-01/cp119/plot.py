import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from verify import bounds, closed

bands=np.geomspace(1.01,10000,140)
z=.1; y=.2
flat=np.array([bounds(z,1,l,y)["logcap"] for l in bands])
naive=np.array([bounds(z,1,l,y)["naive_logcap"] for l in bands])
clos=np.array([closed(z,1,l,y)["logcap"] for l in bands])
multi=np.array([closed(z,10,l,y)["logcap"] for l in bands])
fig,ax=plt.subplots(figsize=(7.2,2.75))
ax.loglog(bands,naive,"--",c=".42",label="Unweighted bound, flat, 1 flavor")
ax.loglog(bands,clos,c="#a84733",lw=2,label="Weighted, curved turnaround, 1 flavor")
ax.loglog(bands,flat,c="#235c87",lw=2,label="Weighted, flat, 1 flavor")
ax.loglog(bands,multi,c="#448778",lw=2,label="Weighted, curved turnaround, 10 flavors")
ax.set_xlabel(r"Pooled bandwidth $\lambda=\Lambda/p_f$")
ax.set_ylabel("Upper bound on log amplitude gain")
ax.grid(which="major",color=".88")
ax.legend(frameon=False,loc="upper left",fontsize=7.7)
fig.tight_layout(pad=.4)
fig.savefig("pair-clock.png",dpi=186)
