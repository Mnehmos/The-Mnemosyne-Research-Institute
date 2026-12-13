"""Exact dust reference: apparent radii and one initially outgoing null ray."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from pg import profile
M,Mp,Ts,X0,ah=profile(.20,1.45)
T,ac,Rc=ah
A=lambda a: Ts(a)-(4/3)*M(a)
t=np.linspace(T+1e-8,.97,160)
inner=np.array([2*M(brentq(lambda x:A(x)-s,.000001,ac)) for s in t])
outer=np.array([2*M(brentq(lambda x:A(x)-s,ac,8.)) for s in t])
f=lambda t,z:1-X0(t,np.asarray(z))[3]
def zero(t,z):return float(f(t,z)[0])
sol=solve_ivp(f,(.82,.97),[.62],events=zero,dense_output=True,rtol=1e-11,atol=1e-13,max_step=.004)
cross=float(sol.t_events[0][0]);ray_t=np.linspace(.82,.97,140);ray=sol.sol(ray_t)[0]
fig,ax=plt.subplots(figsize=(6.5,2.55))
fig.patch.set_facecolor("white")
ax.fill_between(np.r_[T,t],np.r_[Rc,inner],np.r_[Rc,outer],color="#edd9df",label="Future-trapped spheres")
ax.plot(np.r_[T,t],np.r_[Rc,inner],color="#9f435f",lw=1)
ax.plot(np.r_[T,t],np.r_[Rc,outer],color="#9f435f",lw=1)
ax.plot(ray_t,ray,color="#08768a",lw=2.1,label="Initially outward light ray")
ax.scatter([cross],[float(sol.sol(cross)[0])],color="#123243",s=26,zorder=5)
ax.annotate("Outward slope becomes zero",xy=(cross,float(sol.sol(cross)[0])),xytext=(.83,.80),
            arrowprops=dict(arrowstyle="-",color="#123243"),fontsize=8,color="#123243")
ax.set(xlim=(.82,.973),ylim=(.12,.91),xlabel="Central proper time",ylabel="Areal radius")
ax.legend(loc="lower left",frameon=False,fontsize=8)
ax.tick_params(labelsize=8);ax.xaxis.label.set_size(9);ax.yaxis.label.set_size(9)
ax.spines[["top","right"]].set_visible(False)
fig.subplots_adjust(left=.11,right=.97,bottom=.20,top=.97)
fig.savefig("dust-trapping.png",dpi=190)
