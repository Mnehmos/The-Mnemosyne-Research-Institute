"""Compare local optical minima on matched center-proper times."""
import os,json,numpy as np
os.environ.setdefault('MPLCONFIGDIR','/tmp/ernest-cp118-mpl')
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
def ld(s):return json.load(open('result_'+s+'.json'))
def arr(a,key):return [j[key] for j in a['hist']]
items=[('r1024','g1024','Pressure law with trace switch',(.54,.671)),('rc1024','gc1024','Positive-trace pressure law',(.67,.795))]
fig,axs=plt.subplots(1,2,figsize=(7.2,2.65),sharey=True)
for a,(i,j,title,lim) in zip(axs,items):
 x,y=ld(i),ld(j); t=arr(x,'tJ');g=arr(y,'tJ')
 a.plot(g,arr(y,'outJ_min'),color='#5a606d',lw=1.6,label="GR")
 a.plot(t,arr(x,'outE_min'),color='#08768a',lw=1.5,ls='--',label="R² / Einstein area")
 a.plot(t,arr(x,'outJ_min'),color='#a43f56',lw=2,label="R² / Jordan area")
 a.axhline(0,c='#999999',lw=.7)
 a.set(xlim=lim,ylim=(-.25,.20),xlabel="Central physical proper time",title=title)
 a.tick_params(labelsize=8)
 a.title.set_size(9);a.xaxis.label.set_size(9)
 a.spines[['left','top','right']].set_visible(False)
axs[0].set_ylabel("Minimum outward null slope\n(Einstein energy normalized to one)")
axs[0].yaxis.label.set_size(8)
axs[1].legend(loc="lower left",fontsize=7.3,frameon=False)
fig.subplots_adjust(left=.12,right=.985,bottom=.21,top=.85,wspace=.15)
fig.savefig("trapping-clock.png",dpi=192)
