import numpy as np,matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
a=np.loadtxt('unprojected_3.csv',delimiter=',');b=np.loadtxt('mesh_3.csv',delimiter=',')
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.facecolor':'white','axes.titleweight':'bold'})
f,axs=plt.subplots(ncols=2,figsize=(8.8,2.05),layout='constrained')
l0,l1=axs
ke=(a[:,0]>=.48)&(a[:,0]<=1.08)
l0.plot(a[ke,0],a[ke,2]*1e4,color='#006479',lw=1.9,label='Geometry rebuilt')
l0.plot(b[ke,0],b[ke,2]*1e4,color='#ce805d',lw=1.6,ls='--',label='Spectral preparation')
l0.axhline(0,c='#687382',lw=.85);l0.axvline(.9,c='#b7bec5',ls=':',lw=1)
l0.set(xlabel='Coordinate time',ylabel='Inward slope change × 10⁴',title='Weakening ends when the curve crosses zero')
l0.legend(frameon=False,loc='lower left',fontsize=8)
l1.plot(a[:,0],a[:,4],c='#006479',lw=2,label='Inward light')
l1.plot(a[:,0],a[:,5],c='#6a5fa6',lw=2,label='Outward light')
l1.axhline(0,c='#687382',lw=.85,ls='--');l1.set(xlabel='Coordinate time',ylabel='Actual affine slope',title='Neither ray changes direction',ylim=(-1.18,1.18));l1.legend(frameon=False,loc='center right',fontsize=8)
for k in axs:k.grid(alpha=.18)
f.savefig('affine_trace.png',dpi=215);plt.close(f)
