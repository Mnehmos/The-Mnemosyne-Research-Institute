import csv,json
import numpy as np
from matplotlib import pyplot as plt
R=json.load(open('runs.json'));data=list(csv.DictReader(open('time_series.csv')))
f,ax=plt.subplots(1,2,figsize=(8.1,2.73),layout='constrained')
c=['#286181','#876287','#ac4c37']
for i,theta in enumerate([.10,.35,.65]):
    k=f'0.005_{theta:.2f}_1_0.250'
    grp=[r for r in data if r['case']==k and float(r['time'])<=.10+1e-6]
    t=np.array([float(r['time']) for r in grp]);pts=np.array([int(r['actual_joint']) for r in grp])
    ax[0].plot(t,.005*pts,label=rf'$\theta={theta:.2f}$',c=c[i],lw=1.7)
    z=R[k]['total_nodes'];na=z['independent_caps_pass']; nb=z['sharp_excludes'];nc=z['actual_joint']
    ax[1].bar(i,nb/na,color=c[i],width=.54,alpha=.90)
    ax[1].text(i,nb/na+.015,f'{nb:,} of {na:,}',ha='center',fontsize=8)
ax[0].set(xlabel='Coordinate time',ylabel='Qualifying width proxy',title='Positive derivatives do not imply expansion')
ax[0].legend(fontsize=8);ax[0].grid(alpha=.23)
ax[1].set(xticks=[0,1,2],xticklabels=['0.10','0.35','0.65'],xlabel='Initial phase angle',ylabel='Fraction excluded',title='Sharp joint cap vs separate maxima',ylim=(0,.66))
ax[1].grid(axis='y',alpha=.23)
f.savefig('joint_caps.png',dpi=220,metadata={'Software':'CP245'})
