import json,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
from pulse import limit
o=json.loads(Path('follow.json').read_text()); b=json.loads(Path('broad.json').read_text())
thin=next(r for r in o if r['delta']==.001 and r['lam']==2 and r['n']==384)
base=next(r for r in o if r['delta']==.001 and r['lam']==0 and r['n']==384)
def arr(r,k):return np.array([z[k] for z in r['history']])
plt.rcParams.update({'font.size':9.5,'axes.spines.right':False,'axes.spines.top':False})
f,ax=plt.subplots(1,2,figsize=(8.8,3.35),gridspec_kw={'width_ratios':[1,1]})
A,B=ax
A.plot(arr(thin,'s'),arr(thin,'u'),color='#146377',lw=2,label='Thin layer, evolved')
A.plot(arr(base,'s'),arr(base,'u'),color='#535e64',lw=1.2,ls='--',label='No layer, same short clock')
tt=np.linspace(0,2.08,110)
A.plot(tt,limit(tt,0,2,.1),color='#aa5f2e',lw=.9,ls=':',label='Acoustic limit')
A.axhline(0,color='#777',lw=.7)
lo,hi=thin['crossings']
A.axvspan(lo,hi,color='#83bcbe',alpha=.18)
A.axvline(3**.5,color='#999',ls=':',lw=.6)
A.set(xlim=(0,2.12),xlabel='Scaled local time',ylabel='Central shell velocity / time unit',title='A · Imposed thin pressure layer')
A.legend(loc='lower left',fontsize=7,frameon=False)
for d,cc in [(.03,'#146377'),(.1,'#aa5f2e')]:
 r=next(q for q in b if q['delta']==d and q['n']==192)
 tx=arr(r,'s')*r['physical_unit']
 B.plot(tx,arr(r,'minF_ratio'),lw=1.6,c=cc,label=f'Initial gap {d:g}')
 B.scatter(tx[-1],arr(r,'minF_ratio')[-1],c=cc,marker='o',s=15)
B.axhline(0,color='#6c6c6c',lw=.8,ls='--')
B.text(.34,.049,'marginal sphere',fontsize=7.7,color='#555')
B.set(xlabel='Coordinate time in radius units',ylabel='Minimum gap / initial central gap',title='B · Broad profiles without a layer',ylim=(-.055,1.05))
B.legend(loc='upper right',fontsize=7.5,frameon=False)
f.tight_layout();f.savefig('pressure_pulse.png',dpi=220)
