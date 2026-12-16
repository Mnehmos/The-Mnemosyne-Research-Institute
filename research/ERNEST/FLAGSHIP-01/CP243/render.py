import csv,json
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
data=json.loads(Path('frozen.json').read_text())['rows']
with open('frozen_summary.csv','w',newline='') as g:
 cs=csv.writer(g);cs.writerow(['width','frequency_cap','modes','mean','unmatched','density_tolerance_5pct','density_exact','positive_channel_plus_tail'])
 for d in data:
  cs.writerow([d['width'],d['cap'],d['modes'],d['no_conditions'],d['minimax_unmatched'],d['minimax_match5'],d['minimax_match0'],d['tail_check']['combined']])
f,a=plt.subplots(1,2,figsize=(8.8,3.25),layout='constrained')
r=np.geomspace(.035,8,260)
a[0].semilogx(r,r*r/(1+r*r),lw=2,c='#286498')
a[0].scatter([.1,1,2],[.01/1.01,.5,.8],c='#286498',s=12,zorder=3)
a[0].set(xlabel='Frequency spread / mean excess above threshold',ylabel='Allowed fraction of spinor norm',title='Exact spectral-variance cap',ylim=(-.015,1.025))
a[0].grid(alpha=.24)
cv=json.loads(Path('confirm.json').read_text())
x=np.array(cv[0]['curve']);center=cv[0]['s'];X=x[:,0]-center
a[1].plot(X,x[:,-2],label='Cross-ray derivative',lw=1.6,c='#21678F');a[1].plot(X,x[:,-1],label='Own-ray derivative',lw=1.6,c='#B14E33')
a[1].axvspan(-.06,.06,alpha=.12,color='#D19C30',label='Width-0.12 gate')
a[1].axhline(0,ls=':',linewidth=.9,color='#444')
a[1].set(xlabel='Proper distance from selected interval center',ylabel='Initial slope derivative',title='Best reconstructed near-marginal interval')
a[1].legend(loc='lower right',fontsize=7.4,frameon=False);a[1].grid(alpha=.21)
for x in a:x.spines[['top','right']].set_visible(False)
f.savefig('cp243.png',dpi=195)
