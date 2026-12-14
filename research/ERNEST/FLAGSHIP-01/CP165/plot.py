from pathlib import Path
import numpy as np,json,matplotlib.pyplot as plt
q=json.loads(Path('result.json').read_text()); t=np.array(q['t']);a=np.array(q['null_order2'])
b=np.array(q['full_epsilon05'])/.05**2
g=q['perturbation']; base=g['rho']+g['pressure_population']
fig,ax=plt.subplots(figsize=(8.3,2.65),layout='constrained')
ax.plot(t,1e5*a,label=r'Quadratic response / $\epsilon^2$',c='#246782')
ax.plot(t,1e5*b,'--',label=r'Full evolution / $\epsilon^2$, $\epsilon=0.05$',c='#a6492d')
ax.axhline(base*1e5,lw=1.1,c='0.43',ls=':',label='Quadratic population, no coherence')
ax.axhline(0,lw=.6,c='0.5');ax.set_xlim(12,31)
ax.set(xlabel=r'Time ($m^{-1}$); source off after 12',ylabel=r'$10^5\,T_{kk}/(m^4\epsilon^2)$',title='The negative intervals alternate with positive ones')
ax.legend(fontsize=8,ncol=3,loc='upper right')
ax.grid(alpha=.2)
fig.savefig('pulse.png',dpi=183)
