import numpy as np,json
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from matplotlib import pyplot as plt
R0=.39; mu0=.25; Q=.8; H=.1
rminus=Q*Q/(1+np.sqrt(1-Q*Q))
kap0=(1+np.sqrt(1-Q*Q)-rminus)/(2*rminus*rminus)
D0=rminus**2*(1-H*H*rminus*rminus)
sstar=np.log(D0/mu0**2-1)/kap0
F0=(R0-1-np.sqrt(1-Q*Q))*(R0-rminus)/R0**2
bo0=(1-.5*H**2*R0**3-(Q*Q+mu0**2)/(2*R0))/mu0
W0=mu0*F0/(bo0+np.sqrt(bo0*bo0-F0))
initial=[R0,np.log(W0),np.log(mu0)]
def integrate(eta,p,end,rtol,step):
 def parts(v,X):
    r,lw,lm=X; w=np.exp(lw); z=np.exp(lw-lm)
    j=eta*(p-1)*(1+v)**(-p)
    m=1+eta*(1-(1+v)**(1-p))
    N=2*m*r-Q*Q-H*H*r**4
    f=(-w/r)+(N/r-w)*np.exp(lw-2*lm)
    return r,w,z,j,m,N,f
 def ode(v,X):
    r,w,z,j,m,N,f=parts(v,X)
    wr=(m*r-Q*Q)/r**3+2*j/w-w/(2*r*r)-(Q*Q/(2*r*r)-1.5*H*H*r*r)*np.exp(X[1]-2*X[2])
    return [(f-z*z)/2,wr,j/w]
 sol=solve_ivp(ode,(0,end),initial,dense_output=True,rtol=rtol,atol=rtol/10,max_step=step)
 assert sol.success
 return sol,parts
vac,_=integrate(0.,2,24.,3e-13,.045)
logc=vac.sol(22.)[1]+kap0*22.
assert abs(vac.sol(24.)[1]+kap0*24.-logc)<1e-9
anchor=np.exp(logc)
def run(ex,p,rtol,step):
 eta=10.**(-ex)
 rhs=np.log(anchor*kap0/(2*eta*(p-1)))
 T=brentq(lambda t:kap0*t-p*np.log1p(t)-rhs, p/kap0+1,250.)
 sol,parts=integrate(eta,p,T+4,rtol,step)
 def condition(s,k):
    X=sol.sol(s);r,w,z,j,m,N,f=parts(s,X)
    return N-np.exp(2*X[2])-k*r*w
 ev=[brentq(lambda v:condition(v,k),T-2,T+3,xtol=5e-14) for k in [2,1,0]]
 r,w,z,j,m,N,f=parts(ev[0],sol.sol(ev[0]))
 width_pred=rminus*w/(kap0*(D0-mu0**2))
 shifts=np.array([-1.3,-.65,0.,.65,1.3])
 Y=sol.sol(T+shifts)
 model_mu=mu0*np.sqrt(1+np.exp(kap0*shifts))
 err=np.max(np.abs(np.exp(Y[2])/model_mu-1))
 denom=2*eta*(p-1)*(1+T)**(-p)/kap0
 w_model=(1+np.exp(-kap0*shifts))
 ew=np.max(np.abs(np.exp(Y[1])/denom/w_model-1))
 dy=np.array(ev)-T
 gaps=np.diff(ev)
 gaprel=gaps/width_pred if width_pred>1e-12 else [np.nan,np.nan]
 record=dict(p=p,exponent=ex,eta=eta,T=T,event_times=ev,event_shifts=dy.tolist(),width_pred=width_pred,
             resolved_gap_ratios=[float(x) if np.isfinite(x) else None for x in gaprel],
             sampled_mu_max_rel_error=float(err),sampled_w_max_rel_error=float(ew),turn_mu=float(np.exp(sol.sol(ev[0])[2])))
 return record,(shifts,np.exp(Y[2]),model_mu)
rows=[]
fig,axs=plt.subplots(1,2,figsize=(7.8,2.8),layout='constrained')
for p in [2,4]:
 for ex in [7,9,14,22,35,50,70]:
    z,vals=run(ex,p,3e-12,.09)
    z2,_=run(ex,p,3e-13,.035)
    assert abs(z['event_shifts'][0]-z2['event_shifts'][0])<1e-8
    rows.append(z)
 axs[0].plot([r['exponent'] for r in rows if r['p']==p],[r['event_shifts'][0] for r in rows if r['p']==p],'o-',label=f'p={p}')
 for ex in [7,22,70]:
    y,vals=run(ex,p,3e-12,.09)
    if p==2:axs[1].plot(vals[0],vals[1],'o-',label=f'dose 10^(-{ex})')
axs[0].axhline(sstar,ls='--',color='gray',label='Limiting phase')
axs[0].set(xlabel='−log10(tail dose)',ylabel='Turn time minus crossover time')
axs[1].plot(vals[0],vals[-1],color='k',ls='--',label='Limiting law')
axs[1].set(xlabel='Advanced time relative to crossover',ylabel='Shell rest energy')
for a in axs:a.legend(fontsize=7)
fig.savefig('crossover.png',dpi=220)
with open('result.json','w') as out:
 json.dump(dict(vacuum_C=anchor,kappa=kap0,D0=D0,limit_shift=sstar,rows=rows),out,indent=2);out.write('\n')
print(anchor,kap0,D0,sstar)
for k in rows:print(k['p'],k['exponent'],k['event_shifts'][0],k['resolved_gap_ratios'],k['sampled_mu_max_rel_error'],k['sampled_w_max_rel_error'])
