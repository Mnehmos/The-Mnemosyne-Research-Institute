import numpy as np,json
from scipy.integrate import solve_ivp
from matplotlib import pyplot as plt
Q=.8; H=.1; r0=.39; mu0=.25
fg=lambda r,m:1-2*m/r+Q*Q/r**2
fr=lambda r,m:2*m/r**2-2*Q*Q/r**3
qgrid=[(0.,0.),(.4,0.),(1.,0.),(0.,.9),(.4,.9),(1.,.9)]
bo=(1-.5*H**2*r0**3-(Q*Q+mu0**2)/(2*r0))/mu0
v0=np.sqrt(bo**2-fg(r0,1.))
wi=mu0*fg(r0,1.)/(bo+v0)
Y0=[r0,np.log(wi),np.log(mu0),0.]
def mf(v,kind,eta,p):
 if kind=='pulse':
    s=np.clip(v/2,0,1)
    return 1+eta*s**3*(10-15*s+6*s**2),15*eta*s*s*(1-s)**2
 return 1+eta*(1-(1+v)**(1-p)),eta*(p-1)*(1+v)**(-p)
def run(k,rho,eta,p,kind,project=False,rtol=1e-11,step=.07):
 def parts(v,Y):
    r,lw,lm,t=Y; w=np.exp(lw); mu=np.exp(lm); z=np.exp(lw-lm)
    u=rho*mu0*(r/r0)**2; Z=2*(k-(1+k)*u/mu)
    m,j=mf(v,kind,eta,p)
    b=2*m-Q*Q/r-H*H*r**3-w
    F=-w/r+b*np.exp(lw-2*lm)
    return r,w,mu,z,u,Z,m,j,b,F
 def rhs(v,Y):
    r,w,mu,z,u,Z,m,j,b,F=parts(v,Y)
    dr=.5*((F if project else fg(r,m))-z*z)
    dw=fr(r,m)/2+2*j/w-w/(2*r**2)-(Q*Q/(2*r*r)-1.5*H*H*r*r+Z*b/r)*np.exp(Y[1]-2*Y[2])
    dm=j/w-Z*dr/r
    return [dr,dw,dm,z]
 def event(order):
    def g(v,Y):
        r,w,mu,z,u,Z,m,j,b,F=parts(v,Y)
        return b*r-mu*mu+order*w*r
    g.direction=-1
    return g
 sol=solve_ivp(rhs,(0,42),Y0,rtol=rtol,atol=rtol/10,dense_output=True,max_step=step,events=[event(-1),event(0),event(1)])
 assert sol.success
 t=np.linspace(0,42,841); Y=sol.sol(t)
 r,w,mu,z,u,Z,m,j,b,F=parts(t,Y)
 cc=float(np.max(np.abs(fg(r,m)-F)))
 assert cc<1e-8
 assert np.all(mu-u>0) and np.all(np.abs(Z)<=2+1e-12) and np.all((r>=.37)&(r<=.43)) and np.all((w>0)&(w<=.05))
 h=(mu-u)*(r/r0)**(2*k)
 # Independently integrate the cumulative heating for the gas energy invariant.
 from scipy.integrate import quad
 def heat(v):
    rr,ww,mm,zz,uu,zeta,ma,fl,bi,fo=parts(v,sol.sol(v))
    return fl/zz*(rr/r0)**(2*k)
 heat_stop=10 if eta else 5
 val=quad(heat,0,heat_stop,epsabs=1e-9,epsrel=2e-9,limit=280,points=[2] if kind=='pulse' else None)[0]
 Hs=parts(heat_stop,sol.sol(heat_stop))
 heat_error=abs((Hs[2]-Hs[4])*(Hs[0]/r0)**(2*k)-h[0]-val)/max(1.,abs(val))
 assert heat_error<2e-7,heat_error
 if eta and kind=='tail':
    assert all(len(x)==1 for x in sol.t_events) and sol.t_events[0][0]<sol.t_events[1][0]<sol.t_events[2][0]
    assert F[-1]<0 and z[-1]>0
 if kind=='pulse':
    assert all(len(x)==0 for x in sol.t_events)
 result=dict(k=k,vacuum_fraction=rho,dose=eta,tail_power=p,kind=kind,times=[x.tolist() for x in sol.t_events],
             log_mu_end=float(Y[2,-1]),late_log_slope=float((Y[2,-1]-Y[2,640])/10),R_end=float(r[-1]),F_end=float(F[-1]),
             max_constraint_error=cc,thermal_heat_resid=heat_error)
 return result,t,Y
rows=[]
fig,ax=plt.subplots(1,2,figsize=(8.0,2.7),layout='constrained')
for k,rho in qgrid:
 for kind,eta,p in [('pulse',1e-5,2),('tail',1e-5,2),('tail',1e-9,4)]:
    a,t,Y=run(k,rho,eta,p,kind)
    b,_,_=run(k,rho,eta,p,kind,True,3e-13,.035)
    assert abs(a['log_mu_end']-b['log_mu_end'])<2e-7
    assert all(len(x)==len(y) and all(abs(i-j)<4e-6 for i,j in zip(x,y)) for x,y in zip(a['times'],b['times']))
    a['crosscheck_times']=b['times'];rows.append(a)
    if (k,rho) in [(0.,0.),(1.,0.),(1.,.9)] and (kind,p) in [('pulse',2),('tail',2)]:
        ls='--' if kind=='pulse' else '-'
        ax[0].plot(t,Y[2]/np.log(10),ls,label=f'{kind}, k={k:g}, ρ={rho:g}')
        if kind=='tail':
            tv=a['times'][0][0]; ax[1].scatter([k],[tv],c='tab:red' if rho else 'tab:blue')
ax[0].set(xlabel='Advanced time v',ylabel='log10(shell rest energy)');ax[0].legend(fontsize=6)
for rho,c in [(0.,'tab:blue'),(.9,'tab:red')]:
    sel=[r for r in rows if r['vacuum_fraction']==rho and r['kind']=='tail' and r['tail_power']==2]
    ax[1].plot([r['k'] for r in sel],[r['times'][0][0] for r in sel],c=c,marker='o',label=f'vacuum fraction {rho:g}')
ax[1].set(xlabel='Thermal sound-speed squared',ylabel='First turn in advanced time');ax[1].legend(fontsize=7)
fig.savefig('pressure.png',dpi=220)
with open('result.json','w') as out:json.dump(rows,out,indent=2);out.write('\n')
for a in rows:
 print(a['k'],a['vacuum_fraction'],a['kind'],a['tail_power'],a['times'][0],a['late_log_slope'],a['thermal_heat_resid'])
