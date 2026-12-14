import numpy as np
from scipy.integrate import solve_ivp
from matplotlib import pyplot as plt
import json
Q=.8; H=.1; r0=.39; mu0=.25
def fg(r,m): return 1.-2*m/r+Q*Q/r**2
def fr(r,m): return 2*m/r**2-2*Q*Q/r**3
def pulse(v,eta):
    s=np.clip(v/2,0,1)
    return 1+eta*s**3*(10-15*s+6*s**2), 15*eta*s*s*(1-s)**2
def mfun(v,kind,eta,p):
    if kind=='pulse':return pulse(v,eta)
    return 1+eta*(1-(1+v)**(1-p)),eta*(p-1)*(1+v)**(-p)
def run(kind,eta,p,rtol=2e-11,project=False,maxstep=.08):
    bo=(1-.5*H**2*r0**3-(Q*Q+mu0**2)/(2*r0))/mu0
    v0=np.sqrt(bo**2-fg(r0,1.))
    z0=fg(r0,1.)/(bo+v0)
    Y0=[r0,np.log(mu0*z0),np.log(mu0),0.]
    def terms(v,Y):
        r,lw,lm,t=Y
        w=np.exp(lw); z=np.exp(lw-lm)
        m,flux=mfun(v,kind,eta,p)
        Fpost=-w/r+(2*m-H**2*r**3-Q**2/r-w)*np.exp(lw-2*lm)
        return r,w,z,m,flux,Fpost
    def rhs(v,Y):
        r,w,z,m,flux,Fpost=terms(v,Y)
        dR=.5*((Fpost if project else fg(r,m))-z*z)
        dW=fr(r,m)/2+2*flux/w-w/(2*r**2)-(Q*Q/(2*r**2)-1.5*H**2*r*r)*np.exp(Y[1]-2*Y[2])
        return [dR,dW,flux/w,z]
    def turn(v,Y):
        r,w,z,m,flux,Fpost=terms(v,Y)
        return Fpost-z*z
    turn.direction=-1
    def trapped(v,Y):
        return terms(v,Y)[-1]
    trapped.direction=-1
    def sign(v,Y):
        a=terms(v,Y)
        return a[-1]+a[2]**2
    sign.direction=-1
    sol=solve_ivp(rhs,(0,45),Y0,rtol=rtol,atol=rtol/10,dense_output=True,max_step=maxstep,events=[turn,trapped,sign])
    assert sol.success
    v=np.linspace(0,45,901);Y=sol.sol(v)
    r,W,z,m,fl,Fpost=terms(v,Y)
    rmi=Q*Q/(m+np.sqrt(m*m-Q*Q))
    ini=fg(r[0],m[0])
    cc=np.max(np.abs(fg(r,m)-Fpost)); assert cc<3e-9,cc
    vp=(Fpost-z*z)/(2*z); bp=(Fpost+z*z)/(2*z)
    bi=bp+np.exp(Y[2])/r
    assert np.all(bi>0) and np.all(z>0)
    if kind=='tail' and eta:
        for evs in sol.t_events:assert len(evs)==1
        assert sol.t_events[0][0]<sol.t_events[1][0]<sol.t_events[2][0]
        assert Fpost[-1]<0 and z[-1]>0 and 1-H**2*r[-1]**2>0
    if kind=='pulse' or eta==0:
        assert len(sol.t_events[0])==len(sol.t_events[1])==0
    minf=Q*Q/((1+eta)+np.sqrt((1+eta)**2-Q*Q))
    kap=((1+eta)+np.sqrt((1+eta)**2-Q*Q)-minf)/(2*minf**2)
    b=dict(kind=kind,eta=eta,p=p,turns=[x.tolist() for x in sol.t_events],tau_at45=float(Y[3,-1]),
           R_at45=float(r[-1]),rminus_at45=float(rmi[-1]),log_mu45=float(Y[2,-1]),
           log_mu_slope_35_45=float((Y[2,-1]-Y[2,700])/10),half_kappa_inf=kap/2,
           W_over_flux_at45=None if fl[-1]==0 else float(W[-1]/fl[-1]),max_junction_resid=float(cc),
           Fout_at45=float(Fpost[-1]))
    return b,(v,Y,rmi)
res=[]
fig,axs=plt.subplots(1,2,figsize=(7.6,2.7),layout='constrained')
for kind,eta,p in [('vacuum',0.,2),('pulse',1e-5,2),('tail',1e-7,2),('tail',1e-5,2),('tail',1e-3,2),('tail',1e-5,4)]:
    z,series=run(kind,eta,p)
    z2,_=run(kind,eta,p,rtol=3e-13,project=True,maxstep=.04)
    for i,j in zip(z['turns'],z2['turns']):
        assert len(i)==len(j) and all(abs(x-y)<3e-6 for x,y in zip(i,j))
    assert abs(z['log_mu45']-z2['log_mu45'])<1e-7
    z['independent_radius_check']={k:z2[k] for k in ['turns','log_mu45','R_at45','max_junction_resid']}
    res.append(z)
    v,Y,horizon=series
    if (p==2 and eta in (1e-5,1e-7)) or kind=='vacuum':
        ln=f'{kind} {eta:.0e}'
        axs[0].plot(v,Y[2]/np.log(10),label=ln)
        axs[1].plot(v,(Y[0]-horizon),label=ln)
for a in axs:a.set_xlabel('Advanced time v / M(0)');a.legend(fontsize=7)
axs[0].set_ylabel('log10(shell rest energy / M(0))')
axs[1].set(xlim=(0,13),ylabel='R minus instantaneous inner root')
axs[1].axhline(0,ls=':',c='gray')
fig.savefig('absorption.png',dpi=220)
with open('result.json','w') as out:json.dump(res,out,indent=2);out.write('\n')
for b in res:print({k:v for k,v in b.items() if k!='independent_radius_check'})
