import json
import numpy as np
from scipy.integrate import solve_ivp
from matplotlib import pyplot as plt
R0=.39; U0=.25**2; Q=.8; H=.1
Fr=lambda r,m:2*m/r**2-2*Q**2/r**3
F=lambda r,m:1-2*m/r+Q**2/r**2
bo=(1-.5*H**2*R0**3-(Q**2+U0)/(2*R0))/np.sqrt(U0)
W0=np.sqrt(U0)*F(R0,1)/(bo+np.sqrt(bo*bo-F(R0,1)))
def run(T,label,alt=False,eta=1e-5,rtol=2e-11,step=.12):
    Mi=1+eta; rm=Q**2/(Mi+np.sqrt(Mi*Mi-Q*Q)); kap=-Fr(rm,Mi)/2
    def transmission(v):
        if T=='opens':return -np.expm1(-8*v),np.exp(-8*v)
        if T=='closes':return np.exp(-8*v),1-np.exp(-8*v)
        return T,1-T
    def source(v):
        if label=='pulse':
            d=np.clip(v/2,0,1); return 1+eta*d**3*(10-15*d+6*d*d),15*eta*d*d*(1-d)**2
        if label=='power':
            return 1+eta*(1-(1+v)**(-2)),2*eta*(1+v)**(-3)
        lam=float(label)*kap
        return 1-eta*np.expm1(-lam*v),eta*lam*np.exp(-lam*v)
    def vars(v,Y):
        r,lw,la,li,_=Y
        m,j=source(v); w=np.exp(lw); mi=np.expm1(li)
        logU=la if alt else np.log(U0/W0)+la+lw
        U=np.exp(logU); x=np.exp(lw-logU/2); zi=x+np.sqrt(U)/r
        D=2*(m-mi)-Q**2/r-H**2*r**3-w
        fs=(D/U-1/r)*w
        fo=F(r,m); fi=1-2*mi/r-H**2*r*r
        a=-Fr(r,m)/2+w/(2*r*r)+(Q**2/(2*r*r)-1.5*H**2*r*r)*w/U
        return r,w,U,x,zi,m,j,mi,D,fo,fi,fs,a,logU
    def rhs(v,Y):
        r,w,U,x,zi,m,j,mi,D,fo,fi,fs,a,lu=vars(v,Y)
        dr=((fo if alt and v<3 else fs)-x*x)/2
        vj=j/w
        trans,absorb=transmission(v)
        return [dr,-a+2*absorb*vj,2*absorb*vj if alt else a,trans*(j+vj*U/r)/(1+mi),x]
    def ev(k):
        def event(v,Y):
            r,w,U,x,zi,m,j,mi,D,fo,fi,fs,a,lu=vars(v,Y)
            return [D*r-U-w*r,D*r-U,fi][k]
        event.direction=-1
        return event
    sol=solve_ivp(rhs,(0,48),[R0,np.log(W0),np.log(U0) if alt else 0,0.,0.],
            dense_output=True,rtol=rtol,atol=rtol/24,max_step=step,events=[ev(i) for i in range(3)])
    assert sol.success
    tt=np.arange(0,48.01,.25); qs=np.asarray([vars(t,sol.sol(t)) for t in tt])
    r,w,U,x,zi,m,j,mi,D,fo,fi,fs,a,lu=qs.T
    err=float(np.max(abs(fo-fs))); assert err<1e-8
    err_i=float(np.max(abs(fi-zi*D/np.sqrt(U))/(1+abs(fi))));assert err_i<1e-8,(T,label,alt,err_i)
    # Inequality from independently integrated local transmission and mass ledgers.
    if isinstance(T,float) and 0<T<1:
        jump=mi-T*(m-1)
        fac=T/(2*(1-T))
        assert np.all(jump+2e-9>=fac*(U-U0)/.43) and np.all(jump-2e-9<=fac*(U-U0)/.37)
    if T==1: assert np.max(abs(U-U0))<1e-13
    if T==0: assert np.max(mi)==0.
    events=[e.tolist() for e in sol.t_events]
    assert all(len(q)<=1 for q in events)
    if label in ('power','0.6'):
        assert events[0] and events[1] and bool(events[2])==(T in ['opens'] or isinstance(T,float) and T>0)
    if label in ('pulse','1.5','2.5'): assert not any(events)
    if T=='opens':assert abs(lu[-1]-lu[-17])<1e-7 and np.log1p(mi[-1])>3
    if T=='closes':assert abs(mi[-1]-mi[-17])<1e-7 and lu[-1]>3
    hist=[tt,lu/2,np.log1p(mi)]
    row=dict(T=T,tail=label,eta=eta,kappa=kap,turn_v=events[0],exterior_trap_v=events[1],interior_trap_v=events[2],
      log_mu_end=float(lu[-1]/2),log1p_inner_mass_end=float(np.log1p(mi[-1])),inner_constraint_resid=err_i,outer_constraint_resid=err,
      proper_time_end=float(sol.y[4,-1]),log_shell_frame_flux_end=float(np.log(j[-1])-2*np.log(x[-1])) if j[-1]>0 else None)
    return row,hist
def main():
    rows=[];fig,ax=plt.subplots(1,2,figsize=(7.9,2.7),layout='constrained')
    for label in ['pulse','power','0.6','1.5','2.5']:
        for T in [0.,.5,.99,1.]:
            r,vs=run(T,label);q,_=run(T,label,True,rtol=3e-13,step=.055)
            for k in ['log_mu_end','log1p_inner_mass_end','log_shell_frame_flux_end']:
                if r[k] is not None:assert abs(r[k]-q[k])<3e-6,(T,label,k,r[k],q[k])
            for k in ['turn_v','exterior_trap_v','interior_trap_v']:
                assert len(r[k])==len(q[k]) and all(abs(x-y)<4e-6 for x,y in zip(r[k],q[k]))
            r['alternate']=q;rows.append(r)
            if label=='power':
                for aaa,v in zip(ax,vs[1:]):aaa.plot(vs[0],v/np.log(10),label=f'T={T:g}')
    for a,h in zip(ax,['log10(shell rest energy)','log10(1 + interior mass)']):
        a.set(xlabel='Exterior advanced time',ylabel=h);a.legend(fontsize=7)
    for T in ['opens','closes']:
        r,_=run(T,'power'); q,_=run(T,'power',True,rtol=3e-13,step=.055)
        for k in ['log_mu_end','log1p_inner_mass_end']:assert abs(r[k]-q[k])<3e-6
        assert abs(r['turn_v'][0]-q['turn_v'][0])<4e-6
        r['alternate']=q;rows.append(r)
    fig.savefig('transmission.png',dpi=190)
    with open('result.json','w') as f:json.dump(rows,f,indent=2);f.write('\n')
    for r in rows:print(r['tail'],r['T'],r['turn_v'],r['interior_trap_v'],r['log_mu_end'],r['log1p_inner_mass_end'])
if __name__=='__main__':main()
