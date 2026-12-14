import json
import numpy as np
from scipy.integrate import solve_ivp,quad
from matplotlib import pyplot as plt
R0=.39; mu0=.25; U0=mu0**2; Q=.8; H=.1
Fr=lambda r,m:2*m/r**2-2*Q**2/r**3
F=lambda r,m:1-2*m/r+Q**2/r**2
bo=(1-.5*H**2*R0**3-(Q**2+U0)/(2*R0))/mu0
W0=mu0*F(R0,1)/(bo+np.sqrt(bo*bo-F(R0,1)))
def run(T,label,k,rho,alt=False,eta=1e-5,rtol=2e-11,step=.13):
    Mi=1+eta; rm=Q**2/(Mi+np.sqrt(Mi**2-Q**2)); kap=-Fr(rm,Mi)/2
    def part(v):
        if T=='opens':return -np.expm1(-8*v),np.exp(-8*v)
        if T=='closes':return np.exp(-8*v),-np.expm1(-8*v)
        return T,1-T
    def source(v):
        if label=='pulse':
            d=np.clip(v/2,0,1); return 1+eta*d**3*(10-15*d+6*d*d),15*eta*d*d*(1-d)**2
        if label=='power':
            return 1+eta*(1-(1+v)**(-2)),2*eta*(1+v)**(-3)
        lam=float(label)*kap
        return 1-eta*np.expm1(-lam*v),eta*lam*np.exp(-lam*v)
    def fields(v,Y):
        r,lw,la,li,_,_=Y
        m,j=source(v); w=np.exp(lw); mi=np.expm1(li)
        logU=la if alt else np.log(U0/W0)+la+lw
        U=np.exp(logU); x=np.exp(lw-logU/2);mu=np.sqrt(U); zi=x+mu/r
        vac=rho*mu0*(r/R0)**2; zeta=2*(k-(1+k)*vac/mu)
        D=2*(m-mi)-Q**2/r-H**2*r**3-w
        fs=(D/U-1/r)*w; fo=F(r,m);fi=1-2*mi/r-H**2*r*r
        a0=-Fr(r,m)/2+w/(2*r*r)+(Q**2/(2*r*r)-1.5*H*H*r*r)*w/U
        a=a0+zeta*D*w/(r*U)
        return r,w,U,x,zi,m,j,mi,D,fo,fi,fs,a0,a,logU,vac,zeta
    def rhs(v,Y):
        r,w,U,x,zi,m,j,mi,D,fo,fi,fs,a0,a,lu,vac,zeta=fields(v,Y)
        dr=((fo if alt and v<3 else fs)-x*x)/2
        trans,absorb=part(v); pressure=zeta*dr/r
        return [dr,-a+2*absorb*j/w,2*absorb*j/w-2*pressure if alt else a0+zeta*(w/r+x*x)/r,
                trans*(j+j*U/(r*w))/(1+mi),x,pressure]
    def ev(i):
        def e(v,Y):
            r,w,U,x,zi,m,j,mi,D,fo,fi,fs,a0,a,lu,vac,zeta=fields(v,Y)
            return [D*r-U-w*r,D*r-U,fi][i]
        e.direction=-1
        return e
    sol=solve_ivp(rhs,(0,48),[R0,np.log(W0),np.log(U0) if alt else 0,0.,0.,0.],
            dense_output=True,rtol=rtol,atol=rtol/24,max_step=step,events=[ev(i) for i in range(3)])
    assert sol.success
    tt=np.arange(0,48.01,.25); z=np.asarray([fields(t,sol.sol(t)) for t in tt])
    r,w,U,x,zi,m,j,mi,D,fo,fi,fs,a0,a,lu,vac,zeta=z.T
    assert np.all((np.sqrt(U)>vac)&(r>=.37)&(r<=.43)&(w<=.05)&(a>1))
    err=float(np.max(abs(fo-fs))); assert err<1e-8
    ier=float(np.max(abs(fi-zi*D/np.sqrt(U))/(1+abs(fi))));assert ier<1e-8
    events=[e.tolist() for e in sol.t_events]
    assert all(len(q)<=1 for q in events)
    if label in ('power','0.6'):
        assert events[0] and events[1]
        assert bool(events[2])==(T not in (0,'closes'))
    if label in ('pulse','1.5','2.5'):
        assert not any(events)
    heat=lambda t:part(t)[1]*fields(t,sol.sol(t))[6]/fields(t,sol.sol(t))[3]*(sol.sol(t)[0]/R0)**(2*k)
    n20=20
    th=(np.sqrt(U[n20])-vac[n20])*(r[n20]/R0)**(2*k)
    integral=quad(heat,0,5,epsabs=2e-10,epsrel=2e-9,points=[2] if label=='pulse' else None)[0]
    ledger_err=abs(th-(1-rho)*mu0-integral)/max(1,abs(integral))
    assert ledger_err<8e-8,(T,label,k,rho,ledger_err)
    if T==1: assert np.max(abs((np.sqrt(U)-vac)*(r/R0)**(2*k)-(1-rho)*mu0))<1e-9
    if T==0: assert np.max(mi)==0
    return dict(T=T,tail=label,k=k,vac_fraction=rho,dose=eta,kappa=kap,events=events,
       log_mu_end=float(lu[-1]/2),log1p_inner_mass_end=float(np.log1p(mi[-1])),C_end=float(sol.y[5,-1]),
       inner_constraint_resid=ier,outer_constraint_resid=err,thermal_ledger_resid=ledger_err),[tt,lu/2,np.log1p(mi)]
def main():
    rows=[];fig,ax=plt.subplots(1,2,figsize=(7.8,2.7),layout='constrained')
    cases=[(T,l,k,r) for k,r in [(0.,0.),(.4,.9),(1.,0.),(1.,.9)] for T in (0.,.5,1.) for l in ('power','1.5')]
    cases.extend((T,l,1.,.9) for T,l in [(0.5,'pulse'),(.5,'0.6'),('opens','power'),('closes','power')])
    for T,label,k,rho in cases:
        r,vs=run(T,label,k,rho);q,_=run(T,label,k,rho,True,rtol=4e-13,step=.055)
        for key in ['log_mu_end','log1p_inner_mass_end','C_end']:
            assert abs(r[key]-q[key])<3e-6,(T,label,key,r[key],q[key])
        for a,b in zip(r['events'],q['events']):
            assert len(a)==len(b) and all(abs(x-y)<4e-6 for x,y in zip(a,b))
        r['alternate']=q;rows.append(r)
        if label=='power' and k==1 and rho==.9:
            for aa,z in zip(ax,vs[1:]):aa.plot(vs[0],z/np.log(10),label=f'T={T}')
    for a,h in zip(ax,['log10(shell rest energy)','log10(1 + interior mass)']):
        a.set(xlabel='Exterior advanced time',ylabel=h);a.legend(fontsize=6)
    fig.savefig('pressure_transmission.png',dpi=190)
    with open('result.json','w') as f:json.dump(rows,f,indent=2);f.write('\n')
    for r in rows:print(r['tail'],r['T'],r['k'],r['vac_fraction'],r['events'],r['log_mu_end'],r['log1p_inner_mass_end'])
if __name__=='__main__':main()
