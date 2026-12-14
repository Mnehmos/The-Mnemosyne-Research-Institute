import json
import numpy as np
from scipy.integrate import solve_ivp, quad
from matplotlib import pyplot as plt
Q=.8; H=.1; r0=.39; mu0=.25
F=lambda r,m:1-2*m/r+Q*Q/r**2
Fr=lambda r,m:2*m/r**2-2*Q*Q/r**3
bo=(1-.5*H**2*r0**3-(Q**2+mu0**2)/(2*r0))/mu0
W0=mu0*F(r0,1)/(bo+np.sqrt(bo**2-F(r0,1)))
def run(mult,p,k,rho,eta=1e-5,tol=3e-11,step=.12,alt=False,stop=60):
    # Tail normalization fixes the final mass before setting the decay rate.
    mi=1+eta; ri=Q**2/(mi+np.sqrt(mi**2-Q**2))
    kap=-Fr(ri,mi)/2; lam=mult*kap
    qnorm=quad(lambda v:np.exp(-lam*v)*(1+v)**(-p),0,np.inf,epsabs=1e-13)[0]
    logamp=np.log(eta/qnorm)
    def parts(v,Y):
        r,logw,L,C=Y
        logj=logamp-lam*v-p*np.log1p(v)
        #  M error from this truncated late-time tail is < 1e-17.
        if v<12:
            def shape(x):
                return np.exp(-lam*x-p*np.log1p(x))
            m=mi-np.exp(logamp)*quad(shape,v,np.inf,epsabs=1e-13)[0]
        else:
            m=mi
        logmu=L if alt else np.log(mu0)+(logw-np.log(W0)+L)/2-C
        w=np.exp(logw); mu=np.exp(logmu); z=np.exp(logw-logmu)
        vac=rho*mu0*(r/r0)**2; zeta=2*(k-(1+k)*vac/mu)
        d=2*m-Q**2/r-H**2*r**3-w
        fs=w*(-1/r+d/mu**2)
        if alt and v<4:
            rm=Q**2/(m+np.sqrt(m*m-Q*Q)); rp=Q**2/rm
            dr=.5*((r-rm)*(r-rp)/r**2-z*z)
        else:
            dr=.5*(fs-z*z)
        a=-Fr(r,m)/2+w/(2*r*r)+(Q*Q/(2*r*r)-1.5*H*H*r*r+zeta*d/r)*w/mu**2
        return r,w,mu,z,vac,zeta,fs,dr,a,logj,logmu,m,d
    def rhs(v,Y):
        r,w,mu,z,vac,zeta,fs,dr,a,logj,logmu,m,d=parts(v,Y)
        rat=np.exp(logj-Y[1]); work=zeta*dr/r
        return [dr,-a+2*rat,rat-work if alt else a,work]
    def crossing(mode):
        def event(v,Y):
            r,w,mu,z,vac,zeta,fs,dr,a,j,lm,m,d=parts(v,Y)
            return d*r-mu**2+mode*w*r
        event.direction=-1
        return event
    y0=[r0,np.log(W0),np.log(mu0) if alt else 0.,0.]
    sol=solve_ivp(rhs,(0,stop),y0,rtol=tol,atol=tol/20,max_step=step,dense_output=True,
                  events=[crossing(u) for u in [-1,0,1]])
    assert sol.success
    ts=np.arange(0,stop+.01,.25); points=np.array([parts(t,sol.sol(t)) for t in ts])
    r,w,mu,z,vac,_,fs,dr,a,lj,lm,m,d=points.T
    assert np.all(mu>vac) and np.max(np.abs(fs-F(r,m)))<1e-8
    logflux=lj-2*np.log(z)
    times=[x.tolist() for x in sol.t_events]
    assert all(len(x)<=1 for x in times)
    if times[0]: assert all(x for x in times) and times[0][0]<times[1][0]<times[2][0]
    j40=int(40/.25)
    return dict(rate_over_kappa=mult,p=p,k=k,fraction=rho,dose=eta,kappa=kap,log_mu_end=lm[-1],log_flux_end=logflux[-1],
      mass_log_slope=(lm[-1]-lm[j40])/20,flux_log_slope=(logflux[-1]-logflux[j40])/20,
      events=times,constraint_resid=float(np.max(np.abs(fs-F(r,m)))),log_mu_end_minus_v40=lm[-1]-lm[j40]),(ts,lm,logflux)
def main():
    cases=[(.6,0),(1,0),(1,1),(1,2),(1.5,0),(2,-1),(2,0),(2,1),(2.5,0)]
    rows=[]; fig,axes=plt.subplots(1,2,figsize=(8,2.75),layout='constrained')
    for k,rho in [(0,0),(1,.9)]:
        for f,p in cases:
            row,curves=run(f,p,k,rho)
            other,_=run(f,p,k,rho,tol=4e-13,step=.055,alt=True)
            for key in ('log_mu_end','log_flux_end'): assert abs(row[key]-other[key])<3e-7
            assert all(len(x)==len(y) and all(abs(i-j)<3e-6 for i,j in zip(x,y)) for x,y in zip(row['events'],other['events']))
            row['alternate_events']=other['events'];rows.append(row)
            if f>1 or (f==1 and p>1): assert not any(row['events'])
            if k==0 and (f,p) in [(.6,0),(1,1),(1.5,0),(2,0),(2.5,0)]:
                t,lm,lf=curves
                for ax,y in zip(axes,[lm,lf]): ax.plot(t,y/np.log(10),label=f'{f:g}, {p}')
    for ax,n in zip(axes,['log10(shell rest energy)','log10(shell-frame loading rate)']):
        ax.set(xlabel='Advanced time v',ylabel=n);ax.legend(title='λ/κ, p',fontsize=6)
    fig.savefig('thresholds.png',dpi=180)
    with open('result.json','w') as f:json.dump(rows,f,indent=2);f.write('\n')
    for row in rows: print(*(row[key] for key in ('rate_over_kappa','p','k','events','mass_log_slope','flux_log_slope')))
if __name__=='__main__':main()
