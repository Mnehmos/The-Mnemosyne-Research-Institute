import numpy as np,json
from pathlib import Path
from scipy.special import jv,gamma
from scipy.integrate import simpson
from scipy.optimize import brentq

m=1.;nu=8
def G(x,T,n):
    z=np.abs(np.asarray(x)*T); safe=np.maximum(z,1e-8)
    return T*np.sqrt(np.pi)*gamma(n+1)*(2/safe)**(n+.5)*jv(n+.5,safe)
def fw(w,T,Omega):
    f=.5*(G(w-Omega,T,nu)+G(w+Omega,T,nu))
    f2=.5*G(w,T,2*nu)+.25*(G(w-2*Omega,T,2*nu)+G(w+2*Omega,T,2*nu))
    return f,f2
def perturb(p,t,T,Omega):
    E=np.hypot(p,m);mu=p*p/(2*np.pi**2);g,g2=fw(2*E,T,Omega)
    occ=m*m*g*g
    rho=simpson(mu*4*E*occ,x=p)
    pd=simpson(mu*(4*p*p/(3*E))*occ,x=p)
    pamp=mu*2*m*m*p*p/(3*E*E)*g2
    coh=-simpson(pamp[None,:]*np.sin(2*E[None,:]*np.asarray(t)[:,None]),x=p,axis=-1)
    return rho,pd,coh
scan=[]
p=np.linspace(0,8.,3601)
for T in [8.,12.,16.,20.,25.,32.]:
 for Om in [0.,.8,1.,1.1,1.2,1.35,1.55,1.8,2.1]:
    t=T+np.linspace(.02,8.,241)
    r,b,s=perturb(p,t,T,Om)
    j=np.argmin(s)
    scan.append(dict(T=T,Omega=Om,rho=r,p_population=b,min_coherence=s[j],time=float(t[j]),min_total=r+b+s[j],ratio=float((r+b+s[j])/max(r+b,1e-300))))
for D in sorted(scan,key=lambda d:d['min_total'])[:12]:
 print(D,flush=True)
Path('scan.json').write_text(json.dumps(scan,indent=2)+'\n')
from scipy.optimize import minimize_scalar
def full(p,T,Om,eps,steps,t,derivative=False):
    E=np.hypot(p,m)
    hp=np.array([-1,1])[:,None]*p[None,:]
    yA=np.zeros(hp.shape,complex);yB=np.ones(hp.shape,complex)
    eta=2*T/steps; W=np.zeros(hp.shape)
    # Pointwise vacuum reference for work is constant at start/end; subtract its
    # expectation of dH/dt to reduce cancellation without changing integrated work.
    for step in range(steps):
        u=-T+(step+.5)*eta
        w=1-(u/T)**2
        th=eps*w**nu*np.cos(Om*u)
        dth=eps*(-2*nu*u/T**2*w**(nu-1)*np.cos(Om*u)-Om*w**nu*np.sin(Om*u))
        X=m*hp/E*(1-np.cos(th))
        Y=-m*np.sin(th)
        Z=(p*p+m*m*np.cos(th))/E
        # Instantaneous norm is exactly E, since only the mass axis rotates.
        if derivative:
            X=-.5*dth*m/E + np.zeros_like(hp);Y=np.zeros_like(hp)
            Z=E-.5*dth*hp/E
            wnorm=np.sqrt(X*X+Z*Z)
        else: wnorm=E
        C=np.cos(.5*eta*wnorm); S=-1j*np.sin(.5*eta*wnorm)/wnorm
        def half(a,b):
            return (C+S*Z)*a+S*(X-1j*Y)*b, S*(X+1j*Y)*a+(C-S*Z)*b
        A,B=half(yA,yB); AB=A.conj()*B
        hxd=m*hp/E*np.sin(th)*dth; hyd=-m*np.cos(th)*dth
        hzd=-m*m/E*np.sin(th)*dth
        W+=eta*(hxd*2*AB.real+hyd*2*AB.imag+hzd*2*np.abs(A)**2)
        yA,yB=half(A,B)
    norm=float(np.max(np.abs(np.abs(yA)**2+np.abs(yB)**2-1)))
    pop=np.abs(yA)**2; c0=yB.conj()*yA
    mu=p*p/(2*np.pi**2)
    rhop=simpson(mu*2*E*pop.sum(axis=0),x=p)
    work=simpson(mu*W.sum(axis=0),x=p)
    pp=simpson(mu*(2*p*p/(3*E))*pop.sum(axis=0),x=p)
    ph=np.exp(-2j*E[None,:]*(np.asarray(t)[:,None]-T))
    cp=simpson(mu*2*m/(3*E)*(ph*(hp*c0).sum(axis=0)[None,:]).real,x=p,axis=1)
    return rhop,pp,cp,work,norm
T0=12.;Om0=1.
t=np.linspace(T0+.025,T0+35,500); E0,PP0,C0=perturb(np.linspace(0,12.,10001),t,T0,Om0)
def pert_at(t0,P=12.,n=12001):
 q=np.linspace(0,P,n)
 R,B,C=perturb(q,[t0],T0,Om0)
 return R+B+C[0]
opt=minimize_scalar(pert_at,bounds=(14.,15.),method='bounded')
lo=brentq(pert_at,13.6,opt.x);hi=brentq(pert_at,opt.x,15.4)
test=[]
for cap,n,steps,eps in [(5.,1201,1300,.05),(8.,1801,2600,.05),(10.,2401,5200,.05),(8.,1801,2600,.025),(8.,1801,2600,.10)]:
  q=np.linspace(0,cap,n)
  tt=[float(opt.x),float(opt.x+1.5)]
  fine=cap==10.
  if fine: tt.extend(t.tolist())
  r,b,s,w,norm=full(q,T0,Om0,eps,steps,tt)
  if fine: full_curve=(r+b+s[2:]).tolist()
  if eps==.05: assert r+b+s[0]<0 and r+b+s[1]>0
  assert norm<5e-11
  test.append(dict(cap=cap,Np=n,steps=steps,epsilon=eps,rho=r,pressure_population=b,
   total_at_min=float(r+b+s[0]),total_1p5_later=float(r+b+s[1]),work=w,work_rel_disagreement=float(abs(w-r)/r),norm_error=norm))
r_alt,b_alt,s_alt,_,norm_alt=full(np.linspace(0,8,1801),T0,Om0,.05,2600,[opt.x,opt.x+1.5],True)
assert abs(r_alt+b_alt+s_alt[0]-test[1]['total_at_min'])<2e-10
out=dict(alternate_derivative_basis=dict(rho=r_alt,population=b_alt,total_at_min=float(r_alt+b_alt+s_alt[0]),norm_error=norm_alt),
     T=T0,Omega=Om0,selected_min_time=float(opt.x),selected_negative_interval=[lo,hi],
     perturbation=dict(rho=E0,pressure_population=PP0,min=float(opt.fun),
        convergence=[[cap,n,float(pert_at(opt.x,cap,n))] for cap,n in [(5,3001),(8,4001),(12,6001),(18,9001)]]),
     full=test,t=t.tolist(),full_epsilon05=full_curve,null_order2=(E0+PP0+C0).tolist(),p2coherence=C0.tolist())
Path('result.json').write_text(json.dumps(out,indent=2)+'\n')
print('Selected',opt.x,opt.fun,lo,hi)
for r in test:print(r)
