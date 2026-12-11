"""CP015 spatially homogeneous cyclic mass drive, m=1 units. NumPy/SciPy."""
import csv
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre
from scipy.integrate import quad,solve_ivp
from math import pi, exp, sqrt
HERE=Path(__file__).resolve().parent

def spectral(A,eps):
    tau=A/2
    ratio=exp(-A*A)*quad(lambda x:x**1.5*exp(-x)/sqrt(x+A*A),0,np.inf,epsabs=1e-12)[0]
    return eps*eps/(8*pi*tau*tau)*ratio, ratio

def run(A,eps,N,rtol,Pmax=7,T=9,ts=None):
    tau=A/2
    x,w=roots_legendre(N)
    p=(x+1)*Pmax/(2*tau)
    wt=w*Pmax/(2*tau)*p*p/(2*pi*pi)
    E=np.sqrt(1+p*p)
    c=1/E; s=p/E
    def rhs(t,y):
        b,a=y.reshape(2,N)
        f=eps*tau*np.exp(-.5*t*t)
        ph=np.exp(2j*E*tau*t)
        return -1j*f*np.concatenate((c*b+s*ph*a,s*ph.conj()*b-c*a))
    y=np.zeros((2,N),complex);y[1]=1
    sol=solve_ivp(rhs,(-T,T),y.ravel(),method='DOP853',rtol=rtol,atol=rtol*0.02)
    assert sol.success
    b,a=sol.y[:,-1].reshape(2,N);pops=np.abs(b)**2
    err=np.max(np.abs(np.abs(a)**2+pops-1))
    rho=4*np.sum(wt*E*pops)
    pressure=4*np.sum(wt*p*p/E*pops)/3
    assert 0<=pressure<=rho/3 and err < 1e-8
    if ts is not None:
        lin=(-1j*s*eps*tau*sqrt(2*pi)*np.exp(-2*(E*tau)**2))
        ph=np.exp(2j*np.outer(ts,E*tau))
        full=rho+pressure-4/3*np.real(ph@ (wt*p/E*b.conj()*a))
        linp=-4/3*np.real(ph@(wt*p/E*lin.conj()))
        return rho,pressure,full,linp,err
    return rho,pressure,err
rows=[]
for A in [.25,1,2,3]:
    for eps in [1e-4,1e-3,.1,.5]:
        pred,ratio=spectral(A,eps)
        r0,p0,e0=run(A,eps,128,1e-9,Pmax=8,T=9)
        r,p,e=run(A,eps,224,2e-11,Pmax=9,T=10)
        amp_error=r/pred-1
        refin=abs(r-r0)/r
        assert refin<2e-5
        signed = ''
        if eps==1e-4:
            rn,_,_=run(A,-eps,224,2e-11,Pmax=9,T=10)
            signed=(r+rn)/(2*pred)-1
            assert abs(signed)<1e-5
        rows.append((A,eps,ratio,pred,r,p/r,amp_error,refin,e,signed))
with (HERE/'cp015_pulses.csv').open('w',newline='') as f:
    wr=csv.writer(f);wr.writerow(['2m_tau','epsilon_over_m','spectral_fraction_of_massless',
        'rho_Born','rho_exact','dephased_p_over_rho','relative_Born_difference','relative_refinement','unitarity_error','signed_average_Born_difference']);wr.writerows(rows)
ts=np.linspace(10,60,1001)
r,p,n,b,e=run(1,1e-3,448,2e-11,Pmax=9,T=10,ts=ts)
r0,p0,n0,b0,e0=run(1,1e-3,320,1e-9,Pmax=8,T=9,ts=ts)
assert max(np.abs(n-n0)) < .001*r
witness=int(np.argmin(n))
assert n[witness]<0
with (HERE/'cp015_coherence.csv').open('w',newline='') as f:
    wr=csv.writer(f);wr.writerow(['time_over_tau','exact_null_stress','linear_coherence','dephased_null_stress'])
    wr.writerows(zip(ts,n,b,np.repeat(r+p,len(ts))))
print(*rows,sep='\n')
print('coherent minimum time/tau, Tkk, dephased Tkk, relative',ts[witness],n[witness],r+p,n[witness]/(r+p))
print('coherence refin error/rho',max(np.abs(n-n0))/r)
