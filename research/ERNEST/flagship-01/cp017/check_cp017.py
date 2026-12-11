"""Conserved finite-comoving-band Yukawa comparator. NumPy/SciPy; m=1."""
from pathlib import Path
import csv
import numpy as np
from scipy.special import roots_legendre
from scipy.integrate import solve_ivp, cumulative_trapezoid
HERE=Path(__file__).resolve().parent

def simulate(freq,j0,g,K,n,rtol,cycles=12,expanding=False,points=240):
    unit,w=roots_legendre(n)
    k=(unit+1)*K/2
    weights=w*K/2*k*k/np.pi**2  # two helicities included
    tau=2*np.pi/freq
    def geometry(t):
        if not expanding: return 1.,0.
        a=1+.05*np.sin(.8*t)
        return a,.04*np.cos(.8*t)/a
    def rhs(t, y):
        j,v=y[:2]
        a,H=geometry(t)
        p=k/a
        M=1+j
        E=np.hypot(p,M)
        sx,sy,sz=y[2:2+3*n].reshape(3,n)
        J=weights@(sz+M/E)/a**3
        return np.r_[v,-3*H*v-freq*freq*j-g*g*J,
                     -2*M*sy, 2*(M*sx-p*sz),2*p*sy]
    E=np.hypot(k,1+j0)
    z=np.zeros(n)
    y0=np.r_[j0,0.,-k/E,z,-(1+j0)/E]
    t=np.linspace(0,cycles*tau,cycles*points+1)
    sol=solve_ivp(rhs,(0,t[-1]),y0,method='DOP853',t_eval=t,rtol=rtol,atol=rtol*.008)
    assert sol.success
    j,v=sol.y[:2];a,H=geometry(t)
    p=k[:,None]/a;M=1+j
    E=np.hypot(p,M)
    sx,sy,sz=sol.y[2:].reshape(3,n,-1)
    norm=max(np.max(np.abs(sx*sx+sy*sy+sz*sz-1)),0)
    fermion=(weights@(p*sx+M*sz+E))/a**3
    pressure=(weights@(p*(sx+p/E)))/(3*a**3)
    rho=(v*v+freq*freq*j*j)/(2*g*g)+fermion
    Kscalar=v*v/(g*g)
    stress=Kscalar+fermion+pressure
    integ=cumulative_trapezoid(stress,t,initial=0)
    ward=(rho-rho[0]+cumulative_trapezoid(3*H*stress,t,initial=0))/rho[0]
    cycle=(integ[points:]-integ[:-points])/tau
    max_gain=np.max(np.maximum.accumulate(integ)-integ)
    ix=int(np.argmin(stress))
    return np.array([float(np.min(stress)/rho[0]),float(np.min(cycle)/rho[0]),
                     float(max_gain/(rho[0]*tau)),float(fermion[-1]/rho[0]),
                     float(np.max(np.abs(ward))),float(norm)]),np.column_stack((t,j,v,rho,fermion,pressure,Kscalar,stress,integ))

rows=[]
for freq in [1.,3.]:
    for j in [.001,.05]:
        for g in [.15,.45]:
            for K in [4.,8.,16.]:
                r,series=simulate(freq,j,g,K,max(256,int(64*K/freq)),2e-12)
                assert r[4]<3e-6 and r[5]<1e-8
                if (freq,j,g,K) in [(1.,.001,.45,8.),(3.,.001,.45,8.)]:
                    np.savetxt(HERE/f'cp017_series_{int(freq)}.csv',series[::24],delimiter=',',
                               header='t,j,j_dot,rho,rho_f,p_f,scalar_kinetic_null,Tkk,null_integral',comments='')
                rows.append([freq,j,g,K,*r])
with (HERE/'cp017_flat.csv').open('w',newline='') as f:
    wr=csv.writer(f);wr.writerow(['Omega','j0','g','cutoff','min_sampled_Tkk_over_rho0',
    'min_moving_nominal_period_Tkk_over_rho0','largest_negative_interval_integral_over_rho0_period',
    'final_fermion_energy_fraction','relative_energy_drift','mode_norm_error']);wr.writerows(rows)
controls=[]
for f,j,g,K in [(1.,.001,.45,8.),(3.,.001,.45,8.),(3.,.05,.45,16.)]:
    i,_=simulate(f,j,g,K,max(384,int(96*K/f)),5e-13,points=480)
    b=np.array([q[4:] for q in rows if q[:4]==[f,j,g,K]][0])
    controls.append([f,j,g,K,max(abs(i[:4]-b[:4]))])
old,_=simulate(3.,.05,.45,8.,256,2e-12,cycles=4,expanding=True,points=240)
fine,_=simulate(3.,.05,.45,8.,256,2e-12,cycles=4,expanding=True,points=480)
assert fine[4]<old[4]*.3
print('maximum relative energy drift',max(r[-2] for r in rows))
print('FRW Ward residual',old[4],fine[4])
with (HERE/'cp017_controls.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['Omega','j0','g','cutoff','max_grid_refinement_delta']);w.writerows(controls)
for r in rows:print(r)
print('controls',controls)
