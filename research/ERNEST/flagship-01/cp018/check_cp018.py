"""Contracting flat homogeneous CP017 regulator with affine radial ray checks."""
from pathlib import Path
import csv
import numpy as np
from scipy.special import roots_legendre
from scipy.integrate import solve_ivp, cumulative_trapezoid, simpson
P=Path(__file__).resolve().parent
grav=2.5e-6 # 8*pi*G*m^2, with m=1 in solver units
def run(O,j0,g,K,n,per,rtol):
    x,w=roots_legendre(n)
    k=(x+1)*K/2
    weights=w*K/2*k*k/np.pi**2
    def rhs(_,y):
        a,eta,j,v=y[:4];p=k/a;M=1+j; E=np.hypot(p,M)
        sx,sy,sz=y[4:].reshape(3,n)
        ef=weights@(p*sx+M*sz+E)/a**3
        rho=(v*v+O*O*j*j)/(2*g*g)+ef
        H=-np.sqrt(grav*rho/3)
        J=weights@(sz+M/E)/a**3
        return np.r_[a*H,1/a,v,-3*H*v-O*O*j-g*g*J,
                     -2*M*sy,2*(M*sx-p*sz),2*p*sy]
    E=np.hypot(k,1+j0)
    y0=np.r_[1.,0.,j0,0.,-k/E,np.zeros(n),-(1+j0)/E]
    t=np.linspace(0,8*2*np.pi/O,8*per+1)
    sol=solve_ivp(rhs,(0,t[-1]),y0,method='DOP853',t_eval=t,rtol=rtol,atol=rtol*.006)
    assert sol.success
    a,eta,j,v=sol.y[:4]
    sx,sy,sz=sol.y[4:].reshape(3,n,-1)
    p=k[:,None]/a;M=1+j;E=np.hypot(p,M)
    assert np.max(np.abs(sx*sx+sy*sy+sz*sz-1))<2e-10
    ep=p*sx+M*sz+E
    integ=lambda X: (weights@X)/a**3
    rf=integ(ep)
    rho=(v*v+O*O*j*j)/(2*g*g)+rf
    H=-np.sqrt(grav*rho/3)
    T=v*v/g**2+rf+integ(p*(sx+p/E))/3
    C=p*M/(6*E**2)
    CM=p*(p*p-M*M)/(6*E**4)
    D=C*(3+(M*M-p*p)/E**2)
    B=integ(C*sy)
    bulk=v*v/g**2+integ(ep*(1+p*p/(3*E**2)))-v*integ(CM*sy)
    kappa=1-g*np.sqrt(integ(CM*CM/E)/2)
    assert min(kappa)>.96
    chiC=-1/(a*H)-eta
    imin=np.minimum.accumulate(chiC)
    i2=int(np.argmax(chiC-imin))
    i1=int(np.argmin(chiC[:i2+1]))
    assert i2>i1
    chistar=(chiC[i1]+chiC[i2])/2
    rays=[]; ss=[]
    for sign in [1,-1]:
        # Same sphere at witness start in both directions.
        chi=chistar+eta if sign>0 else chistar+2*eta[i1]-eta
        assert min(chi)>0
        r=a*chi
        rp=(H*r+sign)/a
        direct=cumulative_trapezoid(chi*T,t,initial=0)
        geomQ=H*D-sign*C/r
        geom=integ(geomQ*sy)
        split=chi*B-chi[0]*B[0]+cumulative_trapezoid(chi*(bulk+geom),t,initial=0)
        JQ=integ(geomQ**2/E)
        lower=chi*B-chi[0]*B[0]-cumulative_trapezoid(chi*JQ/(2*kappa),t,initial=0)
        assert min(direct-lower)>-2e-5*max(1,np.max(np.abs(direct)))
        optical=np.max(np.abs(rp-rp[0]+grav*direct/2))
        spliterr=np.max(np.abs(direct-split))/max(1,np.max(np.abs(direct)))
        exactseg=simpson(chi[i1:i2+1]*T[i1:i2+1],x=t[i1:i2+1])
        rays.append([sign,t[i1],t[i2],r[i1],rp[i1],rp[i2],exactseg,optical,spliterr,
                     np.max(rp[i1:]),min(kappa),np.max(np.abs(H))])
        ss.append(rp)
    assert rays[0][4]<0<rays[0][5]
    assert rays[1][9]<0
    return rays,np.column_stack((t,a,H,T,chiC,B,ss[0],ss[1]))

cases=[(1.,.001,.45,8.),(3.,.001,.45,8.),(3.,.05,.45,8.)]
rows=[]
for idx,c in enumerate(cases):
    coarse,_=run(*c,max(288,int(54*c[3]/c[0])),320,1e-12)
    fine,series=run(*c,max(384,int(80*c[3]/c[0])),640,3e-13)
    for cr,fr in zip(coarse,fine):
        print("refinement",cr[7:9],fr[7:9]); assert fr[8]<.34*cr[8] and fr[7]<2e-7
        rows.append([idx,*c,*fr])
    np.savetxt(P/f'cp018_series_{idx}.csv',series[::64],delimiter=',',comments='',
               header='mt,a,H_over_m,Tkk_over_m4,critical_comoving_radius,B,rprime_out,rprime_in')
with (P/'cp018_rays.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['case','Omega_over_m','j0_over_m','g','K_over_m','direction',
     'witness_start_mt','witness_stop_mt','initial_areal_radius_m_inv','rprime_start','rprime_stop',
     'weighted_stress_integral','optical_max_abs_error','split_relative_error',
     'max_rprime_since_witness','min_kappa','max_abs_H_over_m']);w.writerows(rows)
print(*rows,sep='\n')
