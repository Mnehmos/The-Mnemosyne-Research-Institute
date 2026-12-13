"""Dirac product vacuum: independent Euclidean heat and longitudinal spectral checks."""
import json
from pathlib import Path
import numpy as np
import mpmath as mp
from scipy.integrate import quad_vec
from scipy.special import kv
import sympy as S

def heat_absolute(cut):
    """Evaluate the finite part via subtracted heat kernel, not Gamma-zeta."""
    mp.mp.dps=38
    u0=mp.mpf(str(cut))
    # F(u)=u^-1 sum n e^-u n²; discard terms of orders -2,-1,0.
    small=mp.fsum((-1)**j*mp.zeta(-2*j-1)*u0**(j-1) / (mp.factorial(j)*(j-1))
                  for j in range(2,17))
    # Sample finite spectral sum on u >= u0; bound n>128 as exponentially small here.
    N=128
    def F(u):
        u=mp.mpf(u)
        return mp.fsum(n*mp.exp(-u*n*n) for n in range(1,N+1))/u
    def Fn(u):
        return (F(u)-1/(2*u*u)+1/(12*u)+mp.mpf(1)/120)/u
    mid=mp.quad(Fn,[u0,.12,.3,.6,1.])
    far=mp.quad(lambda u:F(u)/u,[1.,2.,4.,8.,16.,32.,64.,mp.inf])
    aa0=-mp.mpf(1)/6+small+mid+far
    coeff=(aa0-mp.euler/120)/(4*mp.pi**2)
    exact=-(mp.zeta(-3)+2*mp.diff(mp.zeta,-3))/(4*mp.pi**2)
    assert abs(coeff-exact)<mp.mpf('3e-22'),(cut,coeff,exact)
    return dict(split=cut,heat_MuB1=str(coeff),zeta_MuB1=str(exact),
                error=float(abs(coeff-exact)),absolute_log_coeff=float(-1/(240*mp.pi**2)),
                hamiltonian_offset=float((1-mp.log(2))/(240*mp.pi**2)))

def compact_bessel(x,alpha,tol_exp=42.):
    # Dimensionless radius b=1. Mode factors beyond cutoff have exponential suppression.
    nmax=max(2,int(np.ceil(tol_exp/x)))
    nj=np.arange(1,nmax+1,dtype=float)
    n=nj[:,None];j=nj[None,:]
    z=x*n*j
    th=np.cos(2*np.pi*j*alpha)
    K1=kv(1,z)
    pref=2/(np.pi**2*x)
    dens=pref*np.sum(th*n*n*K1/j)
    pz=pref*np.sum(th*n*n*(z*kv(0,z)+K1)/j)
    return np.array([dens,pz,dens+pz,dens-(dens+pz)/2])

def compact_heat(x,alpha):
    """Density and radial-null shift from the Poisson-subtracted heat trace."""
    def fun(logu):
        u=np.exp(logu)
        n=np.arange(1,max(2,int(np.ceil(np.sqrt(55/u))))+1,dtype=float)
        j=np.arange(1,max(2,int(np.ceil(np.sqrt(55*u)*2/x)))+1,dtype=float)
        cir=(x*j)**2/(4*u)
        th=np.cos(2*np.pi*j*alpha)*np.exp(-cir)
        coeff=np.dot(n,np.exp(-u*n*n))/(2*np.pi**2*u)
        return coeff*np.array([np.sum(th),2*np.dot(cir,th)])
    # The integral is exponentially small at these endpoints for x>=.15.
    rr,err=quad_vec(fun,-16.,6.,epsabs=3e-14,epsrel=2e-12,points=[-4.,-2.,0.,2.,4.])
    return rr,err

def algebra():
    # Lichnerowicz E=-R/4; tr Omega²=-Riem²/2, constant curvature tensor invariants.
    b,L,mu=S.symbols('b L mu',positive=True)
    R=2/b**2; Ric2=2/b**4; Riem2=4/b**4
    k4=S.factor((5*R**2-8*Ric2-7*Riem2)/360/(4*S.pi)**2)
    assert S.simplify(k4+1/(240*S.pi**2*b**4))==0
    W2=S.factor(Riem2-2*Ric2+R**2/3)
    E4=S.factor(Riem2-4*Ric2+R**2)
    assert E4==0 and S.simplify(W2-4/(3*b**4))==0
    # Variation normalized as in CP137: diag covariant frame entries rho,p_z,p_t,p_t.
    ER2=S.Matrix([2,-2,2,2])/b**4
    EQ=S.Matrix([1,-1,1,1])/b**4
    EW=2*EQ-S.Rational(2,3)*ER2
    assert EW==ER2/3
    C=S.symbols('C',real=True)
    rho=(C-S.log(mu*b)/(240*S.pi**2))/b**4
    Pz=-rho
    Pt=-rho-b*S.diff(rho,b)/2
    assert S.simplify(-rho+Pz+2*Pt+ k4)==0
    G=S.Function('G')
    dens=b**(-4)*G(L/b)
    pz=-dens-L*S.diff(dens,L)
    pt=-dens-b*S.diff(dens,b)/2
    assert S.simplify(-dens+pz+2*pt)==0
    return {'local_a4_over_volume':str(k4),'Weyl_squared':str(W2),'Euler':str(E4),
            'E_R2_orthonormal':str(ER2),'E_Weyl2_orthonormal':str(EW)}

if __name__=='__main__':
    A=algebra()
    ab=[heat_absolute(c) for c in [.015,.025,.04]]
    data=[]
    for x in [.15,.3,.5,1.,2.,4.,6.,10.,16.,24.]:
        for alpha in [0.,.5]:
            y=compact_bessel(x,alpha)
            yy=compact_bessel(x,alpha,64.)
            assert np.max(abs(y-yy))/max(1e-20,max(abs(yy)))<3e-13
            q,err=compact_heat(x,alpha)
            rel=np.max(abs(yy[[0,2]]-q))/max(1e-20,max(abs(yy[[0,2]])))
            assert rel<2e-8,(x,alpha,rel)
            assert np.all(np.sign(yy[:3])==(1 if alpha==0 else -1))
            assert abs(-yy[0]+yy[1]+2*yy[3])<1e-12*max(1,np.max(abs(yy)))
            short=(2*np.pi**2/45 if alpha==0 else -7*np.pi**2/180)
            large=(1 if alpha==0 else -1)*np.sqrt(2)/np.pi**1.5*x**-.5*np.exp(-x)
            data.append(dict(L_over_b=x,alpha=alpha,shift=yy.tolist(),
                             heat_rho_and_null=q.tolist(),heat_refinement=err,relative_heat=rel,
                             short_rho_ratio=yy[0]*x**4/short,long_null_ratio=yy[2]/large))
    out=dict(algebra=A,absolute=ab,compact=data,compact_max_rel=max(z['relative_heat'] for z in data))
    Path('result.json').write_text(json.dumps(out,indent=2)+'\n')
    print('b^4 rho_cov(mu*b=1) =',ab[0]['heat_MuB1'])
    print('b^4 (Hamiltonian - covariant finite part) =',ab[0]['hamiltonian_offset'])
    print('Largest relative heat/image check:',out['compact_max_rel'])
    for z in data:
        if z['L_over_b'] in [1.,2.,6.,16.]:print(z['L_over_b'],z['alpha'],z['shift'])
