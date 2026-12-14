from pathlib import Path
import json
import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
mp.mp.dps=70
eta0=mp.pi/4+mp.mpf(".025"); d0=mp.pi/2-eta0
ds=[float(d0),.1,.03,.01,.003,.001,1e-4,1e-5,1e-6,1e-7,1e-8]
u0=-np.log(ds[0]); uu=-np.log(ds)
result={'d':ds,'eta0':float(eta0),'modes':{}}
def exact(n,d,A,B):
    nu=mp.mpf(n)/2; lam=n*(n+2)
    z=mp.cos(2*d); p=mp.sin(2*d)
    P,P1=[mp.legenp(k,0,z) for k in [nu,nu-1]]
    Q,Q1=[mp.legenq(k,0,z,type=2) for k in [nu,nu-1]]
    Pp=2*nu*(P1-z*P)/p; Qp=2*nu*(Q1-z*Q)/p
    h=A*P+B*Q; j=p*(A*Pp+B*Qp)
    hdd=2*z*j/p**2-lam*h
    E=(-hdd+lam*h)/(4*mp.cos(d)**2) # a_* = 1
    return h,j,E,p*(P*Qp-Pp*Q)
for n in (2,3,10,21):
    lam=n*(n+2); result['modes'][str(n)]={}
    def rhs(u,y):
        d=np.exp(-u); p=np.sin(2*d)
        return [d/p*y[1],-lam*d*p*y[0]]
    for tag,A,B in [('regular',1,0),('generic',1,mp.mpf(".125")),('pure_flux',0,1)]:
        es=np.array([list(map(float,exact(n,mp.mpf(d),A,B))) for d in ds])
        W=float(np.max(np.abs(es[:,3]-2.)))
        errors=[]
        for tol in (1e-7,1e-10,1e-12):
            s=solve_ivp(rhs,(u0,uu[-1]),es[0,:2],t_eval=uu,method='DOP853',rtol=tol,atol=tol/10)
            assert s.success
            errors.append(float(np.max(np.abs(s.y.T-es[:,:2]))))
        # Log coefficient is extracted two ways and kept distinct from fitted amplitudes.
        end=np.array(ds[-2:])
        infty_slope=float(np.diff(es[-2:,0])[0]/np.diff(-np.log(end))[0])
        ft=es[:,2]; d=np.array(ds)
        r=dict(W_error=W,ode_errors=errors,initial_h_and_momentum=es[0,:2].tolist(),
               fitted_log_coefficient=infty_slope,endpoint_p_hprime=es[-1,1],
               end_scaled_tide=float(d[-1]**2*ft[-1]),end_tide=float(ft[-1]),
               h=es[:,0].tolist(), p_hprime=es[:,1].tolist(),electric_Weyl=ft.tolist())
        assert W<1e-14 and errors[-1]<8e-10
        assert abs(r['fitted_log_coefficient']-float(B))<1e-10
        assert abs(r['endpoint_p_hprime']-2*float(B))<1e-10
        assert abs(r['end_scaled_tide']+.25*float(B))<1e-10
        if B==0: assert abs(r['end_tide']-3*lam/8)<1e-8
        result['modes'][str(n)][tag]=r
Path('result.json').write_text(json.dumps(result,indent=2)+'\n')
print('Four mode indices × three mode families: all absolute convergence, Wronskian and endpoint tests pass.')
for n in result['modes']:
    r=result['modes'][n]['generic']
    print(n,r['ode_errors'],r['endpoint_p_hprime'],r['end_scaled_tide'])
