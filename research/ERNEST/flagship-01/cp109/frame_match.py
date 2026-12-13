"""CP109 nonlinear algebraic frame matching of the curved linear trace probe."""
import json,numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator
from curved import curved_prep
from regular_solver import simulate
from history import rt,prep
def initializer(C,m,T,dx,use_curved=True):
    if use_curved:H,psi,psi_n,info=curved_prep(C,m,T,dx)
    else:
        H,info,psi,p_dt,_,_=prep(C,m,T,dx,.021)
        def psi_n(a,j=0):
            v=H.speed(a)
            if not j:return p_dt(a)+v*psi(a,1)
            a=np.maximum(a,1e-10)
            dv=v/2*(a*a*H.D(a)/H.mass(a)-1/a)
            return p_dt(a,1)+dv*psi(a,1)+v*psi(a,2)
        info['prehistory']='flat historical trace'
        info['origin_phi']=float(psi(0));info['origin_Pi']=float(psi_n(0))
    grid=np.linspace(0.,6.,14001)
    y=grid*np.sqrt(1+2*psi(grid)/rt)
    ae=PchipInterpolator(y,grid)
    assert np.min(np.diff(y))>0
    def f(x):
        a=ae(x);P=psi(a);F=1+2*P/rt;N=np.sqrt(F);p=psi_n(a)
        ph=rt/2*np.log(F);ph_a=psi(a,1)/F
        deriv=N*(1+a*ph_a/rt)
        nd=p/F;dn_a=psi_n(a,1)/F-2*p*psi(a,1)/(rt*F*F)
        v=H.speed(a);u=v+a*nd/rt
        dv=v/2*(a*a*H.D(a)/H.mass(a)-1/a)
        du=(dv+(nd+a*dn_a)/rt)/deriv
        return N,ph,ph_a/deriv,nd/N,u,du,H.D(a),v
    def make(x):
        def mass(u, M):
            N,ph,g,p,U,W,D,v=f(u)
            V=3*m*m/8*np.expm1(-2*ph/rt)**2
            G2=1+U*U-2*M[0]/u
            return [u*u*(D/N**4+(p*p+G2*g*g)/2+V-p*g*U)]
        a=1e-6
        M=solve_ivp(mass,[a,x[-1]],[mass(a,[0.])[0]*a/3],
            rtol=4e-11,atol=1e-13,max_step=.025,dense_output=True).sol(x)[0]
        N,ph,g,p,U,W,D,v=f(x)
        G=np.sqrt(1+U*U-2*M/x)
        W=W+x*p*g
        # Matched Jordan radius and velocity are algebraically exact before discretization.
        assert max(abs(x/N-ae(x)))<1e-11
        assert max(abs(U-x*p/rt-v))<1e-13
        assert min(v+G-x*G*g/rt)>0
        info.update(variant=('curved' if use_curved else 'flat')+' trace with algebraic Jordan-to-Einstein match',
          M0=M[-1],actual_dust_rest_density_profile='preserved in physical areal radius; volume from constraints',
          matched_areal_velocity_error=float(max(abs(U-x*p/rt-v))))
        fields=np.array([x,U,G,1/G,W-p/rt,ph,p,G*g,2*M/x**3])
        return fields,D/N**4,float(np.sqrt(1+2*psi(1.)/rt)),info
    return make
if __name__=='__main__':
    import sys
    use_curved='--flat' not in sys.argv
    a=[]
    for N,T,h in ([(2000,14.,.024),(3600,24.,.016)] if use_curved else [(2000,15.,.022),(3600,30.,.018)]):
        x=simulate('screen',2.,.18,.30,N=N,Lout=5.8,tstop=1.35,floor=.10,
          initializer=initializer(.3,2.,T,h,use_curved),launch_arg=.65)
        a.append(x)
        print(x['trapped'],x['trapped_EF'],x['end'],x['records'][-1]['constraint'],x['initial_info'],flush=True)
        json.dump(a,open('results_frame.json' if use_curved else 'results_frame_flat.json','w'),indent=2,default=float)
