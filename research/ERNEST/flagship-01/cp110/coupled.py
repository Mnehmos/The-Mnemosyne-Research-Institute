"""CP110 exact baryon matching on dilute early slices; Python/SciPy."""
import argparse,json,math
import numpy as np
from scipy.integrate import solve_ivp,cumulative_trapezoid
from scipy.interpolate import CubicSpline,PchipInterpolator
from scipy.fft import dst,idst
from history import History,rt
from regular_solver import simulate
def profile(C,T,L,m,seed,gr=False):
    H=History(C)
    dx=.009
    n=int(np.ceil((L+5)/dx))-1
    rg=dx*np.arange(1,n+1); kk=np.pi/(dx*(n+1))*np.arange(1,n+1)
    def restore(x):
        y=idst(x,type=1,norm='ortho')/rg
        p0=np.polynomial.polynomial.polyfit(rg[:5]**2,y[:5],3)[0]
        return CubicSpline(np.r_[0,rg],np.r_[p0,y],bc_type=((1,0),'not-a-knot'))
    sm=lambda tt:dst(H.source(rg,dx,tt),type=1,norm='ortho')/(kk*kk+m*m)
    if seed=='empty' or gr:
        ps=restore(0*rg);pt=restore(0*rg)
    else:
        ps=restore(sm(T));pt=restore((sm(T-.003)-sm(T+.003))/.006)
    xa=np.linspace(0,1,18001)
    interp=PchipInterpolator(H.push(xa,T),xa,extrapolate=False)
    Rb=H.x_edge(T)
    g=np.linspace(0,L+1,18001)
    re= PchipInterpolator(g*np.sqrt(1+2*ps(g)/rt),g)
    assert np.min(np.diff(g*np.sqrt(1+2*ps(g)/rt)))>0
    def everything(r):
        R=re(r)
        a=interp(np.minimum(R,Rb))
        M=H.mass(a)
        B0=H.btab(a)
        D=H.D(a)
        c=np.divide(B0*a**3*D,3*M,out=np.full_like(M,H.b0),where=M>0)
        D_hist=D/((1+B0*T)*(1+c*T))
        v=-np.sqrt(2*M/np.maximum(R,1e-30))
        dv=v/2*(R*R*D_hist/np.maximum(M,1e-100)-1/np.maximum(R,1e-30))
        F=1+2*ps(R)/rt;N=np.sqrt(F); f=rt/2*np.log(F)
        A=ps(R,1)/F; dr=N*(1+R*A/rt); g=A/dr
        npJ=pt(R)+v*ps(R,1)
        nphi=npJ/F
        dnp=(pt(R,1)+dv*ps(R,1)+v*ps(R,2))/F-2*npJ*ps(R,1)/(rt*F**2)
        U=v+R*nphi/rt; du=(dv+(nphi+R*dnp)/rt)/dr
        DjG=D_hist*N/dr
        af=np.where(R>Rb,np.maximum(0,R**1.5-H.b1*T)**(2/3),a)
        bf=1.5*np.sqrt(2*M/np.maximum(af,1e-30)**3)
        bf=np.where(af<1e-7,H.b0,bf)
        change=dr*(1+c*T)/(1+bf*T)**(1/3)
        return N,f,g,nphi/N,U,du,DjG,R,a,change
    # Cache smooth coefficients for constraint ODE but recompute directly on exact mesh.
    grid=np.linspace(2e-6,L+1,12001)
    Gfun=CubicSpline(grid,np.array(everything(grid)[:7]),axis=1)
    def make(r):
        N,f,g,p,U,du,Cd,R,a,change=everything(r)
        def rhs(x,M):
            N,F,G,p,U,du,c=Gfun(x)
            ss=1+U*U-2*M[0]/x
            if ss<=0:raise ValueError("invalid initial radial slope")
            V=3*m*m/8*np.expm1(-2*F/rt)**2
            return [x*x*(c*np.sqrt(ss)/N**4+(p*p+ss*G*G)/2+V-p*G*U)]
        ep=3e-6
        if gr: Mt=H.mass(a)
        else: Mt=solve_ivp(rhs,[ep,r[-1]],[rhs(ep,[0])[0]*ep/3],rtol=2e-11,atol=4e-14,
                            max_step=.022,dense_output=True).sol(r)[0]
        G=np.sqrt(1+U*U-2*Mt/r); B=1/G
        W=du+r*p*g
        D=Cd*G/N**4
        y=np.array([r,U,G,B,W-p/rt,f,p,G*g,2*Mt/r**3])
        Lb=float(Rb*np.sqrt(1+2*ps(Rb)/rt))
        info=dict(C=C,T=T,seed=seed,M0=float(Mt[-1]),Mb_expected=H.Mtot,
          Mb_integral=float(np.trapezoid(D*N*r*r*B,r)),D_J_ref0=float(D[0]*N[0]**4),
          origin_phi=float(f[0]),origin_Pi=float(p[0]),start_Rb=Rb,
          shell_scale=change, max_baryon_formula_error=float(np.max(np.abs(D*N*r*r*B-Cd*r*r/N**3))),
          kinetic_source_end=float(np.max(np.abs(p))))
        assert np.max(np.abs(R-r/N))<5e-11
        assert abs(info['Mb_integral']-H.Mtot)<2e-6
        return y,D,Lb,info
    return make
def gr_exact(y,t):
    r=y[0];M=y[-1]*r**3/2
    rr=(r**1.5-1.5*np.sqrt(2*M)*t)**(2/3)
    return rr,-np.sqrt(2*M/rr)
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('--start',type=float,required=True);p.add_argument('--h',type=float,required=True)
 p.add_argument('--C',type=float,default=.30);p.add_argument('--m',type=float,default=2.)
 p.add_argument('--kind',choices=['screen','gr'],default='screen');p.add_argument('--seed',choices=['tracking','empty'],default='tracking')
 p.add_argument('--tag',required=True);p.add_argument('--floor',type=float,default=.105);p.add_argument('--extra',type=float,default=0.)
 a=p.parse_args()
 L=6.+1.6*a.start+a.extra
 kw=dict(N=math.ceil(L/a.h),Lout=L,tstop=a.start+2.6,floor=a.floor,cfl=.32,launch_arg=a.start+.54,
    initializer=profile(a.C,a.start,L,a.m,a.seed,a.kind=='gr'))
 if a.kind=='gr':kw.update(gr_exact_fn=gr_exact)
 z=simulate(a.kind,a.m,.18,a.C,**kw)
 z['args']=vars(a)
 print({k:z[k] for k in ('trapped','trapped_EF','edge_one','trap_geom','max_anti','max_core_rate','exit','end')},z['records'][-1]['constraint'],z['initial_info'],flush=True)
 with open('result_'+a.tag+'.json','w') as f:json.dump(z,f,indent=2,default=float)
