"""Planar translating shock: HLL + SSPRK2, with exact boundary flux controls."""
from shock import *
import argparse

def conserved(n,d,p,v):
    g2=1/(1-v*v)
    return np.array([n*np.sqrt(g2),(d+p)*g2*v,(d+p)*g2-p])
def flux(U,P,V):
    return np.array([U[0]*V,U[1]*V+P,U[1]])

def primitive(eos,U):
    D,S,E=U
    lo=np.zeros_like(E); hi=E.copy(); p=hi*.3
    for i in range(50):
        v=S/(E+p); d=E-S*v; n=D*np.sqrt(1-v*v)
        rc=eos.rho(n); pc=eos.p(rc)
        c=eos.c2(rc); dn=n*v*v/((E+p)*(1-v*v))
        f=p-(d-rc)/3-pc
        if np.max(abs(f)/E)<1e-13: break
        lo=np.where(f<0,p,lo); hi=np.where(f>0,p,hi)
        q=p-f/(1-v*v/3-(c-1/3)*(rc+pc)*dn/n)
        p=np.where((q>=lo)&(q<=hi),q,(lo+hi)*.5)
    else: raise RuntimeError("primitive recovery")
    y=(d-rc)/3; cs=np.sqrt((c*(rc+pc)+4*y/3)/(rc+pc+4*y))
    return p,v,cs,n,d,y
def simulate(N,tag,ratio,chi=.72,cfl=.38,tmax=.9):
    eos=Cold(2/3,1.) if tag=="switch" else Cold(1/3,2.)
    n0=eos.n(2.)
    A=jump(eos,n0,ratio,.04)
    x0=-.237
    UL,UR=[conserved(A['n'+i],A['rho'+i],A['p'+i],(A['v'+i]-chi)/(1-chi*A['v'+i]))
             for i in ('1','2')]
    dL,dR=UL[:,None],UR[:,None]
    xx=np.linspace(-2.,2.,N+1); dx=xx[1]-xx[0]
    def exact(t):
        a=np.clip((x0-chi*t-xx[:-1])/dx,0,1)
        return dL*a+dR*(1-a)
    U=exact(0)
    m0=U.sum(axis=1)*dx
    p0,v0,c0,n0,d0,y0=primitive(eos,U)
    entropy=lambda y,n:np.sqrt(3*np.maximum(y,0)/n**(4/3))
    entropy0=np.sum(U[0]*entropy(y0,n0))*dx
    min_heat=np.inf
    def rhs(U):
        nonlocal min_heat
        B=np.column_stack((dL,U,dR))
        p,v,c,n,d,y=primitive(eos,B); min_heat=min(min_heat,float(y.min()))
        evm=(v-c)/(1-v*c); evp=(v+c)/(1+v*c)
        l=np.minimum(np.minimum(evm[1:],evm[:-1]),0)
        r=np.maximum(np.maximum(evp[1:],evp[:-1]),0)
        F=flux(B,p,v)
        F=(r*F[:,:-1]-l*F[:,1:]+r*l*(B[:,1:]-B[:,:-1]))/(r-l)
        return -np.diff(F,axis=1)/dx,F[:,0]-F[:,-1]
    ledger=np.zeros(3)
    nsteps=int(np.ceil(tmax/(cfl*dx))); dt=tmax/nsteps
    for _ in range(nsteps):
        k,b=rhs(U); k2,b2=rhs(U+dt*k)
        U+=.5*dt*(k+k2)
        ledger+=.5*dt*(b+b2)
    p,v,c,n,d,y=primitive(eos,U)
    exp=exact(tmax); p0,v0,c0,n0,d0,y0=primitive(eos,exp)
    rh=(flux(UR,A['p2'],(A['v2']-chi)/(1-chi*A['v2']))-
        flux(UL,A['p1'],(A['v1']-chi)/(1-chi*A['v1']))+chi*(UR-UL))
    su,sd=[entropy(A["y"+i],A["n"+i]) for i in ("1","2")]
    vu,vd=[(A["v"+i]-chi)/(1-chi*A["v"+i]) for i in ("1","2")]
    boundary_entropy=tmax*(su*UL[0]*vu-sd*UR[0]*vd)
    entropy_exact=tmax*(sd*UR[0]*(vd+chi)-su*UL[0]*(vu+chi))
    entropy_num=np.sum(U[0]*entropy(y,n))*dx-entropy0-boundary_entropy
    rex=np.sum(abs(U-exp),axis=1)*dx
    return dict(N=N,tag=tag,ratio=ratio,cfl=cfl,chi=chi,shock_lab_speed=-chi,taub=A,
                nsteps=nsteps,lab_RH_abs=float(np.max(abs(rh))),
                conservative_L1=rex.tolist(),rho_L1=float(sum(abs(d-d0))*dx),
                boundary_ledger=np.max(abs(U.sum(axis=1)*dx-m0-ledger)/m0),
                min_thermal_pressure=min_heat,entropy_production_num=entropy_num,
                entropy_production_exact=entropy_exact)

if __name__=="__main__":
    q=argparse.ArgumentParser();q.add_argument("n",type=int);q.add_argument("tag");q.add_argument("r",type=float)
    q.add_argument("--cfl",type=float,default=.38);a=q.parse_args()
    r=simulate(a.n,a.tag,a.r,cfl=a.cfl)
    print(json.dumps(r,indent=2))
