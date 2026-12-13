"""Contact and Taub controls: limited HLL reconstruction vs CP113."""
import argparse,json
from shock import Cold,jump,np
from evolve import conserved,primitive
from sphere import minmod

def run(N,mode,order,cfl=.34):
    eos=Cold(2/3,1.); t=.9; edges=np.linspace(-2.,2.,N+1); dx=edges[1]-edges[0]
    if mode=='contact':
        n1,n2=eos.n(2.),eos.n(2.4); p=.89; rc=eos.rho(np.array([n1,n2])); y=p-eos.p(rc)
        z=np.stack(([n1,n2],y,[.17,.17]),axis=-1)
        speed=.17
    else:
        cr={'weak':1.1,'standard':2.,'strong':5.}[mode]; a=jump(eos,eos.n(2.),cr,.04)
        z=np.array([[a['n'+i],a['y'+i],(a['v'+i]-.72)/(1-.72*a['v'+i])] for i in ['1','2']])
        speed=-.72
    def cv(n,y,v):
        d,p,h,c=eos.state(n,y)
        return conserved(n,d,p,v),d,p,np.sqrt(c)
    UL,dL,pL,cL=cv(*z[0]);UR,dR,pR,cR=cv(*z[1])
    def ex(t):
        w=np.clip((-.237+speed*t-edges[:-1])/dx,0,1)
        return UL[:,None]*w+UR[:,None]*(1-w)
    U=ex(0.); u0=U.sum(axis=1)*dx
    def entropy(U,n,y):
        return np.sum(U[0]*np.sqrt(3*np.maximum(y,0)/n**(4/3)))*dx
    def s(n,y): return np.sqrt(3*y/n**(4/3))
    ent0=entropy(U,primitive(eos,U)[3],primitive(eos,U)[5])
    su,sd=[s(v[0],v[1]) for v in z]
    # Flux relative to translating discontinuity, not simply entropy density jump.
    exact_production=t*(sd*UR[0]*(z[1,2]-speed)-su*UL[0]*(z[0,2]-speed))
    boundary_production=t*(su*UL[0]*z[0,2]-sd*UR[0]*z[1,2])
    callmin=np.inf
    def r(U):
        nonlocal callmin
        P,V,C,n,d,y=primitive(eos,U)
        callmin=min(callmin,min(y))
        B=np.column_stack((z[0],np.array([n,y,V]),z[1]))
        G=np.diff(B,axis=-1)
        M=minmod(2*G[:,:-1],.5*(G[:,:-1]+G[:,1:]),2*G[:,1:]) if order==2 else np.zeros((3,N))
        M=np.pad(M,[(0,0),(1,1)])
        LL,RR=B[:,:-1]+M[:,:-1]*.5,B[:,1:]-M[:,1:]*.5
        def f(z):
            v=z[2];u,d,p,c=cv(*z)
            return u,np.array([u[0]*v,u[1]*v+p,u[1]]),(v-c)/(1-v*c),(v+c)/(1+v*c)
        L,FL,l1,r1=f(LL);R,FR,l2,r2=f(RR)
        l=np.minimum(np.minimum(l1,l2),0.); rr=np.maximum(np.maximum(r1,r2),0.)
        F=(rr*FL-l*FR+l*rr*(R-L))/(rr-l)
        return -np.diff(F,axis=1)/dx,F[:,0]-F[:,-1]
    st=int(np.ceil(t/(dx*cfl)));dt=t/st
    bd=np.zeros(3)
    for _ in range(st):
        a,b=r(U); c,d=r(U+dt*a); U+=.5*dt*(a+c);bd+=.5*dt*(b+d)
    p,v,c,n,d,y=primitive(eos,U)
    prod=entropy(U,n,y)-ent0-boundary_production
    de=primitive(eos,ex(t))[4]
    return dict(n=N,case=mode,order=order,entropy_exact=exact_production,entropy=prod,L1=dx*sum(abs(de-d)),
                entropy_err=prod-exact_production,min_y=callmin,ledger=max(abs(U.sum(axis=1)*dx-u0-bd)))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument("n",type=int);p.add_argument("mode");p.add_argument("order",type=int)
    a=p.parse_args();print(json.dumps(run(a.n,a.mode,a.order)))
