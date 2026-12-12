"""Finite radial Galerkin dynamic probe, both free energy branches."""
import csv,sys,json,math
import numpy as np
from scipy.integrate import cumulative_simpson,solve_ivp
from scipy.interpolate import CubicHermiteSpline
from scipy.special import roots_legendre,spherical_jn,eval_legendre
from numpy import pi
from functools import lru_cache
def bump(x):
    m=abs(x)<1;t=x[m];den=1-t*t
    b=np.zeros_like(x);d=b.copy()
    b[m]=np.exp(1-1/den);d[m]=-2*t*b[m]/den**2
    return b,d
class Driver:
    def __init__(self,name):
        self.name=name
        self.W=2. if name=='bump' else 4.
        if name=='bump':
            self.c=np.array([1.])
        else:
            q=json.load(open('winner.json'))['profile']
            self.c=np.array([float(q['coef'+str(i)]) for i in range(int(q['N']))])
        x=np.linspace(-self.W,self.W,32769)
        E=self.field(x)[1]**2
        self.F=CubicHermiteSpline(x,cumulative_simpson(E,x=x,initial=0),E)
        self.energy=4*pi*self.F(self.W)
    def field(self,a):
        x=np.asarray(a)/self.W
        mask=abs(x)<1
        v=x[mask]; b,d=bump(v)
        j=np.zeros(len(v));k=j.copy()
        # Polynomial evaluation on compact support, with the bump derivative included.
        for i,c in enumerate(self.c):
            p=eval_legendre(i,v)
            dp=i*(eval_legendre(i-1,v)-v*p)/(1-v*v) if i else 0.
            j+=c*p;k+=c*dp
        U=np.zeros_like(x);D=U.copy();U[mask]=b*j;D[mask]=(b*k+d*j)/self.W
        return U,D
    def metric(self,t,r):
        W=self.W;a=t+r;b=t-r
        fp,dp=self.field(a);fm,dm=self.field(b)
        chi=fp-fm
        mt=4*pi*(self.F(np.clip(a,-W,W))-self.F(np.clip(b,-W,W)))-2*pi*chi*chi/r
        dt=(dp-dm)/r;dr=(dp+dm-chi/r)/r
        B=mt/r
        # -A = B + 8π∫rρ. Scalar density is zero outside the last radial node.
        q=4*pi*r*(dt*dt+dr*dr)
        A=-B-cumulative_simpson(q[::-1],x=-r[::-1],initial=0)[::-1]
        return A,B,mt
def canonical(r,p,R):
    z=r[:,None]*p; sn=np.sin(z);n=np.sqrt(2/R)
    j=spherical_jn(1,z)
    return [n*sn,-n*z*j,n*p*np.cos(z),-n*p*(j+z*spherical_jn(1,z,derivative=True))]
def norms(x):
    return np.linalg.norm(x,axis=0)
class Probe:
    def __init__(self,drv,R,T,pc,quad_fac,rtol,mstep):
        self.drv,self.R,self.T,self.pc,self.rtol,self.mstep=drv,R,T,pc,rtol,mstep
        p=np.arange(1,int(pc*R/pi)+1)*pi/R
        self.N=N=len(p)
        e=np.hypot(1,p)
        self.En=np.r_[e,-e]
        self.u=np.sqrt((e+1)/(2*e))[:,None];self.v=self.u*p[:,None]/(e[:,None]+1)
        self.init,self.high=map(self.envelope,[bump((2*p-.85-.22)/(.85-.22))[0],bump((2*p-1.03-1.70)/(1.70-1.03))[0]])
        self.high_idx=(p>1.03)&(p<1.70);self.p=p
        x,w=roots_legendre(quad_fac*N+40);r=(x+1)*R/2;w=w*R/2
        assert r[-1]>T+drv.W
        self.r,self.w=r,w
        ns=canonical(r,p,R)
        self.G,self.L,self.Gp,self.Lp=[x.astype(complex) for x in ns]
        self.GT,self.LT,self.GpT,self.LpT=[(x.T*w).copy().astype(complex) for x in ns]
        assert np.max(abs((self.GT@self.G).real-np.eye(N)))<1e-7
        assert np.max(abs((self.LT@self.L).real-np.eye(N)))<1e-7
        # Sampled metric normalization; at |t| >= 3W the exact far-tail upper is <= E/W.
        s=np.linspace(-3*drv.W,3*drv.W,901)
        m=np.array([drv.metric(j,r)[0][0] for j in s])
        self.cap=-min(m); assert self.cap>drv.energy/drv.W
        self.eps=np.array([.025,.05,.10,-.05,.05,.05])
        self.energies=np.r_[np.ones(4),self.eps]
    def envelope(self,b):
        return np.r_[b/np.linalg.norm(b),np.zeros(self.N)]
    def apply(self,A,F,Z):
        n=self.N; up,dn=self.u,self.v
        a=up*Z[:n]-dn*Z[n:]; b=dn*Z[:n]+up*Z[n:]
        g,h,gp,hp=self.G@a,self.L@b,self.Gp@a,self.Lp@b
        ri=1/self.r[:,None]
        u=self.GT@(A*(g-h*ri)-.5*F*hp)+self.GpT@(.5*F*h)
        v=self.LT@(A*(-h-g*ri)+.5*F*gp)-self.LpT@(.5*F*g)
        return np.vstack((up*u+dn*v,-dn*u+up*v))
    def test(self):
        z=np.random.default_rng(55)
        q=z.normal(size=(2*self.N,3))+1j*z.normal(size=(2*self.N,3))
        k=np.ones((len(self.r),1))
        r=self.apply(k,k,q)
        const=np.max(abs(r-self.En[:,None]*q))
        A,B,_=self.drv.metric(.3,self.r)
        z=self.apply(A[:,None],(A-B)[:,None],q)
        P=q.conj().T@z
        herm=np.max(abs(P-P.conj().T))/(1+np.max(abs(P)))
        assert const<1e-7 and herm<1e-12
        return float(const),float(herm)
    def solve(self):
        m=2*self.N; num=9
        start=np.zeros((m,num),complex)
        start[:,3:]=self.init[:,None]
        E=self.En[:,None]; eps=self.eps; cap=self.cap
        def step(t,y):
            Z=y[:m*num].reshape(m,num)
            theta=y[m*num].real
            phase=np.exp(-1j*E*t)
            clock=np.exp(-1j*E[:,0]*eps[-1]*theta)
            C=np.column_stack((self.init,Z))*phase; C[:,-1]*=clock
            A,B,ms=self.drv.metric(t,self.r)
            an=A/cap; fn=(A-B)/cap
            H=np.broadcast_to(an[:,None],(len(A),num+1)).copy()
            F=np.broadcast_to(fn[:,None],(len(A),num+1)).copy()
            G=eps[-2]/cap
            H[:,-2]=np.expm1(G*A)/eps[-2]
            F[:,-2]=np.expm1(G*A+.5*np.log1p(-2*G*B))/eps[-2]
            O=self.apply(H,F,C)*phase.conj()
            O[:,-1]=O[:,-1]*clock.conj()-an[0]*E[:,0]*Z[:,-1]
            dst=np.column_stack((O[:,:3],O[:,4:]*eps))*-1j
            return np.r_[dst.ravel(),an[0],norms(O[:,1:4])]
        sol=solve_ivp(step,(-self.T,self.T),np.r_[start.ravel(),np.zeros(4,dtype=complex)],
                      method='DOP853',rtol=self.rtol,atol=self.rtol/50,max_step=self.mstep,dense_output=True)
        assert sol.success
        Y=sol.y[:m*num,-1].reshape(m,num);theta=sol.y[m*num,-1].real
        ff=Y[:,3:].copy();ff[:,-1]*=np.exp(-1j*E[:,0]*eps[-1]*theta)
        ZN=sol.sol(np.linspace(-self.T,self.T,180))[:m*num].reshape(m,num,-1)
        norm_error=float(np.max(abs(np.sum(abs(ZN[:,3:])**2,axis=0)-1)))
        c=list(self.high@Y[:,:3]); exact=list(self.high@ff)
        ck=float(np.linalg.norm(ff[:,1]-ff[:,-1]));assert ck<2e-6 and norm_error<1e-6
        budgets=sol.y[m*num+1:,-1].real
        exact5=ff[:,1]
        errors=[float(np.linalg.norm(exact5-self.init-sum(.05**(j+1)*Y[:,j] for j in range(k)))) for k in [1,2,3]]
        assert np.all(np.array(errors)<np.array([.05**(j+2)*budgets[j] for j in range(3)])+1e-6)
        vals=np.ravel([[z.real,z.imag] for z in [*c,*exact]])
        high_pop=float(np.sum(abs(exact5[:self.N][self.high_idx])**2))
        neg=float(np.sum(abs(exact5[self.N:])**2))
        hi_final_weight_other=float(high_pop-abs(exact[1])**2)
        low_survival=float(abs(self.init@exact5)**2)
        last_phase=float(theta)
        negative_mediated=float(np.linalg.norm(Y[self.N:,0]))
        snapshots=[]
        for t in np.arange(-6,6.001,.04):
            d=sol.sol(t)[:m*num].reshape(m,num)[:,4]
            snapshots.append([float(t),float(abs(self.high@d)),float(np.sum(abs(d[:self.N][self.high_idx])**2)),float(abs(self.init@d)**2)])
        peak=max(snapshots,key=lambda row:row[1])
        return [*vals,*budgets,*errors,ck,norm_error,high_pop,neg,hi_final_weight_other,low_survival,last_phase,negative_mediated,sol.nfev,*peak]
def run(name,R,T,pc,q,tol,step):
    D=Driver(name);P=Probe(D,R,T,pc,q,tol,step)
    return [name,R,T,pc,q,tol,step,P.cap,D.energy,*P.test(),*P.solve()]
header='shape R T pcut q_fac rtol max_step metric_cap_scalarparam scalar_energy constant_H0 hermitian_check'.split()+[s+'_'+z for s in ['Dyson1','Dyson2','Dyson3','lin025','lin05','lin10','lin_neg05','completion05','clock05'] for z in ('Re','Im')]+ 'b2 b3 b4 error1 error2 error3 clock_dif norm_drift high_pop05 neg_pop05 other_high_pop05 low_survival05 clock_theta neg_D1_norm evaluations peak_t peak_fixed_high_amp peak_high_pop peak_low_survival'.split()
if __name__=='__main__':
    variant=sys.argv[1] if len(sys.argv)>1 else 'coarse'
    configs={
      'coarse':[(n,80.,24.,2.4,3,4e-9,.13) for n in ('bump','winner')],
      'refine':[(n,*q) for n in ('bump','winner') for q in [(112.,32.,2.4,3,1e-9,.12),(112.,32.,3.2,3,1e-9,.12),(152.,40.,3.2,3,1e-9,.12)]],
      'independent': [('winner',112.,32.,3.2,4,8e-11,.07),('winner',152.,40.,4.0,3,7e-10,.11),('bump',112.,32.,3.2,4,8e-11,.07)],
    }[variant]
    with open(variant+'.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(header)
        for a in configs:
            u=run(*a);w.writerow(u);f.flush();print(u,flush=True)
