"""Center-to-exterior R4 integration with exact target constraints in proposal mesh."""
import sys,json
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import eigh
from design import basis,matmat,zs,compact

class Fit:
    def __init__(self,R,s,L,n,mode,ni,ne):
        self.R,self.s,self.L,self.n,self.mode=R,s,L,n,mode
        self.ni,self.ne=ni,ne
        self.r=np.r_[np.linspace(0,R,2*ni+1),np.linspace(R,s,2*ne+1)[1:]]
        self.k=2*ni
        p,w,Q=basis(n,160)
        self.D,self.J=np.moveaxis(np.array([matmat(r,p,w,Q) for r in self.r]),1,0)
        self.Z=zs(R,p,w,Q)
        self.T=self.D[self.k]-self.J[self.k]
        self.last=None
        self.sel=np.arange(2,len(self.r),2)
        self.sel=self.sel[self.sel!=self.k]
        self.margin=8e-4*np.minimum(abs(self.r[self.sel]-R),1.)**2
        if mode=="mixed":
            def bump(c,w):
                x=(self.r-c)/w
                b=np.zeros_like(x);ii=abs(x)<1;b[ii]=np.exp(2*(1-1/(1-x[ii]**2)))
                return b
            self.bR=bump(R,.25)
            self.bI=bump(R-1.15,.6)
    def all(self,x):
        if self.last is not None and np.array_equal(self.last[0],x):return self.last[1:]
        aa=x[:2*self.n]
        da=self.D@aa;ja=self.J@aa;d=da@aa;j=ja@aa
        da*=2;ja*=2
        g=1-d[self.k]+j[self.k];dg=-da[self.k]+ja[self.k]
        if self.mode=="mixed":
            d=d+g*self.bR+x[-1]*self.bI
            da=np.c_[da+self.bR[:,None]*dg,self.bI];ja=np.c_[ja,np.zeros(len(ja))]
        u=0.;ug=np.zeros(len(x))
        qs=[];us=[]
        def rhs(k,u,U):
            r=self.r[k]
            if not k:return 0.,np.zeros_like(U)
            val=max(u/r,0)
            v=np.sqrt(val)
            z=-j[k]/(2*r*v) if val>1e-18 else 0
            return d[k]-v*j[k],da[k]-v*ja[k]+z*U
        for k in range(0,len(self.r)-1,2):
            h=self.r[k+2]-self.r[k]
            k1,c1=rhs(k,u,ug)
            k2,c2=rhs(k+1,u+h*k1/2,ug+h*c1/2)
            k3,c3=rhs(k+1,u+h*k2/2,ug+h*c2/2)
            k4,c4=rhs(k+2,u+h*k3,ug+h*c3)
            u+=h*(k1+2*k2+2*k3+k4)/6
            ug=ug+h*(c1+2*c2+2*c3+c4)/6
            qs.append(u/self.r[k+2]);us.append(ug/self.r[k+2])
        qs=np.array(qs);us=np.array(us)
        ki=self.ni-1
        aidx=self.sel//2-1
        er=qs[ki]-1
        eq=np.array([er]);ej=np.array([us[ki]])
        if self.mode=='pure':
            eq=np.r_[eq,-g];ej=np.r_[ej,[-dg]]
        zero=np.zeros(len(x)-len(aa))
        ineq=np.r_[self.L*self.R-aa@aa,d/20,1-qs[aidx]-self.margin,j[self.k]-.05]
        ij=np.r_[[np.r_[-2*aa,zero]],da/20,-us[aidx],[ja[self.k]]]
        if self.mode=='mixed':
            ineq=np.r_[ineq,g-.01,x[-1]]
            ij=np.r_[ij,[np.r_[dg,0],np.r_[aa*0,1]]]
        z=compact(aa,self.Z);zj=np.r_[2*self.Z@aa,zero]
        self.last=(x.copy(),z,zj,eq,ej,ineq,ij,qs,float(g))
        return self.last[1:]
    def fit(self,init):
        return minimize(lambda x:-self.all(x)[0],init,jac=lambda x:-self.all(x)[1],method='SLSQP',
                        constraints=[dict(type='eq',fun=lambda x:self.all(x)[2],jac=lambda x:self.all(x)[3]),
                                     dict(type='ineq',fun=lambda x:self.all(x)[4],jac=lambda x:self.all(x)[5])],
                        options={'maxiter':220,'ftol':3e-10})
if __name__=='__main__':
    R=int(sys.argv[1]);mode=sys.argv[2]
    s={6:7.46,9:10.54}[R];L={6:1,9:.75}[R];n=20
    ob=Fit(R,s,.985*L,n,mode,110,65)
    data=[np.array(json.load(open(f"fit_{R}_{k}_20.json"))["x"]) for k in ['fill','pure']]
    rng=np.random.default_rng(52013)
    for k in range(3):
        data.append(.96*data[k%2]+.022*rng.normal(size=2*n))
    best=None
    for k,seed in enumerate(data):
        init=seed if mode=="pure" else np.r_[seed,.05]
        o=ob.fit(init)
        z,zj,eq,ej,ineq,ij,q,g=ob.all(o.x)
        ok=np.max(abs(eq))<1e-7 and min(ineq)>-1e-7
        print(dict(R=R,mode=mode,k=k,nit=o.nit,status=o.status,z=z,eq=eq.tolist(),ineq_min=min(ineq),gap=g,qmax=q.max(),ok=ok),flush=True)
        if ok and (best is None or z>best[0]):
            best=(z,o.x.copy())
            with open(f"reserve_{R}_{mode}.json","w") as f:json.dump(dict(R=R,L=L,s=s,n=n,mode=mode,x=best[1][:2*n].tolist(),
                     A=float(best[1][-1]) if mode=="mixed" else 0),f,indent=2)
