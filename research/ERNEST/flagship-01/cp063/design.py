"""Rank-one exterior mass optimization; double precision proposal only."""
import os,sys,time,json
import numpy as np
from scipy.special import roots_legendre,eval_legendre
from scipy.optimize import minimize
from scipy.linalg import eigh
from scipy.integrate import solve_ivp
from scout import ops,frame,B

def basis(n,N=130):
    x,w=roots_legendre(N);p,w=2*(1+x),2*w
    Q=np.stack([np.sqrt((2*k+1)/4)*eval_legendre(k,x)*np.sqrt(w) for k in range(n)],axis=1)
    return p,w,Q

def matmat(r,p,w,Q):
    d,j=ops(r,p,w)
    d=Q.T@d@Q;j=Q.T@j@Q
    return re(d),re(j)
def re(x):return np.block([[x.real,-x.imag],[x.imag,x.real]])
def zs(R,p,w,Q):
    F=frame(R,p,w)@Q
    return re(F.T@B(R)@F)
def compact(a,M):return a@(M@a)

class Hull:
    def __init__(self,R,s,L,n,steps,mode):
        self.R,self.s,self.L,self.n,self.mode,self.steps=R,s,L,n,mode,steps
        p,w,Q=basis(n)
        self.rs=np.linspace(R,s,2*steps+1)
        self.h=(s-R)/steps
        self.D,self.J=np.moveaxis(np.array([matmat(r,p,w,Q) for r in self.rs]),1,0)
        self.Z=zs(R,p,w,Q);self.T=self.D[0]-self.J[0]
        self.E=np.eye(len(self.Z))
        self.cache=None
    def rhs(self,y,v,d,j,dg,jg,r):
        x=np.sqrt(max(y/r,1e-6))
        return d-x*j,dg-x*jg-(j/(2*r*x))*v
    def eval(self,a):
        if self.cache is not None and np.array_equal(self.cache[0],a):return self.cache[1:]
        da=self.D@a;ja=self.J@a;d=da@a;j=ja@a
        da*=2;ja*=2
        u=self.R;ug=np.zeros_like(a);s=[];jac=[]
        for k in range(0,len(d)-1,2):
            half=self.h/2
            k1,g1=self.rhs(u,ug,d[k],j[k],da[k],ja[k],self.rs[k])
            mid=u+half*k1;mg=ug+half*g1
            k2,g2=self.rhs(mid,mg,d[k+1],j[k+1],da[k+1],ja[k+1],self.rs[k+1])
            u+=self.h*k2;ug=ug+self.h*g2
            r=self.rs[k+2];s.append((r-u)/r);jac.append(-ug/r)
        score=compact(a,self.Z)
        margin=1e-3*(self.rs[2::2]-self.R)**2
        constraints=np.r_[self.L*self.R-a@a,j[0]-.05, d/20,np.array(s)-margin]
        cj=np.r_[[(-2*a),ja[0]],da/20,np.array(jac)]
        if self.mode=="fill":
            constraints=np.r_[constraints,1.0-(d[0]-j[0])-.025];cj=np.r_[cj,[-da[0]+ja[0]]]
        self.cache=(a.copy(),score,constraints,cj,np.array(s),d,j)
        return self.cache[1:]
    def fit(self,init):
        cs=[dict(type="ineq",fun=lambda a:self.eval(a)[1],jac=lambda a:self.eval(a)[2])]
        if self.mode=="pure":cs+=[dict(type="eq",fun=lambda a:compact(a,self.T)-1,jac=lambda a:2*self.T@a)]
        return minimize(lambda a:-compact(a,self.Z),init,method='SLSQP',jac=lambda a:-2*self.Z@a,
                        constraints=cs,options={'maxiter':180,'ftol':2e-10})
    def seeds(self):
        rng=np.random.default_rng(47)
        for t in [.12,.30,.45]:
            M=self.Z-t*self.T-.32*np.mean(self.D-self.J,axis=0)
            eig,V=eigh(M,subset_by_index=(len(M)-2,len(M)-1))
            a=V[:,-1]*np.sqrt(self.L*self.R)*.8
            yield a
        for c in range(4):
            M=self.Z-(.25+.1*c)*self.T
            eig,V=eigh(M,subset_by_index=(len(M)-4,len(M)-1))
            a=V[:,-4:]@rng.standard_normal(4)+.02*rng.standard_normal(len(M))
            yield np.sqrt(self.L*self.R)*.8*a/np.linalg.norm(a)
if __name__=='__main__':
    R=int(sys.argv[1]);mode=sys.argv[2];n=int(sys.argv[3]) if len(sys.argv)>3 else 20
    s={6:7.46,9:10.54}[R];L={6:1,9:.75}[R]
    M=Hull(R,s,L,n,70,mode)
    records=[]
    for k,a in enumerate(M.seeds()):
        o=M.fit(a);z,c,jac,q,d,j=M.eval(o.x)
        score=z if min(c)>-1e-7 else -100
        print(dict(R=R,mode=mode,n=n,k=k,status=o.status,nit=o.nit,z=z,feas=float(min(c)),
                   d0=d[0],j0=j[0],gap=1-d[0]+j[0],qmax=1-min(q),norm=o.x@o.x),flush=True)
        records.append((score,o.x))
    x=max(records,key=lambda k:k[0])[1]
    with open(f"fit_{R}_{mode}_{n}.json","w") as f:json.dump(dict(R=R,L=L,s=s,n=n,mode=mode,x=x.tolist()),f,indent=2)
