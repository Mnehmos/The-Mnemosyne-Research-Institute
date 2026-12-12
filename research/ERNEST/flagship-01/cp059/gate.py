"""Finite-basis positive Dirac tangent gate; PSD dual via eigenvector cuts."""
import csv,sys,json,os
import numpy as np
from scipy.special import roots_legendre,eval_legendre
from scipy.integrate import cumulative_simpson
from scipy.linalg import eigh
from scipy.optimize import linprog,minimize_scalar
from scipy.interpolate import CubicSpline
pi=np.pi
def symmetric(x,y):
    return (x[...,None]*y[...,None,:]+y[...,None]*x[...,None,:])/2
def frame(P,N,order,r):
    x,w=roots_legendre(order);p=.05+(P-.05)*(x+1)/2;w*=(P-.05)/2
    b=np.exp(1-1/(1-x*x))
    B=np.array([b*eval_legendre(k,x) for k in range(N)]).T
    E=np.hypot(1,p); u=np.sqrt((E+1)/(2*E)); d=p*u/(E+1)
    M=B.T@(B*w[:,None]); l,V=eigh(M);B=B@((V/l**.5)@V.T)
    T=np.sqrt(2/pi)*B*w[:,None];z=r[:,None]*p
    sn=np.sin(z);co=np.cos(z)
    F=co-np.sinc(z/pi);D=-sn-np.divide(F,z,out=np.zeros_like(F),where=z!=0)
    j=np.abs(z)<.004;Z=z[j];F[j]=-Z**2/3+Z**4/30-Z**6/840
    D[j]=-2*Z/3+2*Z**3/15-Z**5/140
    g=sn@(u[:,None]*T);h=F@(d[:,None]*T)
    ge=sn@((u*E)[:,None]*T);he=F@((d*E)[:,None]*T)
    gp=co@((u*p)[:,None]*T);hp=D@((d*p)[:,None]*T)
    return g,h,ge,he,gp,hp
class Mat:
    def __init__(self,P,N,order=420,dr=.038,rmax=180):
        self.P,self.N,self.order=P,N,order
        self.x=np.unique(np.r_[np.linspace(0,48,int(48/dr)+1),np.linspace(48,rmax,int((rmax-48)/(.16+dr))+1)])
        self.r=self.x/P
        g,h,ge,he,gp,hp=frame(P,N,order,self.r)
        D=4*(symmetric(g,ge)+symmetric(h,he))
        W=4*(symmetric(h,gp)-symmetric(g,hp))
        U=cumulative_simpson(D,x=self.r,axis=0,initial=0.)
        U[1:]/=self.r[1:,None,None]
        Q=U[-1]; la,V=eigh(Q);assert la[0]>1e-10
        R=(V/np.sqrt(la))@V.T
        self.W=R;self.Cref=R.T@Q@R
        self.D=CubicSpline(self.x,R.T@D@R)
        self.Pt=CubicSpline(self.x,R.T@W@R)
        self.Q=CubicSpline(self.x,R.T@U@R)
        self.refx=self.x[-1];self.qmin=la[0]
def outer(P,N,order=420,dr=.038,rmax=180):
    return Mat(P,N,order,dr,rmax)
def constraints(x0,M,extra=None):
    xg=np.unique(np.r_[np.linspace(.14,14,86),np.linspace(14,38,29),np.linspace(38,100,26),
                        [112,125,150,M.refx],x0+np.array([-.18,-.07,.07,.18]),([] if extra is None else extra)])
    xg=xg[(xg>.02)&(xg<=M.refx)]
    EQ=np.array([M.Q(x0),M.D(x0)])
    AA=np.r_[M.Q(xg),-M.D(xg),M.Cref[None]]
    b=np.r_[np.ones(len(xg)),np.zeros(len(xg)),1.]
    # Rescale constraints without changing the feasible set.
    ee=np.linalg.norm(EQ.reshape(2,-1),axis=1); aa=np.maximum(np.linalg.norm(AA.reshape(len(AA),-1),axis=1),1e-5)
    E=EQ/ee[:,None,None]; A=AA/aa[:,None,None]
    return E,A,1/ee,b/aa,xg
def ddrow(D,V):
    return np.einsum('xi,aij,xj->xa',V,D,V,optimize=True)
def solve(M,x,loops,extra=None):
    N=M.N
    E,A,e,b,grid=constraints(x,M,extra)
    Z=(M.D(x)-M.Pt(x))/2
    D=np.r_[E,A]; obj=np.r_[e,b]
    rng=np.random.default_rng(729+N)
    V=np.r_[np.eye(N),rng.normal(size=(6*N,N))]
    V=V/np.linalg.norm(V,axis=1)[:,None]
    rows=ddrow(D,V); z0=ddrow(Z[None],V)[:,0]
    upper=float(eigh(Z,M.Cref)[0][-1])
    record=None
    bounds=[(-1500,1500)]*2+[(0,1500)]*len(A)
    for i in range(loops):
        q=linprog(obj,A_ub=-rows,b_ub=-z0,bounds=bounds,method='highs')
        if not q.success:break
        y=q.x.copy();y[2:]=np.maximum(y[2:],0.)
        R=np.einsum('a,aij->ij',y,D)-Z
        l,U=eigh(R)
        repair=max(0.,-l[0]+2e-9)/np.linalg.eigvalsh(M.Cref)[0]
        cost=float(obj@y+repair)
        if cost<upper:
            upper=cost;record=(y,repair,l[0])
        if l[0]>-2e-8:break
        add=U[:,l<-1e-8].T
        V=np.r_[V,add];rows=np.r_[rows,ddrow(D,add)];z0=np.r_[z0,ddrow(Z[None],add)[:,0]]
    # Lower bound is obtained only on the sampled columns and constraints, not on all radii.
    R=ddrow(D,V);z=ddrow(Z[None],V)[:,0]
    p=linprog(-z,A_ub=R[:,2:].T,b_ub=b,A_eq=R[:,:2].T,b_eq=e,bounds=(0,None),method='highs')
    X=np.zeros((N,N)); val=np.nan
    if p.success:
        X=np.einsum('a,ai,aj->ij',p.x,V,V); val=float(-p.fun)
        assert not val>upper+1e-6
    l=np.linalg.eigvalsh(X); purity=(l[-1]/sum(l)) if l[-1]>0 else np.nan
    return dict(upper=upper,lower=val,purity=purity,X=X,cuts=len(V),iters=i+1,record=record,ref_w=np.linalg.eigvalsh(M.Cref)[0],grid=grid)
if __name__=='__main__':
    mode=sys.argv[1] if len(sys.argv)>1 else 'scan'
    os.makedirs(mode,exist_ok=True)
    targets=[.7,1.2,2.,3.,4.,5.5,7.5,10.,14.,20.,28.]
    if mode=='scan':
        cfg=[(P,N,targets) for P in (2.,4.,8.,16.) for N in (8,12)]
        loops=24;order=360;dr=.05
    else:
        with open('scan.csv') as f:r=list(csv.DictReader(f))
        cfg=[]
        for P in (2.,4.,8.,16.):
            ss=[a for a in r if float(a['Pmax'])==P and int(a['N'])==12]
            ss.sort(key=lambda a:float(a['lower']) if a['lower']!='nan' else -1e10,reverse=True)
            key=[float(a['x_target']) for a in ss[:3]]
            if len(key)>0:cfg.extend((P,N,key) for N in (12,18))
        loops=54;order=620;dr=.024
    with open(mode+'.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow('Pmax N order dx x_target r_target dual_upper sampled_primal purity cuts iters ref_eigmin repair uncertified_min_eig'.replace('sampled_primal','lower').split())
        for P,N,targets in cfg:
            M=Mat(P,N,order,dr)
            for x in targets:
                a=solve(M,x,loops)
                nm=f'{mode}/{P}_{N}_{x}.npz'
                if a['record'] is None: Y,delta,lb=np.array([]),0.,0.
                else:Y,delta,lb=a['record']
                np.savez_compressed(nm,X=a['X'],Y=Y,repair=delta,grid=a['grid'])
                row=[P,N,order,dr,x,x/P,a['upper'],a['lower'],a['purity'],a['cuts'],a['iters'],a['ref_w'],delta,lb]
                w.writerow(row);f.flush();print(row,flush=True)
