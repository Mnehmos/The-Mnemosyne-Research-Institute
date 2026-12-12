"""Relaxed complex positive-frequency gate for inward-current pure/mixed sources."""
import csv,sys
import numpy as np
from scipy.linalg import eigh
from scipy.interpolate import CubicSpline
from scipy.optimize import linprog
from gate import Mat,frame
def row(D,V):
    return np.einsum('xi,aij,xj->xa',V.conj(),D,V,optimize=True).real
class Flow(Mat):
    def __init__(self,P,N,order=420,dr=.048):
        super().__init__(P,N,order,dr)
        g,h,_,_,gp,hp=frame(P,N,order,self.r)
        A=g[...,None]*gp[...,None,:]+h[...,None]*hp[...,None,:]
        self.J=CubicSpline(self.x,self.W.T@(-2j*(A-A.transpose(0,2,1)))@self.W)
def solve(M,x,mode,loops=36,full=False,outer=False):
    s=np.unique(np.r_[np.linspace(.14,14,86),np.linspace(14,38,29),np.linspace(38,100,25),M.refx,150.,x])
    Z=(M.D(x)-M.Pt(x))*.5;q=M.Q(s);j=M.J(s);d=M.D(s);d0=M.D(x)-M.J(x)
    if mode=='pure':
        D=np.r_[d0[None],q,j,-d,M.Cref[None]]
        obj=np.r_[[1.],np.ones(len(s)),np.zeros(2*len(s)),1.]
        neq=1
    elif mode=='mixed':
        D=np.r_[q,j,d0[None],M.Cref[None]]
        obj=np.r_[np.ones(len(s)),np.zeros(len(s)),[1.,1.]]
        neq=0
    else:
        assert mode=='counterflow'
        jc=M.J.antiderivative()
        intj=(jc(s)-jc(0))/s[:,None,None]
        D=np.r_[q,q+intj,d0[None],(M.D(x)+M.J(x))[None],M.Cref[None]]
        obj=np.ones(len(D))
        neq=0
    if outer:
        points=np.unique(np.r_[x,M.x[M.x>x]])
        integ=CubicSpline(points,np.sqrt(x/points)[:,None,None]*M.J(points)).antiderivative()
        rr=np.unique(np.r_[x+np.geomspace(.06,max(M.refx-x,.07),32),s[s>x+.025]])
        rr=rr[(rr>x)&(rr<=M.refx)]
        rows2=(rr[:,None,None]*M.Q(rr)-x*M.Q(x)-(integ(rr)-integ(x)))/(rr-x)[:,None,None]
        D=np.r_[D,rows2];obj=np.r_[obj,np.ones(len(rr))]
        if mode=='counterflow':
            Jint=M.J.antiderivative()
            rows3=(rr[:,None,None]*M.Q(rr)-x*M.Q(x)+(Jint(rr)-Jint(x)))/(rr-x)[:,None,None]
            D=np.r_[D,rows3];obj=np.r_[obj,np.ones(len(rr))]
    norm=np.maximum(np.linalg.norm(D.reshape(len(D),-1),axis=1),1e-5)
    D=D/norm[:,None,None];obj=obj/norm
    N=M.N;rng=np.random.default_rng(123+N)
    Vr=rng.normal(size=(8*N,N));Vi=rng.normal(size=(8*N,N))
    V=np.r_[np.eye(N),Vr+1j*Vi,Vr]
    V/=np.linalg.norm(V,axis=1)[:,None]
    upper=float(eigh(Z,M.Cref)[0][-1]);record=[]
    rows=row(D,V);z0=row(Z[None],V)[:,0]
    for i in range(loops):
        q=linprog(obj,A_ub=-rows,b_ub=-z0,bounds=[(-1500,1500)]*neq+[(0,1500)]*(len(D)-neq),method='highs')
        if not q.success:break
        y=q.x.copy();y[neq:]=np.maximum(y[neq:],0.)
        L,U=eigh(np.einsum('a,aij->ij',y,D)-Z)
        fix=max(0.,-L[0]+3e-9)/np.linalg.eigvalsh(M.Cref)[0]
        cand=fix+obj@y
        if cand<upper:upper=float(cand);record=[float(fix),float(L[0])]
        if L[0]>-2e-8:break
        X=U[:,L<-1e-8].T
        rows=np.r_[rows,row(D,X)];z0=np.r_[z0,row(Z[None],X)[:,0]]
        V=np.r_[V,X]
    out=linprog(-z0,A_ub=rows[:,neq:].T,b_ub=obj[neq:],A_eq=rows[:,:neq].T if neq else None,b_eq=obj[:neq] if neq else None,bounds=(0,None),method='highs')
    lo=float(-out.fun) if out.success else np.nan
    assert not(lo>upper+1e-6)
    r=[M.P,M.N,x,x/M.P,mode,upper,lo,len(rows),i+1,*(record or [0.,0.])]
    if full:
        assert out.success and len(out.x)==len(V)
        return r,np.einsum('a,ai,aj->ij',out.x,V,V.conj())
    return r
if __name__=='__main__':
    opts=[(P,10,[.7,2.,4.,5.5,10,20,28]) for P in [2.,4.,8.,16.]]
    with open('flow.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow('Pmax N x_target r_target case dual_upper sampled_lower cuts iters repair min_eig'.split())
        for P,N,xs in opts:
            B=Flow(P,N)
            for x in xs:
                for pat in ['pure','mixed']:
                    u=solve(B,x,pat);w.writerow(u);f.flush();print(u,flush=True)
