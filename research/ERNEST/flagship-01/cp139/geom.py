"""Fourth-order Taylor jets in (t,r,theta); phi is ignorable."""
from itertools import product
from math import factorial, comb
import numpy as np

P=sorted((p for p in product(range(5), repeat=3) if sum(p)<=4),key=lambda p:(sum(p),p))
F={p:i for i,p in enumerate(P)}
pairs=[[(F[q],F[tuple(a-b for a,b in zip(p,q))]) for q in P
         if all(a>=b for a,b in zip(p,q))] for p in P]
def z(shape=()):
    return np.zeros((len(P),)+tuple(shape))
def sjet(t):
    a=z(np.shape(t)); a[0]=t;return a
def d(j,a):
    b=z(a.shape[1:])
    if j<3:
        for i,p in enumerate(P):
            v=list(p);v[j]+=1
            if tuple(v) in F: b[i]=a[F[tuple(v)]]*v[j]
    return b
def series(a,b,expr):
    # Bilinear contraction computed coefficientwise by Cauchy products.
    return np.asarray([sum(np.einsum(expr,a[i],b[j],optimize=False)
                           for i,j in pp) for pp in pairs])
def mul(a,b):return series(a,b,'..., ... -> ...')
def exp(a):
    u=a-sjet(a[0]);c=sjet(1.);out=c.copy()
    for i in range(1,5):
        c=mul(c,u)/i;out+=c
    return out*np.exp(a[0])
def inv(a):
    u=-(a-sjet(a[0]))/a[0];c=sjet(1.);out=c.copy()
    for i in range(4):
        c=mul(c,u);out+=c
    return out/a[0]
def variable(k,v):
    a=sjet(v);p=[0,0,0];p[k]=1;a[F[tuple(p)]]=1;return a
def evaluate(U,ell,R,theta=np.pi/2):
    rr=variable(1,R);R2=mul(rr,rr)
    st=z()
    for j in range(5):st[F[(0,0,j)]]=np.sin(theta+j*np.pi/2)/factorial(j)
    st2=mul(st,st)
    L2=exp(2*ell)
    g=z((4,4));ig=z((4,4))
    g[:,0,0]=-sjet(1.)+mul(L2,mul(U,U))
    g[:,0,1]=g[:,1,0]=-mul(L2,U);g[:,1,1]=L2
    g[:,2,2]=R2;g[:,3,3]=mul(R2,st2)
    ig[:,0,0]=-sjet(1.);ig[:,0,1]=ig[:,1,0]=-U
    ig[:,1,1]=exp(-2*ell)-mul(U,U)
    ig[:,2,2]=inv(R2);ig[:,3,3]=inv(g[:,3,3])
    dg=np.stack([d(q,g) for q in range(4)],axis=1)
    X=(dg+dg.transpose(0,2,1,3)-dg.transpose(0,2,3,1))/2
    Ga=series(ig,X,'ae,bce->abc')
    dt=np.stack([d(q,Ga) for q in range(4)],axis=1) # derivative,upper,lower,lower
    Q=series(Ga,Ga,'ace,edb->abcd')
    Rm=dt.transpose(0,2,4,1,3)-dt.transpose(0,2,4,3,1)+Q-Q.transpose(0,1,2,4,3)
    Ric=np.einsum('pabad->pbd',Rm)
    Sc=series(ig,Ric,'ab,ab->')
    Gi=Ric[0]-.5*g[0]*Sc[0]
    nr=np.array([1.,U[0],0,0]); sr=np.array([0.,np.exp(-ell[0]),0,0])
    er=np.array([0.,0.,1./R,0])
    def frame(T):
        return np.array([nr@T@nr,sr@T@sr,er@T@er,-nr@T@sr])
    Dsc=np.array([d(i,Sc)[0] for i in range(4)])
    D2sc=np.array([[d(i,d(j,Sc))[0] for j in range(4)] for i in range(4)])
    Hess=D2sc-np.einsum('eij,e->ij',Ga[0],Dsc)
    box=np.sum(ig[0]*Hess)
    Dr=np.stack([d(i,Ric) for i in range(4)],axis=1)
    B=series(Ga,Ric,'eab,ec->abc')
    Dr-=B+B.transpose(0,1,3,2)
    D2r=np.stack([d(i,Dr)[0] for i in range(4)],axis=0)
    D2r-=np.einsum('eab,ecd->abcd',Ga[0],Dr[0])+np.einsum('eac,bed->abcd',Ga[0],Dr[0])+np.einsum('ead,bce->abcd',Ga[0],Dr[0])
    boxRic=np.einsum('ab,abcd->cd',ig[0],D2r)
    RicUp=ig[0]@Ric[0]@ig[0];Rc2=np.sum(Ric[0]*RicUp)
    Rdown=np.einsum('ae,ebcd->abcd',g[0],Rm[0])
    rv=np.einsum('acbd,cd->ab',Rdown,RicUp)
    EH=2*Sc[0]*Ric[0]-.5*g[0]*Sc[0]**2+2*(g[0]*box-Hess)
    EQ=2*rv-.5*g[0]*Rc2+boxRic+.5*g[0]*box-Hess
    EC=2*EQ-2*EH/3
    return dict(Sc=Sc[0],boxSc=box,Einstein=frame(Gi),ER=frame(EH),EC=frame(EC),
                ricci_trace_error=np.sum(ig[0]*boxRic)-box,
                R_trace_error=np.sum(ig[0]*EH)-6*box,
                C_trace_error=np.sum(ig[0]*EC),metric_inverse_error=np.max(abs(g[0]@ig[0]-np.eye(4))))
