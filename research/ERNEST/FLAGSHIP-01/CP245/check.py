"""Independent Pauli identity, exact contact subflow and frozen-source audit."""
import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent/'baseline'))
import numpy as np
import sympy as sp
from scipy.linalg import expm
from run import g0, G, source, rhs, diff
from prior232 import direct
X=np.array([[0,1],[1,0]])
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1,-1])
P=np.stack([X,Y,Z]); I=np.eye(2)
SIG=np.array([1.,-1.])
def bloch(c):
    n=np.sum(abs(c)**2,axis=1)
    v=np.einsum('sak,pab,sbk->spk',c.conj(),P,c).real
    x,y,z=v[:,0],v[:,1],v[:,2]
    return n.sum(0),n[0]-n[1],x.sum(0),x[0]-x[1],y[0]-y[1],z[0]-z[1],y.sum(0),z.sum(0)
def cap(n,J,m,S,R,f,g):
    u=J/n; p=np.sqrt(np.maximum(1-u*u,0)); q=np.exp(S)*m/(4*np.pi*n)
    h=np.exp(S)/(2*R); fc=np.exp(2*S)*R**2*abs(f)/(2*n)
    beta=2*abs(g)*n/R**2
    mid=np.divide(h,2*beta,out=np.full_like(h,np.inf),where=beta>0)
    opt=np.minimum(p,np.maximum(q,mid))
    coarse=h*p+beta*(1-u*u)-fc
    sharp=h*opt+beta*(1-u*u-opt*opt)-fc
    return q,p,fc,coarse,sharp,opt
def solve_pure(n,x,y,z=0.):
    a=np.sqrt(max((n+z)/2,0.))
    if a>0:return np.array([a,(x+1j*y)/(2*a)])
    return np.array([0.,np.sqrt(n)])
def exact():
    a,b,c,d,e,f,g,h=sp.symbols('a b c d e f g h',real=True)
    V=lambda a,b,c,d:(a*a+b*b+c*c+d*d,2*(a*c+b*d),2*(a*d-b*c),a*a+b*b-c*c-d*d)
    n1,x1,y1,z1=V(a,b,c,d);n2,x2,y2,z2=V(e,f,g,h)
    A=(x1+x2)**2-(n1-n2)**2+(x1-x2)**2+(y1-y2)**2+(z1-z2)**2+(y1+y2)**2+(z1+z2)**2-(n1+n2)**2
    assert sp.expand(A)==0
    A0=sp.Matrix([[0,1],[1,0]]);B0=sp.Matrix([[0,-sp.I],[sp.I,0]]);Z0=sp.diag(1,-1)
    assert A0*B0-B0*A0==2*sp.I*Z0 and A0*Z0-Z0*A0==-2*sp.I*B0
    u,x,M,D=sp.symbols('u x M D',real=True)
    # From equality and a feasible unit normalization, D=u M, M²(1-u²)=1-u²-x².
    assert sp.factor((1+u*M)**2-(M+u)**2-x**2)==-M**2*u**0+M**2*u**2-u**2-x**2+1
    assert sp.expand(((1-D)**2-((M-u)**2+x*x))-((1+D)**2-((M+u)**2+x*x))-4*(M*u-D))==0
    return True
def audit():
    rng=np.random.default_rng(245233);K=600
    full=np.zeros((8,K),complex);grad=np.zeros_like(full)
    full[0]=R=rng.uniform(.65,6,K);full[1]=S=rng.uniform(-.5,.5,K)
    c=(rng.normal(size=(2,2,K))+1j*rng.normal(size=(2,2,K)))*rng.uniform(.1,.6,K)
    cx=(rng.normal(size=(2,2,K))+1j*rng.normal(size=(2,2,K)))*.4
    full[4:]=c.reshape(4,K);grad[4:]=cx.reshape(4,K)
    n,d,m,J,Q,U,SY,SZ=bloch(c);Kc=d*d-m*m
    h0,r0,p0,t0,f0,*_=source(full,grad,0)
    h1,r1,p1,t1,f1,*_=source(full,grad,g0)
    theory=-4*g0*np.exp(-2*S)*Kc/R**4
    a=np.einsum('sak,sak->k',c.conj(),h0).real
    W=lambda r,p: 4*np.pi*G*R*np.exp(2*S)*(r-p)
    arr=[np.max(abs(n*n+Kc-J*J-Q*Q-U*U-SY*SY-SZ*SZ)),
         np.max(abs(r1-2*np.exp(-2*S)*a/R**2-theory)),
         max(np.max(abs(r1-r0-theory)),np.max(abs(p1-p0-theory)),np.max(abs(t1-t0-theory))),
         np.max(abs(f1-f0)),np.max(abs(W(r1,p1)-W(r0,p0)))]
    w,w0=rhs(full,.04,g0),rhs(full,.04,0.)
    arr.append(np.max(abs((w[2]-w0[2])[2:-2])))
    stress=0.; flows=0.; inv=0.; qinitial=0.; exactflows=0.; bal=0.; bal0=0.
    for i in range(K):
        for coupling,ref in [(g0,(r1[i],p1[i],t1[i],f1[i])),(0.,(r0[i],p0[i],t0[i],f0[i]))]:
            T,ax=direct(c[:,:,i],cx[:,:,i],R[i],S[i],coupling)
            stress=max(stress,np.max(abs(np.array([T[0,0],T[3,3],T[2,2],T[0,3]])-ref)))
        ti=rng.uniform(-1.7,1.7); v=4*g0*m[i]/R[i]**2
        after=np.array([expm(-1j*ti*(-4*g0/R[i]**2*(s*d[i]*I-m[i]*X)))@c[j,:,i] for j,s in enumerate(SIG)])
        N,D,M,L,q,z,*_=bloch(after[:,:,None]);phi=2*v*ti
        flows=max(flows,abs(q[0]-(Q[i]*np.cos(phi)-U[i]*np.sin(phi))),abs(z[0]-(U[i]*np.cos(phi)+Q[i]*np.sin(phi))))
        inv=max(inv,abs(N[0]-n[i]),abs(D[0]-d[i]),abs(L[0]-J[i]),abs(M[0]-m[i]),abs(M[0]**2-D[0]**2+Kc[i]),abs(q[0]**2+z[0]**2-Q[i]**2-U[i]**2))
        # RHS derivative from contact alone (no frozen-frequency inference).
        dc=-1j*(h1[:,:,i]-h0[:,:,i])
        # Full sourced balances: growth of angular capacity, contact invariant,
        # and continuity of charge/current. Off and on share the instantaneous laws.
        def rates(h):
            dt=-1j*h[:,:,i]
            ns=2*np.einsum('sa,sa->s',c[:,:,i].conj(),dt).real
            v=2*np.einsum('sa,pab,sb->sp',c[:,:,i].conj(),P,dt).real
            return np.r_[ns.sum(),ns@SIG,v[:,0].sum(),v[:,0]@SIG,v[:,1]@SIG,v[:,2]@SIG]
        dn=2*np.einsum('sa,sa->s',c[:,:,i].conj(),cx[:,:,i]).real
        dx=2*np.einsum('sa,ab,sb->s',c[:,:,i].conj(),X,cx[:,:,i]).real
        by,bz=np.einsum('sa,pab,sb->p',c[:,:,i].conj(),P[1:],cx[:,:,i]).imag
        lam=np.exp(S[i])/R[i]
        pred=np.array([-dx@SIG,-dx.sum(),-dn@SIG+2*lam*U[i],-dn.sum()+2*lam*SZ[i],
                       -2*bz-2*v*U[i],2*by-2*lam*m[i]+2*v*Q[i]])
        post=rates(h1); pre=rates(h0)
        bal=max(bal,np.max(abs(post-pred)),np.max(abs(pre-pred+np.r_[0,0,0,0,-2*v*U[i],2*v*Q[i]])))
        capacity=lambda r: 2*(r[-2]*Q[i]+r[-1]*U[i])
        rk=lambda r:2*d[i]*r[1]-2*m[i]*r[2]
        bal0=max(bal0,abs(capacity(post)-4*(-Q[i]*bz+U[i]*by-lam*m[i]*U[i])),
                 abs(capacity(pre)-capacity(post)),abs(rk(post)-rk(pre)))
        rate=2*np.einsum('sa,ab,sb,s->',c[:,:,i].conj(),Y,dc,SIG).real
        qinitial=max(qinitial,abs(rate+2*v*U[i]))
    arr+= [stress,flows,inv,qinitial,bal,bal0]
    suff=[]
    for u in [-1.,-.999,-.8,-.24,0.,.23,.72,.998,1.]:
        p=np.sqrt(max(0.,1-u*u))
        for l in np.linspace(-1.,1.,13):
            q=p*l
            M=0. if p==0 else np.sqrt(max(0.,1-u*u-q*q))/p
            d=u*M
            a=solve_pure((1+d)/2,(M+u)/2,q/2)
            b=solve_pure((1-d)/2,(M-u)/2,-q/2)
            n,d,m,J,Q,U,SY,SZ=bloch(np.stack([a,b])[:,:,None])
            suff.append(max(abs(n[0]-1),abs(Q[0]-q),abs(J[0]-u),abs((m*m-d*d)[0]-(1-u*u-q*q)),abs(U[0]),abs(SY[0])+abs(SZ[0])))
    assert max(arr)<5e-11 and max(suff)<8e-12
    return dict(identity='symbolic degree-4 polynomial identity and commutators',fixtures=K,
                errors=dict(zip(['budget','rho','diagonals','stress_flux','mixed_source','full_rhs_mixed_acceleration','orthonormal_tetrad','rotation','invariants','instantaneous_rotation','full_chiral_balances','full_squared_budget_rates'],map(float,arr))),
                sharp_saturation_fixtures=len(suff),max_sharp_saturation_residual=max(suff))
if __name__=='__main__':
    assert exact()
    z=audit();print(z);Path('algebra.json').write_text(json.dumps(z,indent=2)+'\n')
