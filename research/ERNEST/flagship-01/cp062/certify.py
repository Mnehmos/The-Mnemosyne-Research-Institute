"""All-sign Dirac-current enclosure. Floating candidates are proof-checked."""
import json,sys
from fractions import Fraction as F
from math import lcm, factorial
import numpy as np
from scipy.special import roots_legendre
from base_cert import I, iv, gauss_grid, center, exactdot, sqsum, Q, QL

def ldl_exact(a):
    a=[[F(z) for z in row] for row in a]
    prev=[]
    for k in range(len(a)):
        d=a[k][k]; assert d>0
        prev.append(d)
        for j in range(k+1,len(a)):
            for i in range(j,len(a)):
                a[i][j]=a[j][i]=a[i][j]-a[i][k]*a[j][k]/d
    return min(prev)

def candidate(r):
    # Approximate local kernel Gram only to propose a near-optimal envelope.
    x,w=roots_legendre(80);p=2*(1+x);w*=2
    E=np.hypot(1,p);z=p*float(r)
    a=np.sqrt(w*(E+1)/np.pi)/E;b=p*np.sqrt(w/(np.pi*(E+1)))/E
    s=np.sin(z);c=np.cos(z);h=c-np.sinc(z/np.pi)
    V=np.array([a*s,b*h,a*p*c,-p*b*(s+h/z)])
    G=V@V.T
    k,U=np.linalg.eigh(G)
    sq=(U*np.sqrt(k))@U.T;inv=(U/np.sqrt(k))@U.T
    K=np.block([[np.zeros((2,2)),-np.eye(2)],[np.eye(2),np.zeros((2,2))]])
    L=sq@K@sq; l,T=np.linalg.eigh(-L@L)
    A=inv@((T*np.sqrt(np.maximum(l,0)))@T.T)@inv/2
    A=(A+A.T)/2+1e-7*np.eye(4)
    A=[[F(round(float(a)*2**36),2**36) for a in row] for row in A]
    Z=[[F(int(z),2) for z in row] for row in K.astype(int)]
    # Verify Hermitian A+iK/2 and therefore also A-iK/2 by conjugation.
    M=[aa+[-z for z in zz] for aa,zz in zip(A,Z)]+[zz+aa for aa,zz in zip(A,Z)]
    pivot=ldl_exact(M)
    bound=max(sum(abs(A[i][j])+abs(Z[i][j]) for j in range(4)) for i in range(4))
    return A,pivot,bound

def data(R,s,tplus,tminus,u,npanel,mr,mj,kind):
    pp=[]
    for p,w in gauss_grid(F(4),npanel):
        E=iv.sqrt(1+p*p)
        ar=iv.sqrt(w*(E+1)/iv.pi)/E;br=p*iv.sqrt(w/(iv.pi*(E+1)))/E
        pp.append((p,E,ar,br))
    rr=[(I(R),iv.mpf(1),0,None)]
    rr += [(I(R)+r,iv.sqrt(w/I(s-R)),1,None) for r,w in gauss_grid(s-R,mr)]
    minp=F(1);maxnorm=F(0)
    if kind=='free':
        for j in range(mj+1):
            r=R+(s-R)*F(j,mj)
            A,pivot,bd=candidate(r)
            minp=min(minp,pivot);maxnorm=max(maxnorm,bd)
            rr.append((I(r),iv.sqrt(I(F(1,(2 if j in (0,mj) else 1)*mj))),2,[[I(x) for x in row] for row in A]))
    elif kind=='out':
        for r,w in gauss_grid(s-R,mr):
            rr.append((I(R)+r,iv.sqrt(w/I(s-R)),3,None))
    else:raise ValueError(kind)
    cols=6+4*(len(rr)-1)
    X=np.zeros((6*npanel,cols),np.int64);Y=np.zeros_like(X);Z=np.zeros_like(X)
    a=I(1/R);t=I(tplus+tminus);k=I(tminus-tplus);uv=I(u)
    for j,(r,w,mode,A) in enumerate(rr):
        idx=0 if j==0 else 6+4*(j-1)
        for i,(p,E,ar,br) in enumerate(pp):
            x=p*r
            sn=iv.sin(x);cs=iv.cos(x);hh=cs-sn/x
            f=w*ar*sn;h=w*br*hh
            if mode!=1:
                gp=w*ar*p*cs;hp=-w*br*p*(sn+hh/x)
            if mode==0:
                g=E*f;m=E*h
                vals=[f,h,g,m,gp,hp]
                re=[f-a*h-t*g,-a*f-h-t*m,-t*f,-t*h,0,0]
                im=[k*gp,k*hp,0,0,-k*f,-k*h]
            elif mode==1:
                g=E*f;m=E*h;vals=[f,h,g,m]
                re=[-uv*g,-uv*m,-uv*f,-uv*h];im=[0]*4
            elif mode==2:
                vals=[f,h,gp,hp]
                re=[uv*sum(x*y for x,y in zip(row,vals)) for row in A]
                im=[uv*gp/2,uv*hp/2,-uv*f/2,-uv*h/2]
            else:
                vals=[f,h,gp,hp]
                re=[0]*4;im=[uv*gp,uv*hp,-uv*f,-uv*h]
            n=len(vals)
            X[i,idx:idx+n]=[center(x) for x in vals]
            Y[i,idx:idx+n]=[center(x) if x!=0 else 0 for x in re]
            Z[i,idx:idx+n]=[center(x) if x!=0 else 0 for x in im]
    return X,Y,Z,minp,maxnorm

def calc(R,L,s,tplus,tminus,u,raw,guard,kind='free',npanel=96,mr=12,mj=144):
    # Y+iZ encodes X*C. Direct transpose gives the complex conjugate of the
    # desired Hermitian operator; certify that conjugate (same order bound).
    X,Y,Z,pivot,maxnorm=data(R,s,tplus,tminus,u,npanel,mr,mj,kind)
    Tr=exactdot(X,Y);Tm=exactdot(X,Z)
    assert max(abs(int(Tr.min())),abs(int(Tr.max())),abs(int(Tm.min())),abs(int(Tm.max())))<2**62
    Tr=Tr+Tr.T;Tm=Tm-Tm.T
    H=L*R; tau=raw-tplus-tminus-u-guard
    assert tau>0
    A=float(tau)*np.eye(len(Tr))-float(H/(2*Q**2))*(Tr.astype(float)+1j*Tm.astype(float))
    C=np.linalg.cholesky(A)
    Cr=np.rint(QL*C.real).astype(np.int64);Cm=np.rint(QL*C.imag).astype(np.int64)
    def safe(A):
        assert max(abs(int(A.min())),abs(int(A.max())))<2**62
        return A
    Sr=safe(exactdot(Cr,Cr))+safe(exactdot(Cm,Cm))
    P=safe(exactdot(Cm,Cr));Sm=P-P.T
    den=lcm(tau.denominator,(H/(2*Q**2)).denominator,QL**2)
    a=int(tau*den);b=int(H*den/(2*Q**2));c=den//QL**2
    xxx=zip(Tr.tolist(),Tm.tolist(),Sr.tolist(),Sm.tolist())
    res=max(sum(abs((a if i==j else 0)-b*x-c*z)+abs(-b*y-c*w)
                   for j,(x,y,z,w) in enumerate(zip(*row))) for i,row in enumerate(xxx))
    eps_res=I(F(res,den))
    ex=iv.sqrt(iv.mpf(X.size))/Q;ey=iv.sqrt(iv.mpf(2*X.size))/Q
    xn=iv.sqrt(iv.mpf(sqsum(X)))/Q;yn=iv.sqrt(iv.mpf(sqsum(Y)+sqsum(Z)))/Q
    eps_alg=I(H)*(ex*yn+ey*xn+ex*ey)
    assert (eps_res+eps_alg).b<I(guard).a
    C1=iv.exp(I(s)/3)*I(F(16,231))*I(F(6,npanel))**6
    delta=20*C1;deltaJ=60*C1;deltaL=64*C1
    # Target augmented F (density + derivatives) has norm at most sqrt(6^2+8^2)=10.
    lossL=I(1+1/R+tplus+tminus+abs(tplus-tminus))*(20+deltaL)*deltaL
    lossD=I(u)*(12+delta)*delta
    g6=I(F(factorial(6)**4,13*factorial(12)**3))
    er=36*g6*I(8*(s-R)/mr)**12
    if kind=='free':
        # Integrated linear-interpolation error for J'' bound 1024; plus verified majorant coordinates.
        linterp=I(F(1024,12)*((s-R)/mj)**2)
        lossJ=I(u)*(I(maxnorm)*(18+deltaJ)*deltaJ+linterp)
    else:
        # J^(12) <= 2*(2*2*4)*8^12 = 32*8^12.
        linterp=32*g6*I(8*(s-R)/mr)**12
        lossJ=I(u)*((18+deltaJ)*deltaJ+linterp)
    funcs=I(H)*(lossL+lossD+I(u)*er+lossJ)
    final=I(raw)+funcs
    assert final.b<1
    return dict(R=str(R),s=str(s),cap=str(L),kind=kind,
        multipliers=list(map(str,[tplus,tminus,u])),raw=str(raw),guard=str(guard),
        npanel=npanel,mr=mr,mj=mj,shift_res_upper=float(eps_res.b),
        entry_error_upper=float(eps_alg.b),min_majorant_exact_pivot=float(pivot),
        majorant_norm_upper=float(maxnorm),interpolation_operator_error_upper=float(linterp.b),
        total_functional_error_upper=float(funcs.b),outward_ceiling=str(final.b))
if __name__=='__main__':
    k=int(sys.argv[1]); mode=sys.argv[2];extra=map(int,sys.argv[3:])
    cases={
        ('free',0):['6','1','7.46','.154','.182','.165','.927','.003'],
        ('free',1):['9','.75','10.54','.156','.185','.174','.971','.003'],
        ('out',0):['6','1','7.46','.144','.178','.182','.856','.003'],
        ('out',1):['9','.75','10.54','.145','.180','.197','.892','.003'],
    }
    data0=calc(*map(F,cases[(mode,k)]),mode,*extra)
    print(json.dumps(data0,indent=2))
