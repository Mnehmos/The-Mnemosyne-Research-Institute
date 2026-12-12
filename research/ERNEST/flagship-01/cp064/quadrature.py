"""Continuum mass cut: rigorous operator errors and dyadic PSD residual.
Exact rational logic and mpmath interval elementary functions are the
acceptance path. LAPACK proposes a factor, never certifies one.
"""
from fractions import Fraction as Fr
from math import lcm,factorial
import json,sys
import numpy as np
from mpmath import iv
iv.dps=32
PANEL_P=96
PANEL_R=32
Q=2**29
QL=2**27

def I(x):
    a=Fr(x)
    return iv.mpf(a.numerator)/a.denominator

def poly(x):return (231*x**6-315*x**4+105*x**2-5)/16
def deriv(x):return (1386*x**5-1260*x**3+210*x)/16

rx=list(map(Fr,["-.932469514203152","-.661209386466265","-.238619186083197",
                ".238619186083197",".661209386466265",".932469514203152"]))
rp=Fr(1,10**14)
assert all(rx[k]+rp<rx[k+1]-rp for k in range(5))
assert all(-1<x-rp and x+rp<1 for x in rx)
roots=[]
for x in rx:
    a=I(x-rp);b=I(x+rp)
    assert (poly(a)*poly(b)).b<0
    y=iv.mpf([a.a,b.b])
    roots.append((y,2/((1-y*y)*deriv(y)**2)))

def gauss_grid(end,n):
    step=I(end/n)/2
    for k in range(n):
        for x,w in roots:yield step*(2*k+1+x),w*step

def center(x):
    # Floating conversion only proposes a dyadic, interval checks acceptance.
    n=round(float(x.mid)*Q)
    z=iv.mpf(n)/Q
    # Exact common quantization error bound 1/Q.
    assert abs(x-z).b <= I(Fr(1,Q))
    return n

def exactdot(A,B):
    # Bound every possible partial dot sum by length*maxproduct before int64 BLAS.
    assert A.dtype==B.dtype==np.int64 and A.shape[-1]==B.shape[-1]
    def mx(a):return max(abs(int(a.min())),abs(int(a.max())))
    assert A.shape[-1]*mx(A)*mx(B)<2**63
    return A@B.T

def sqsum(A):return sum(int(x)**2 for x in A.ravel())

def arrays(R,s,t,u,n,m,start):
    pp=[]
    for p,w in gauss_grid(Fr(4),n):
        E=iv.sqrt(1+p*p)
        ar=iv.sqrt(w*(E+1)/iv.pi)/E
        br=p*iv.sqrt(w/(iv.pi*(E+1)))/E
        pp.append((p,E,ar,br))
    rr=[(I(R),iv.mpf(1))]+[(r+I(start),iv.sqrt(w/I(s-start))) for r,w in gauss_grid(s-start,m)]
    X=np.zeros((6*n,4*len(rr)),dtype=np.int64);Y=np.zeros_like(X)
    a=I(1/R);c=I(t);v=I(u)
    for j,(r,w) in enumerate(rr):
        for i,(p,E,ar,br) in enumerate(pp):
            x=p*r
            sn=iv.sin(x)
            f=w*ar*sn;h=w*br*(iv.cos(x)-sn/x)
            g=E*f;k=E*h
            vals=[f,h,g,k]
            out=[f-a*h-c*g,-a*f-h-c*k,-c*f,-c*h] if j==0 else [-v*g,-v*k,-v*f,-v*h]
            X[i,4*j:4*j+4]=[center(x) for x in vals]
            Y[i,4*j:4*j+4]=[center(x) for x in out]
    return X,Y

def compute(R,L,s,t,u,raw,guard,n=PANEL_P,m=PANEL_R,shell=False):
    start=R if shell else Fr(0)
    X,Y=arrays(R,s,t,u,n,m,start)
    T=exactdot(X,Y)
    assert max(abs(int(T.min())),abs(int(T.max())))<2**62
    T=T+T.T # now exact symmetric / (2 Q^2)
    H=L*R
    l=raw-t-u-guard
    A=float(l)*np.eye(len(T))-float(H/(2*Q**2))*T.astype(float)
    Lp=np.linalg.cholesky(A)
    Lq=np.rint(QL*Lp).astype(np.int64)
    LL=exactdot(Lq,Lq)
    den=lcm(l.denominator,(H/(2*Q**2)).denominator,QL**2)
    a=int(l*den);b=int(H*den/(2*Q**2));c=den//QL**2
    res=max(sum(abs((a if i==j else 0)-b*v-c*w)
                for j,(v,w) in enumerate(zip(rowx,rowl)))
                for i,(rowx,rowl) in enumerate(zip(T.tolist(),LL.tolist())))
    eps_res=I(Fr(res,den))
    # Eval rounding and dyadic signed dyadic-product error.
    qnorm=iv.sqrt(iv.mpf(X.size))/Q
    Xn=iv.sqrt(iv.mpf(sqsum(X)))/Q;Yn=iv.sqrt(iv.mpf(sqsum(Y)))/Q
    eps_ar=I(H)*(qnorm*(Xn+Yn)+qnorm*qnorm)
    assert (eps_res+eps_ar).b < I(guard).a
    # The remainder is functional/operator error, not a fitted continuum limit.
    smax=max(R,s)
    delta=20*iv.exp(I(smax)/3)*I(Fr(16,231))*I(Fr(6,n))**6
    g6=I(Fr(factorial(6)**4,13*factorial(12)**3))
    er=36*g6*I(8*(s-start)/m)**12
    ep=(12+delta)*delta*(1+I(1/R+t+u))
    eps_func=I(H)*(ep+I(u)*er)
    upper=I(raw)+eps_func
    assert upper.b<1
    return dict(R=str(R),Lam=str(L),s=str(s),start=str(start),t=str(t),u=str(u),raw=str(raw),guard=str(guard),
                p_panels=n,r_panels=m,rank=Lq.shape[0],r_nodes=6*m,
                residual_receipt=str(Fr(res,den)),residual_upper=float(eps_res.b),
                arithmetic_upper=float(eps_ar.b),momentum_frame_error_upper=float(delta.b),
                radial_quadrature_error=float(er.b),functional_loss_upper=float(eps_func.b),
                final_bound_display=float(upper.b),final_bound_upper=str(upper.b))
if __name__=='__main__':
    cases=[["6","1","7.46",".325",".433",".845",".004"],["9",".75","10.54",".344",".493",".9965",".001"],
           ["6","1","7.46",".302",".220",".762",".002"],["9",".75","10.54",".302",".230",".796",".002"],
           ["16",".75","17.54",".297",".318",".971",".003"]]
    k=int(sys.argv[1])
    frame=compute(*map(Fr,cases[k]),*(map(int,sys.argv[2:])),shell=(k>=2))
    print(json.dumps(frame,indent=2))
