"""Absolute interval enclosure of the continuum Gram matrix (mpmath.iv)."""
import itertools,json,sys
from fractions import Fraction as F
from mpmath import iv
iv.dps=24
def I(x):
    x=F(x)
    return iv.mpf(x.numerator)/x.denominator
def hull(a,b):return iv.mpf([I(a).a,I(b).b])
P=4
panels=64
wn=[989,5888,-928,10496,-4540,10496,-928,5888,989]
wt=[0]*(8*panels+1)
for i in range(panels):
    for j,w in enumerate(wn):wt[8*i+j]+=w
assert sum(wt)==28350*panels
assert all(sum(F(w,28350)*F(j,8)**k for j,w in enumerate(wn))==F(1,k+1) for k in range(10))
def nodes():
    for j,W in enumerate(wt):
        p=I(F(4*j,8*panels))
        E=iv.sqrt(1+p*p)
        w=I(F(4*W,28350*panels))/iv.pi
        yield (j,p,E,(E+1)*w/E**2,(E-1)*w/E**2,p*w/E**2)
ND=list(nodes())
def gram(lo,hi):
    r=I((lo+hi)/2)
    H=[[I(0) for k in range(3)] for j in range(3)]
    dH=[[I(0) for k in range(3)] for j in range(3)]
    for j,p,E,ff,hh,fh in ND:
        if j==0: continue # sin and cos-sinc vanish
        z=p*r
        s,c=iv.sin(z),iv.cos(z)
        y=c-s/z
        ds=p*c
        dy=-p*(s+y/z)
        vals=[ff*s*s,hh*y*y,fh*s*y]
        ders=[2*ff*s*ds,2*hh*y*dy,fh*(ds*y+s*dy)]
        for q in range(3):
            for k in range(3):
                H[k][q]+=vals[k];dH[k][q]+=ders[k]
                vals[k]*=E;ders[k]*=E
    M=13*iv.exp(r/2)
    ratio=I(F(8,panels))
    err=(1+I(F(sum(map(abs,wn)),28350)))*4*M*ratio**10/(1-ratio)
    delta=iv.mpf([-err.b,err.b])
    ed=(9*err).b
    ddelta=iv.mpf([-ed,ed])
    d=I((hi-lo)/2)
    half=iv.mpf([-d.b,d.b])
    # Uniform second-derivative bound over real R: every prefactor <2;
    # each product of trigonometric factors contributes at most 16 p^2.
    e2=(350*d**2).b
    tail=iv.mpf([-e2,e2])
    return [[H[i%2 if i%2==j%2 else 2][i//2+j//2]+delta+
        half*(dH[i%2 if i%2==j%2 else 2][i//2+j//2]+ddelta)+tail
        for j in range(4)] for i in range(4)]

def ldl(A):
    # Interval symmetric LDL, four pivots. No approximate eigenvalues enter acceptance.
    A=[u[:] for u in A]
    low=[]
    for k in range(4):
        a=A[k][k]
        low.append(float(a.a))
        if a.a<=0:return False,low
        for i in range(k+1,4):
            for j in range(i,4):
                A[j][i]=A[i][j]=A[j][i]-A[i][k]*A[j][k]/a
    return True,low

def fast(lo,hi,L,limit,t):
    G=gram(lo,hi)
    # Dyadic center G0 and diagonal inflation bound every remainder by its
    # maximum absolute row sum. Then F*F <= Gplus.
    Q=2**40
    G0=[[F(round(float(G[i][j].mid)*Q),Q) for j in range(4)] for i in range(4)]
    ec=max(sum(abs(G[i][j]-I(G0[i][j])).b for j in range(4)).b for i in range(4))
    ep=F(int(float(ec)*Q)+1024,Q)
    assert I(ep).a>ec
    GP=[[I(G0[i][j]+(ep if i==j else 0)) for j in range(4)] for i in range(4)]
    assert ldl(GP)[0]
    # S(r)=r*(B-tD)=S(c)+(r-c)*Sprime. Upper Loewner bound
    # by adding halfwidth*(1+t) I, via symmetric row sums on Sprime.
    c=I((lo+hi)/2); l=I(limit-t); w=I(t)*c
    Z=[[c,-1,-w,0],[-1,-c,0,-w],[-w,0,0,0],[0,-w,0,0]]
    e=I((hi-lo)*(1+t)/2)
    for k in range(4):Z[k][k]+=e
    T=[[sum(Z[i][k]*GP[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
    A=[[l*GP[i][j]-I(L)*sum(GP[i][k]*T[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
    return ldl(A)

if __name__=='__main__':
    # Negative tests (intentionally invalid limits); production cover is adaptive.
    if sys.argv[1]=='test':
        for r in map(F,['.2','.5','1','4','5','5.3','6','7','7.5','8']):
            for w in map(F,['0','.001','.003','.01','.02']):
                L=F(1) if r<6 else F(3,4)
                print(r,w,fast(r-w,r+w,L,F('.985'),F('.34')),flush=True)
    else:
        L=F(sys.argv[1]);limit=F(sys.argv[2]);a,b=map(F,sys.argv[3:5])
        def run(lo,hi,depth=0):
            t=F('.25') if (lo+hi)/2 < F('.55') else F('.34')
            ok,low=(False,[]) if hi-lo>F(1,20) else fast(lo,hi,L,limit,t)
            if ok or depth==16:
                print(json.dumps(dict(lo=str(lo),hi=str(hi),L=str(L),limit=str(limit),t=str(t),ok=ok,lower=low)),flush=True)
                if not ok:raise RuntimeError((lo,hi,low))
            else:
                mid=(lo+hi)/2
                run(lo,mid,depth+1);run(mid,hi,depth+1)
        run(a,b)
