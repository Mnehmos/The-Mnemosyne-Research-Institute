"""Validated radial polynomials for the exact CP063 decimal R6 witness."""
from fractions import Fraction as F
from math import factorial
import json,os,hashlib
from quadrature import I,iv,gauss_grid
iv.dps=34

D=int(os.environ.get('CP064_DEGREE','16'));P=int(os.environ.get('CP064_PANELS','120'));LL=F(1,4);N=41
CACHE=os.environ.get('CP064_CACHE','coeffs.json')
WITNESS='reserve_6_pure.json'
def ii(a,b):return iv.mpf([a.a,b.b])
def box(e):return ii(-e.b,e.b)
def cb(e):return iv.mpc(box(e),box(e))
def cj(x):return iv.mpc(x.real,-x.imag)
def conjcoef(A):return [cj(x) for x in A]
def pval(A,x):
    z=iv.mpc(0)
    for a in A[::-1]: z=z*x+a
    return z
def setup():
    a=json.load(open(WITNESS),parse_float=F);n=a['n']
    c=[F(t) for t in a['x']]
    H=sum(x*x for x in c)
    assert H<F(6)
    cy=[iv.mpc(I(c[k]),I(c[n+k]))*iv.sqrt(I(F(2*k+1,4))) for k in range(n)]
    cbound=sum((I(abs(c[k])+abs(c[n+k]))*iv.sqrt(I(F(2*k+1,4)))*I(F(11,4))**k for k in range(n)),I(0))
    pp=[]
    for p,w in gauss_grid(F(4),P):
        z=p/2-1;pn=I(1);po=I(0);val=cy[0]
        for k in range(1,n):
            pn,po=((2*k-1)*z*pn-(k-1)*po)/k,pn;val+=cy[k]*pn
        E=iv.sqrt(1+p*p)
        A=val*w*iv.sqrt((E+1)/iv.pi)/E
        E0=A*E
        C=val*w/iv.sqrt(iv.pi*(E+1))/E  # b/p
        E1=C*E
        pw=[I(1)]
        for k in range(D+2):pw.append(pw[-1]*p/(k+1))
        pp.append((p,A,E0,C,E1,pw))
    return H,cbound,pp
def spectral(pp,H,cbound,c0,zero=False):
    cc=I(c0)
    g=[iv.mpc(0) for k in range(D+1)]
    ge=g.copy();h=g.copy();he=g.copy();S=g.copy();SE=g.copy()
    errbase=4*cbound*8*iv.exp(cc/3)*I(F(factorial(6)**4,13*factorial(12)**2))*I(F(12,P))**12
    errs=[errbase*I(F(13,3))**k/factorial(k) for k in range(D+1)]
    for p,A,AE,B0,B0E,pw in pp:
        sn=iv.sin(p*cc) if not zero else I(0)
        co=iv.cos(p*cc) if not zero else I(1)
        tr=[sn,co,-sn,-co];tc=[co,-sn,-co,sn]
        B=p*B0;BE=p*B0E
        for k in range(D+1):
            s=tr[k%4]*pw[k]
            if not zero or k%2:
                g[k]+=A*s;ge[k]+=AE*s
            if not zero or (k%2==0 and k>=2):
                cos=tc[k%4]*pw[k]
                if zero:cos*=I(F(k,k+1))
                h[k]+=B*cos;he[k]+=BE*cos
            if not zero:
                S[k]+=B0*s;SE[k]+=B0E*s
    if zero:
        for k in range(D+1):
            if k%2:g[k]+=cb(errs[k]);ge[k]+=cb(errs[k])
            elif k>=2:h[k]+=cb(errs[k]);he[k]+=cb(errs[k])
    else:
        eS=iv.mpc(0);eSE=iv.mpc(0)
        for k in range(D+1):
            eS=(S[k]+cb(errs[k])-eS)/cc;eSE=(SE[k]+cb(errs[k])-eSE)/cc
            h[k]+=cb(errs[k])-eS;he[k]+=cb(errs[k])-eSE
            g[k]+=cb(errs[k]);ge[k]+=cb(errs[k])
    return [g,h,ge,he]
def make_data():
    H,C,pp=setup()
    centers=[F(0)]+[LL*(k+F(1,2)) for k in range(1,N)]
    pol=[]
    for k,c in enumerate(centers):
        x=spectral(pp,H,C,c,k==0)
        pol.append([[z._mpci_ for z in A] for A in x])
        print('Spectral panel',k,'center',c,flush=True)
    sha=hashlib.sha256(open(WITNESS,'rb').read()).hexdigest()
    json.dump(dict(H=str(H),D=D,panels=P,centers=list(map(str,centers)),seed_sha256=sha,data=pol),open(CACHE,'w'))
def read_data():
    r=json.load(open(CACHE))
    assert r['D']==D and r['panels']==P
    sha=hashlib.sha256(open(WITNESS,'rb').read()).hexdigest()
    if 'seed_sha256' in r:assert r['seed_sha256']==sha
    return F(r['H']),list(map(F,r['centers'])),[[[iv.make_mpc(tuple(tuple(c) for c in z)) for z in A]for A in row]for row in r['data']]
def jets(A,r,c,n):
    x=r-I(c);mx=abs(x).b
    out=[]
    for k in range(n+1):
        co=[A[l]*I(F(factorial(l),factorial(l-k))) for l in range(k,len(A))]
        # real radius Lagrange remainder; |physical F^(D+1)| <= 10*4^(D+1).
        err=I(10*4**(D+1))*mx**(D+1-k)/factorial(D+1-k) if mx>0 else I(0)
        out.append(pval(co,x)+cb(err))
    return out
def load_fields():
    H,centers,pol=read_data()
    # precompute derivative coefficient arrays for interval Horner evaluation.
    Jpol=[[[[A[l]*I(F(factorial(l),factorial(l-k))) for l in range(k,len(A))]
        for k in range(5)] for A in row] for row in pol]
    def f(a,b,n):
        assert 0<=a<=b<=LL*len(centers)
        k=int(a//LL)
        if k>=len(centers):k=len(centers)-1
        assert b<=(k+1)*LL
        r=ii(I(a),I(b));x=r-I(centers[k]);mx=abs(x).b
        e=[cb(I(10*4**(D+1))*mx**(D+1-j)/factorial(D+1-j)) if mx>0 else iv.mpc(0)
            for j in range(n+2)]
        g,h,ge,he=[[pval(A[j],x)+e[j] for j in range(n+2)] for A in Jpol[k]]
        # multiply jets with the exact Leibniz coefficients.
        from math import comb
        def prod(U,V,j):
            return sum((comb(j,k)*cj(U[k])*V[j-k] for k in range(j+1)),iv.mpc(0))
        d=[2*(prod(g,ge,j)+prod(h,he,j)).real for j in range(n+1)]
        k=[2*(prod(g,g[1:],j)+prod(h,h[1:],j)).imag for j in range(n+1)]
        z=(cj(g[0])*g[0]-cj(h[0])*h[0]-2*cj(g[0])*h[0]/r).real if a>0 else I(0)
        return d,k,z
    return H,pol[0],f
def center_fields(A,z):
    g,h,ge,he=A
    def small(u,k,der):
        z2=z*z
        v=[u[l] if not der else (l-k)*u[l] for l in range(k+2*der,len(u),2)]
        return pval(v,z2)+cb(I(F(1,10**13)))
    a,b,c,d=[small(u,k,0) for u,k in zip(A,[1,2,1,2])]
    aa,bb=[small(u,k,1) for u,k in [(g,1),(h,2)]]
    ac,bc,cc,dc=[small(conjcoef(u),k,0) for u,k in zip(A,[1,2,1,2])]
    aac,bbc=[small(conjcoef(u),k,1) for u,k in [(g,1),(h,2)]]
    Dc=ac*c+a*cc+z*z*(bc*d+b*dc)
    Jc=(ac*aa-a*aac+z*z*(bc*bb-b*bbc))/iv.mpc(0,1)
    return Dc,Jc
if __name__=='__main__':make_data()
