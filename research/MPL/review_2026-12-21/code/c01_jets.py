"""Exact modular check of MPL25 operator P and of its Navarro-Navarro form.
Truncated Taylor series in 4 variables over F_p, with a first-order parameter eps (dual numbers).
A nonzero value mod p certifies a nonzero value over Q(sqrt W0); zeros are exact mod p at random
jets/directions (evidence for identities, whose proofs are analytic)."""
import numpy as np, itertools, json, sys, random
P=2147483629
N=int(sys.argv[1]) if len(sys.argv)>1 else 11
exps=[e for e in itertools.product(range(N+1),repeat=4) if sum(e)<=N]
exps.sort(key=lambda e:(sum(e),e)); idx={e:i for i,e in enumerate(exps)}; M=len(exps)
I,J,K=[],[],[]
for i,a in enumerate(exps):
    for j,b in enumerate(exps):
        if sum(a)+sum(b)<=N: I.append(i);J.append(j);K.append(idx[tuple(x+y for x,y in zip(a,b))])
I,J,K=map(np.array,(I,J,K)); o=np.argsort(K,kind='stable'); I,J,K=I[o],J[o],K[o]
st=np.searchsorted(K,np.arange(M))
def m0(a,b): return np.add.reduceat(a[...,I]*b[...,J]%P,st,axis=-1)%P
def mul(a,b): # shape (...,2,M)
    a,b=np.broadcast_arrays(a,b)
    return np.stack([m0(a[...,0,:],b[...,0,:]),(m0(a[...,0,:],b[...,1,:])+m0(a[...,1,:],b[...,0,:]))%P],-2)
D_src=[];D_c=[]
for v in range(4):
    s=np.zeros(M,int);c=np.zeros(M,int)
    for i,e in enumerate(exps):
        f=list(e);f[v]+=1
        if sum(f)<=N: s[i]=idx[tuple(f)];c[i]=f[v]
    D_src.append(s);D_c.append(c)
def d(a,v): return a[...,D_src[v]]*D_c[v]%P
inv=lambda x:pow(int(x)%P,P-2,P)
def const(c):
    r=np.zeros((2,M),int);r[0,0]=c%P;return r
def sinv(a):
    y=const(inv(a[0,0]))
    for _ in range(6): y=mul(y,(const(2)-mul(a,y))%P)
    return y
def msqrt(x):
    if pow(x,(P-1)//2,P)!=1: return None
    for z in range(2,50):
        if pow(z,(P-1)//2,P)==P-1: break
    q,s=P-1,0
    while q%2==0:q//=2;s+=1
    m,c,t,r=s,pow(z,q,P),pow(x,q,P),pow(x,(q+1)//2,P)
    while t!=1:
        i,tt=0,t
        while tt!=1: tt=tt*tt%P;i+=1
        b=pow(c,1<<(m-i-1),P);m,c,t,r=i,b*b%P,t*b*b%P,r*b%P
    return r
def ssqrt(a):
    r0=msqrt(int(a[0,0]))
    if r0 is None: return None
    y=const(inv(r0)); h=inv(2)      # inverse sqrt by Newton
    for _ in range(6): y=mul(y,(const(3)-mul(a,mul(y,y)))%P)*h%P
    return mul(a,y)
def matmul(A,B):
    n,k,m=A.shape[0],A.shape[1],B.shape[1]; R=np.zeros((n,m,2,M),int)
    for l in range(k): R=(R+mul(A[:,l][:,None],B[l][None]))%P
    return R
def tr(A): return sum(A[i,i] for i in range(A.shape[0]))%P
def det_adj(g):
    # 4x4 inverse via Newton on constant inverse (g0 = eta) and det by cofactors
    eta=np.zeros((4,4,2,M),int)
    for i in range(4): eta[i,i,0,0]=(P-1 if i==0 else 1)
    Y=eta.copy(); two=np.zeros_like(eta)
    for i in range(4): two[i,i,0,0]=2
    for _ in range(6): Y=matmul(Y,(two-matmul(g,Y))%P)
    def det(m):
        if m.shape[0]==1: return m[0,0]
        r=0
        for j in range(m.shape[0]):
            r=(r+(-1)**j*mul(m[0,j],det(np.delete(m[1:],j,1))))%P
        return r
    return Y,det(g)
pairs=[(0,1),(0,2),(0,3),(2,3),(3,1),(1,2)]; hf=inv(2)
def curv(g):
    gi,dt=det_adj(g); dg=np.stack([d(g,v) for v in range(4)]) # dg[v,a,b]
    G=np.zeros((4,4,4,2,M),int)
    for e in range(4):
        for a in range(4):
            for b in range(4): G[e,a,b]=(dg[a,e,b]+dg[b,e,a]-dg[e,a,b])*hf%P
    Gu=np.zeros_like(G)
    for e in range(4): Gu=(Gu+mul(gi[:,e][:,None,None],G[e][None]))%P
    R={}
    def riem(a,b,c,e):
        s=(d(dg[b,a,e],c)+d(dg[a,b,c],e)-d(dg[b,a,c],e)-d(dg[a,b,e],c))*hf%P
        for f in range(4): s=(s+mul(G[f,b,c],Gu[f,a,e])-mul(G[f,b,e],Gu[f,a,c]))%P
        return s
    Rm=np.zeros((4,4,4,4,2,M),int)
    for i,(a,b) in enumerate(pairs):
        for j,(c,e) in enumerate(pairs):
            if j<i: continue
            r=riem(a,b,c,e)
            for (x,y,s1) in ((a,b,1),(b,a,-1)):
                for (z,w,s2) in ((c,e,1),(e,c,-1)):
                    Rm[x,y,z,w]=s1*s2*r%P; Rm[z,w,x,y]=s1*s2*r%P
    Ric=np.zeros((4,4,2,M),int)
    for a in range(4):
        for c in range(4): Ric=(Ric+mul(gi[a,c],Rm[a,:,c,:]))%P
    Rs=sum(mul(gi[a,b],Ric[a,b]) for a in range(4) for b in range(4))%P
    i6=inv(6)
    def weyl(a,b,c,e):
        s=Rm[a,b,c,e]-hf*((mul(g[a,c],Ric[b,e])-mul(g[a,e],Ric[b,c])-mul(g[b,c],Ric[a,e])+mul(g[b,e],Ric[a,c]))%P)
        return (s%P+i6*(mul(Rs,(mul(g[a,c],g[b,e])-mul(g[a,e],g[b,c]))%P)))%P
    CL=np.zeros((6,6,2,M),int)
    for i,(a,b) in enumerate(pairs):
        for j,(c,e) in enumerate(pairs): CL[i,j]=weyl(a,b,c,e)
    U=np.zeros((6,6,2,M),int) # raise pair
    for i,(a,b) in enumerate(pairs):
        for j,(c,e) in enumerate(pairs): U[i,j]=(mul(gi[a,c],gi[b,e])-mul(gi[a,e],gi[b,c]))%P
    C=matmul(CL,U)            # C_{ab}^{cd} on 2-forms
    # epsilon symbol pairing (0i <-> jk): lower-index dual *_{ab}^{cd}=sqrt|g| [ab ef] g^ec g^fd
    E=np.roll(U,-3,axis=0)
    return gi,dt,Rs,C,E
def invariants(g,mode):
    gi,dt,Rs,C,E=curv(g)
    C2=matmul(C,C);W=tr(C2);c3=tr(matmul(C2,C)); lam=ssqrt(W)
    if lam is None: return None
    Wi=sinv(W);Wi3=mul(Wi,mul(Wi,Wi)); li=sinv(lam)
    absg=(-dt)%P; gI=sinv(absg)
    J1=mul(mul(c3,c3),Wi3)
    def grad(f): return np.stack([d(f,a) for a in range(4)])
    def up(w): return sum(mul(gi[:,a],w[a]) for a in range(4))%P
    dlng=[mul(d(absg,a),gI) for a in range(4)]
    def box(f):
        V=mul(lam,up(grad(f)))
        s=sum(d(V[a],a)+hf*mul(V[a],dlng[a])%P for a in range(4))%P
        return mul(Wi,s)               # lam^-2 = W^-1
    def norm2(f):
        w=grad(f); return mul(li,sum(mul(up(w)[a],w[a]) for a in range(4))%P)
    if mode=='mpl':
        L=[J1]
        for _ in range(4): L.append(box(L[-1]))
    else:   # low order set: three algebraic ratios, two gradient norms (order 3)
        EC=matmul(E,C); q=tr(matmul(EC,C)); r=tr(matmul(EC,C2))
        J2=mul(absg,mul(mul(q,q),mul(Wi,Wi))); J3=mul(absg,mul(mul(r,r),Wi3))
        a,b=norm2(J1),norm2(J2)
        # 'poly' : squares, |dJ|^4_g / W, rational in the metric jet (no square root)
        L=[J1,J2,J3,a,b] if mode=='low' else [J1,J2,J3,mul(a,a),mul(b,b)]
    return L,W,Rs,lam,gi
def detp(A):
    A=[[int(x)%P for x in r] for r in A];n=len(A);D=1
    for c in range(n):
        p=next((r for r in range(c,n) if A[r][c]),None)
        if p is None:return 0
        if p!=c:A[c],A[p]=A[p],A[c];D=-D
        D=D*A[c][c]%P;iv=inv(A[c][c])
        for r in range(c+1,n):
            f=A[r][c]*iv%P
            for k in range(c,n):A[r][k]=(A[r][k]-f*A[c][k])%P
    return D%P
lin=[idx[tuple(int(i==v) for i in range(4))] for v in range(4)]
def readP(L):
    rows=[[int(f[1,0])]+[int(f[0,k]) for k in lin] for f in L]
    B=detp(rows); Dl=detp([r[1:] for r in rows[:4]])
    # NN form: Pv*J - sum Pui*Ji, Ji = i-th row replaced by dv
    nn=rows[4][0]*Dl
    for i in range(4):
        R=[r[1:] for r in rows[:4]];R[i]=rows[4][1:]; nn-=rows[i][0]*detp(R)
    return Dl,B,nn%P,rows      # sqrt|g|=1 at the event since g0=eta
def ratrec(x,bound=40000):
    a,b,u,v=P,x%P,0,1
    while b>bound: q=a//b;a,b,u,v=b,a-q*b,v,u-q*v
    return (b,v) if v>0 else (-b,-v)
def rnd_metric(rng):
    g=np.zeros((4,4,2,M),int)
    for a in range(4):
        for b in range(a,4):
            c=np.array([rng.randint(-2,2) for _ in range(M)])%P; c[:5]=0
            g[a,b,0]=c;g[b,a,0]=c
        g[a,a,0,0]=P-1 if a==0 else 1
    return g
def withh(g,h): r=g.copy();r[:,:,1]=h%P;return r
def rser(rng): return np.array([rng.randint(-3,3) for _ in range(M)])%P
def run(mode,seed):
    rng=random.Random(seed)
    while True:
        g=rnd_metric(rng); z=invariants(g,mode)
        if z is None: continue
        L,W,Rs,lam,gi=z; w0,r0=ratrec(int(W[0,0])),ratrec(int(Rs[0,0]))
        if w0[0]>0 and r0[0]<0: break
    out={'mode':mode,'seed':seed,'W0':w0,'R0':r0}
    G=g[:,:,0]
    om=rser(rng); hconf=m0(np.broadcast_to(2*om%P,G.shape),G)
    X=np.array([rser(rng) for _ in range(4)])
    hl=np.zeros_like(G)
    for a in range(4):
        for b in range(4):
            s=0
            for c in range(4): s=s+m0(X[c],d(G[a,b],c))+m0(G[c,b],d(X[c],a))+m0(G[a,c],d(X[c],b))
            hl[a,b]=s%P
    hr=np.zeros_like(G)
    for a in range(4):
        for b in range(a,4): hr[a,b]=hr[b,a]=rser(rng)
    for nm,h in (('conformal',hconf),('lie',hl),('random',hr)):
        Dl,B,nn,rows=readP(invariants(withh(g,h),mode)[0])
        out[nm]={'Delta':Dl,'B':B,'NNform':nn,'equal':B==nn,'DI':[r[0] for r in rows]}
        if nm=='lie': out['DI_lie_is_dI(X)']=all(r[0]==sum(r[k+1]*int(X[k,0]) for k in range(4))%P for r in rows)
    # symbol: h = h0 (xi.x)^k/k!
    xi=[rng.randint(1,5) for _ in range(4)]
    h0=np.zeros((4,4),int)
    for a in range(4):
        for b in range(a,4): h0[a,b]=h0[b,a]=rng.randint(-3,3)
    l=np.zeros(M,int)
    for k,v in zip(lin,xi): l[k]=v
    def pw(k):
        r=np.zeros(M,int);r[0]=1
        for j in range(1,k+1): r=m0(r,l)*inv(j)%P
        return r
    def sym(k): return readP(invariants(withh(g,h0[:,:,None]*pw(k)%P),mode)[0])
    k=10 if mode=='mpl' else 3
    Dl,B,_,rows=sym(k); out['symbol_P_at_top_order']=Dl*B%P
    if mode=='mpl':
        A0=sym(2)[3][0][0]; q=(sum(e*x*x for e,x in zip((-1,1,1,1),xi))*inv(int(lam[0,0])))%P
        out['symbol_equals_Delta2_qhat4_A0']=(Dl*B%P==Dl*Dl%P*pow(q,4,P)%P*A0%P)
    return out
if __name__=='__main__':
    mode=sys.argv[2] if len(sys.argv)>2 else 'mpl'
    res=[run(mode,s) for s in (1,2,3)]
    json.dump({'p':P,'degree':N,'runs':res},open(f'results/c01_{mode}.json','w'),indent=1)
    for r in res: print({k:v for k,v in r.items() if k not in('conformal','lie','random')}); [print('  ',k,r[k]) for k in('conformal','lie','random')]
